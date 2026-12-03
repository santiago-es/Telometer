#!/usr/bin/env python3
"""Error-tolerant variant-repeat tracts: `--variant-engine tolerant`, the default engine when a variant motif is given.

Definition
    A tract is a run of contiguous variant repeat units in which a unit carrying one
    mismatch or one indel still counts. A canonical unit, exact or with one error,
    always ends a tract.

Everything is done on the G strand of the called telomere, written 5'->3': index 0 is the
subtelomere-facing boundary and the terminus lies at the far end.

    1. Seeds. Exact runs of at least two variant units, exactly as the default engine
       defines them (strict_runs). A tract must contain one, so this engine can only
       extend or join what the default engine calls; it cannot make a read
       variant-positive on its own.
    2. Units. The sequence around each seed is cut into repeat units: exact canonical
       and variant units where they occur, and whatever lies between them cut into
       unit-sized pieces that minimise edit distance to either repeat.
    3. Labels. V exact variant unit; v within one edit of the variant and closer to it
       than to TTAGGG; a within one edit of both (TTGGGG, TTACGG, the TTAGCGG junction
       unit); C exact canonical; c canonical with one error; x anything else.
    4. Tracts. Maximal runs of V, v and a, after dropping a units at either end: an
       ambiguous unit counts inside a tract but cannot start or finish one.
    5. Bridging. Two tracts with nothing readable between them (no C or c unit, at
       most MAX_BRIDGE_BP apart) are joined. The units in between are counted from
       their length and reported as bridged, so the length of such a tract is an
       estimate, not a count.
    6. Ends. Each tract end is labelled by what lies beyond it: `canonical`, `junction`
       (one ambiguous unit, then canonical), `terminus` (the repeats end and only
       adapter-length sequence follows), `interval_edge` (the called telomere starts
       there) or `unreadable`. A tract is `complete` when neither end is unreadable or
       an interval edge; otherwise its length is a lower bound.

Read coordinates reported by this module follow variant_support_v2: positions on the read
as sequenced, plus the leading hard-clip offset when there is one.
"""
from __future__ import annotations

import re
from functools import lru_cache

from .telometer_variant_support import reverse_complement_iupac
from .variant_support_v2 import characterize_intervals, strict_runs

CANONICAL = 'TTAGGG'
MAX_EDITS = 1               # edits tolerated in one variant unit
SEED_UNITS = 2              # exact variant units a tract must contain
MAX_BRIDGE_BP = 300         # longest unreadable stretch two tracts are joined across
WINDOW_MARGIN_BP = 600      # sequence on each side of a seed that is cut into units
TERMINAL_ADAPTER_BP = 115   # most non-repeat sequence expected after the last repeat (adapter, barcode)
UNREADABLE_MIN_BP = 24      # an unreadable stretch near the terminus is at least this long ...
UNREADABLE_MAX_Q = 15       # ... and has a mean base quality below this
DISTAL_ZONE_BP = 1000       # distance from the terminus searched for such stretches
FLANK_Q_BP = 12             # bases beyond a tract end whose quality is reported

TOLERANT_READ_COLUMNS = ['variant_engine', 'telomere_start', 'telomere_end', 'telomere_terminus', 'telomere_strand',
                         'variant_units', 'variant_exact_units', 'variant_bridged_units', 'variant_fraction',
                         'variant_tract_units', 'variant_complete_tracts', 'variant_unreadable_adjacent_bp',
                         'distal_unreadable_bp', 'variant_structure']
TOLERANT_TRACT_COLUMNS = ['units', 'exact_units', 'damaged_units', 'bridged_units', 'proximal_end', 'distal_end', 'complete',
                          'tract_index_from_terminus', 'dist_to_terminus_bp', 'spacer_to_next_proximal_units',
                          'q_beyond_proximal', 'q_beyond_distal']


@lru_cache(maxsize=32)
def canonical_frame(motif):
    """The variant unit written in the frame and strand of TTAGGG: GTTGCG -> TTGCGG."""
    motif = motif.upper()
    family = {s[i:] + s[:i] for s in (motif, reverse_complement_iupac(motif)) for i in range(6)}
    return min(family, key=lambda unit: (sum(a != b for a, b in zip(unit, CANONICAL)), unit))


@lru_cache(maxsize=200000)
def levenshtein(a, b):
    previous = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        current = [i]
        for j, cb in enumerate(b, 1):
            current.append(min(previous[j] + 1, current[j - 1] + 1, previous[j - 1] + (ca != cb)))
        previous = current
    return previous[-1]


def split_into_units(stretch, motifs):
    """Cut a stretch holding no exact unit into pieces of 3-9 bp with the least total edit
    distance to the nearest of `motifs`."""
    n = len(stretch)
    if n <= 9:
        return [stretch]
    inf = 10 ** 9
    best, back = [0] + [inf] * n, [0] * (n + 1)
    for i in range(3, n + 1):
        for k in range(3, 10):
            if i - k < 0:
                break
            if best[i - k] < inf:
                piece = stretch[i - k:i]
                cost = best[i - k] + min(levenshtein(piece, m) for m in motifs)
                if cost < best[i]:
                    best[i], back[i] = cost, k
    pieces, i = [], n
    while i > 0:
        pieces.append(stretch[i - back[i]:i])
        i -= back[i]
    return pieces[::-1]


@lru_cache(maxsize=16)
def _exact_units(motifs):
    return re.compile('|'.join(motifs))


def segment(seq, motifs):
    """Repeat units of `seq` as (start, end). A leftover of 1-2 bp between exact units is a
    length error of a neighbour: G's extend the unit before it, anything else is prepended
    to the unit after it."""
    pieces, position = [], 0
    for match in _exact_units(motifs).finditer(seq):
        if match.start() > position:
            at = position
            for piece in split_into_units(seq[position:match.start()], motifs):
                pieces.append((at, at + len(piece), False))
                at += len(piece)
        pieces.append((match.start(), match.end(), True))
        position = match.end()
    if position < len(seq):
        at = position
        for piece in split_into_units(seq[position:], motifs):
            pieces.append((at, at + len(piece), False))
            at += len(piece)
    units, carry = [], None
    for i, (a, b, exact) in enumerate(pieces):
        if carry is not None:
            a, carry = carry, None
        if not exact and b - a <= 2:
            if set(seq[a:b]) == {'G'} and units:
                units[-1] = (units[-1][0], b)
            elif i + 1 < len(pieces):
                carry = a
            elif units:
                units[-1] = (units[-1][0], b)
            else:
                units.append((a, b))
            continue
        units.append((a, b))
    return units


@lru_cache(maxsize=500000)
def label_unit(text, variant):
    d_variant, d_canonical = levenshtein(text, variant), levenshtein(text, CANONICAL)
    if d_variant == 0:
        return 'V'
    if d_canonical == 0:
        return 'C'
    if d_variant <= MAX_EDITS and d_variant <= d_canonical:
        return 'a' if d_variant == d_canonical else 'v'
    if d_canonical <= 1 and d_canonical < d_variant:
        return 'c'
    return 'x'


def find_terminus(view, variant):
    """Index on the G view where the repeats end: the end of the most distal pair of adjacent
    exact units, extended over exact units that follow directly. Adapter lies beyond it."""
    units = CANONICAL + '|' + variant
    tail_start = max(0, len(view) - 600)
    last = None
    for match in re.finditer('(?:%s){2}' % units, view[tail_start:]):
        last = match
    if last is None:
        return len(view)
    end = tail_start + last.end()
    one = re.compile(units)
    while True:
        match = one.match(view, end)
        if not match:
            return end
        end = match.end()


def _windows(seeds, length):
    merged = []
    for start, end in sorted(seeds):
        lo, hi = max(0, start - WINDOW_MARGIN_BP), min(length, end + WINDOW_MARGIN_BP)
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return merged


def _beyond(labels, index, step):
    """What lies next to a tract: canonical, junction (one ambiguous unit then canonical), edge or unreadable."""
    j = index + step
    if not 0 <= j < len(labels):
        return 'edge'
    if labels[j] in 'Cc':
        return 'canonical'
    if labels[j] == 'a' and 0 <= j + step < len(labels) and labels[j + step] in 'Cc':
        return 'junction'
    return 'unreadable'


def _picture(labels, tracts, lo, hi):
    """Run-length picture of units lo..hi-1 with [ ] around tracts, e.g. 'C20 [V12 v1 V5] C2 [V2]'."""
    opens = {first for first, _, _ in tracts}
    closes = {last for _, last, _ in tracts}
    out, run, count = [], None, 0

    def flush():
        nonlocal run, count
        if run is not None:
            out.append('%s%d' % (run, count))
        run, count = None, 0

    for k in range(lo, hi):
        if k in opens:
            flush()
            out.append('[')
        if labels[k] == run:
            count += 1
        else:
            flush()
            run, count = labels[k], 1
        if k in closes:
            flush()
            out.append(']')
    flush()
    return ' '.join(out).replace('[ ', '[').replace(' ]', ']')


def call_tracts(view, variant, min_units=2, quals=None):
    """Tracts on a G-oriented sequence. Returns (tracts ordered from the subtelomere side, picture).

    Each tract is a dict: start, end (indices on `view`), units, exact_units, damaged_units,
    bridged_units, proximal_end, distal_end, complete, spacer_to_next_proximal_units,
    q_beyond_proximal, q_beyond_distal.
    """
    seeds = [(run.start, run.end) for run in strict_runs(view, variant, SEED_UNITS)]
    if not seeds:
        return [], ''
    motifs = (CANONICAL, variant)
    terminus = find_terminus(view, variant)
    tracts, pictures = [], []
    for lo, hi in _windows(seeds, len(view)):
        units = segment(view[lo:hi], motifs)
        labels = [label_unit(view[lo + a:lo + b], variant) for a, b in units]
        found, i = [], 0
        while i < len(units):
            if labels[i] not in 'Vva':
                i += 1
                continue
            j = i
            while j < len(units) and labels[j] in 'Vva':
                j += 1
            first, last = i, j - 1
            while first <= last and labels[first] == 'a':
                first += 1
            while last >= first and labels[last] == 'a':
                last -= 1
            if last - first + 1 >= min_units:
                start, end = lo + units[first][0], lo + units[last][1]
                if any(min(end, e) - max(start, s) >= 6 * SEED_UNITS - 2 for s, e in seeds):
                    run = labels[first:last + 1]
                    found.append([first, last, dict(start=start, end=end, units=len(run), exact_units=run.count('V'),
                                                    damaged_units=len(run) - run.count('V'), bridged_units=0)])
            i = j
        joined = []
        for first, last, tract in found:
            if joined:
                previous = joined[-1][2]
                between = range(joined[-1][1] + 1, first)
                if tract['start'] - previous['end'] <= MAX_BRIDGE_BP and not any(labels[k] in 'Cc' for k in between):
                    previous.update(end=tract['end'], units=previous['units'] + len(between) + tract['units'],
                                    exact_units=previous['exact_units'] + tract['exact_units'],
                                    damaged_units=previous['damaged_units'] + tract['damaged_units'],
                                    bridged_units=previous['bridged_units'] + len(between) + tract['bridged_units'])
                    joined[-1][1] = last
                    continue
            joined.append([first, last, tract])
        for n, (first, last, tract) in enumerate(joined):
            proximal = _beyond(labels, first, -1)
            if proximal == 'edge':
                proximal = 'interval_edge' if lo == 0 else 'unreadable'
            distal = _beyond(labels, last, +1)
            if distal not in ('canonical', 'junction'):
                at_terminus = tract['end'] >= terminus - 6 and len(view) - tract['end'] <= TERMINAL_ADAPTER_BP
                distal = 'terminus' if at_terminus else 'unreadable'
            tract.update(proximal_end=proximal, distal_end=distal,
                         complete=proximal in ('canonical', 'junction') and distal in ('canonical', 'junction', 'terminus'),
                         spacer_to_next_proximal_units=first - joined[n - 1][1] - 1 if n else None,
                         q_beyond_proximal=_mean_q(quals, tract['start'] - FLANK_Q_BP, tract['start']),
                         q_beyond_distal=_mean_q(quals, tract['end'], tract['end'] + FLANK_Q_BP))
            tracts.append(tract)
        if joined:
            pictures.append(_picture(labels, joined, max(0, joined[0][0] - 20), min(len(units), joined[-1][1] + 21)))
    tracts.sort(key=lambda t: t['start'])
    for previous, tract in zip(tracts, tracts[1:]):
        if tract['spacer_to_next_proximal_units'] is None:       # the tract before it lies in another window
            tract['spacer_to_next_proximal_units'] = int(round((tract['start'] - previous['end']) / 6.0))
    return tracts, ' ... '.join(pictures)


def _mean_q(quals, lo, hi):
    if quals is None:
        return None
    lo, hi = max(0, lo), min(len(quals), hi)
    if hi <= lo:
        return None
    return round(sum(quals[lo:hi]) / float(hi - lo), 1)


def _adjacent_unreadable_bp(view, variant, tracts, terminus):
    """Unreadable sequence touching tract ends, up to where two exact units in a row resume."""
    pair_c, pair_v = CANONICAL * 2, variant * 2
    spans = []
    for tract in tracts:
        if tract['distal_end'] == 'unreadable':
            hits = [p for p in (view.find(pair_c, tract['end']), view.find(pair_v, tract['end'])) if p != -1]
            limit = terminus if tract['end'] < terminus else max(tract['end'], len(view) - TERMINAL_ADAPTER_BP)
            spans.append((tract['end'], min(hits + [limit])))
        if tract['proximal_end'] == 'unreadable':
            hits = [p + 12 for p in (view.rfind(pair_c, 0, tract['start']), view.rfind(pair_v, 0, tract['start'])) if p != -1]
            spans.append((max(hits + [0]), tract['start']))
    total, covered_to = 0, 0
    for a, b in sorted(spans):
        a = max(a, covered_to)
        if b > a:
            total += b - a
            covered_to = b
    return total


def _distal_unreadable_bp(view, variant, quals, terminus):
    """Sequence within DISTAL_ZONE_BP of the terminus that holds no exact repeat unit for at least
    UNREADABLE_MIN_BP and has a mean base quality below UNREADABLE_MAX_Q. None without qualities."""
    if quals is None:
        return None
    zone_start = max(0, terminus - DISTAL_ZONE_BP)
    total, position = 0, zone_start
    for match in _exact_units((CANONICAL, variant)).finditer(view, zone_start, terminus):
        if match.start() - position >= UNREADABLE_MIN_BP and sum(quals[position:match.start()]) < UNREADABLE_MAX_Q * (match.start() - position):
            total += match.start() - position
        position = match.end()
    return total


def summarize_variant_tolerant(seq, qualities, start, end, motif, min_units, read_data):
    """Tolerant counterpart of variant_support_v2.summarize_variant: same three return values,
    with the extra per-read and per-tract fields listed in TOLERANT_READ_COLUMNS / TOLERANT_TRACT_COLUMNS."""
    variant = canonical_frame(motif)
    telomere = seq[start:end]
    c_rich = telomere.count('CCCTAA') + telomere.count(reverse_complement_iupac(variant))
    g_rich = telomere.count(CANONICAL) + telomere.count(variant)
    as_c_strand = c_rich > g_rich or (c_rich == g_rich and start < 100 and not end > len(seq) - 100)
    view = reverse_complement_iupac(telomere) if as_c_strand else telomere
    quals = None
    if qualities is not None and len(qualities) >= end:
        quals = list(qualities[start:end])
        if as_c_strand:
            quals.reverse()

    def to_read(a, b):
        return (end - b, end - a) if as_c_strand else (start + a, start + b)

    tracts, picture = call_tracts(view, variant, max(2, min_units), quals)
    terminus = find_terminus(view, variant)
    in_read_order = sorted(tracts, key=lambda t: to_read(t['start'], t['end'])[0])
    intervals = [to_read(t['start'], t['end']) for t in in_read_order]
    public, rows, details = characterize_intervals(
        seq, qualities, start, end, intervals, motif, read_data.get('_variant_cigar', []), read_data['is_reverse'],
        read_data['query_name'], read_data['_ranking_fields']['record_digest'], min_units=min_units, phases=None,
        strict_definition=False)
    from_terminus = sorted(tracts, key=lambda t: -t['end'])
    rank = {id(t): n for n, t in enumerate(from_terminus, 1)}
    for row, tract in zip(rows, in_read_order):
        row.update(nonoverlapping_units=tract['units'], units=tract['units'], exact_units=tract['exact_units'],
                   damaged_units=tract['damaged_units'], bridged_units=tract['bridged_units'],
                   proximal_end=tract['proximal_end'], distal_end=tract['distal_end'], complete=tract['complete'],
                   tract_index_from_terminus=rank[id(tract)], dist_to_terminus_bp=max(0, terminus - tract['end']),
                   spacer_to_next_proximal_units=tract['spacer_to_next_proximal_units'],
                   q_beyond_proximal=tract['q_beyond_proximal'], q_beyond_distal=tract['q_beyond_distal'])
    offset = details['query_forward_offset']
    units = sum(t['units'] for t in tracts)
    public.update(
        variant_engine='tolerant',
        telomere_start=start + offset, telomere_end=end + offset,
        telomere_terminus=to_read(terminus, terminus)[0] + offset,
        telomere_strand='C' if as_c_strand else 'G',
        variant_units=units, variant_exact_units=sum(t['exact_units'] for t in tracts),
        variant_bridged_units=sum(t['bridged_units'] for t in tracts),
        variant_fraction=round(min(1.0, units * 6.0 / terminus), 5) if terminus else None,
        variant_tract_units=','.join(str(t['units']) for t in from_terminus) if tracts else None,
        variant_complete_tracts=sum(t['complete'] for t in tracts),
        variant_unreadable_adjacent_bp=_adjacent_unreadable_bp(view, variant, tracts, terminus),
        distal_unreadable_bp=_distal_unreadable_bp(view, variant, quals, terminus),
        variant_structure=picture or None)
    return public, rows, details
