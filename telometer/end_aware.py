#!/usr/bin/env python3
"""End-aware mode (`--end_aware TRUE`): which chromosome end a read comes from, judged from the telomere-adjacent
fragment alone.

Why a separate mode
    Capture libraries are digested with frequent cutters (HinfI and RsaI in the Telometer protocol), so a read keeps
    only the subtelomere between its telomere and the first restriction site, about 120 bp on most chromosome ends.
    What follows on the read is usually unrelated genomic fragments ligated on at restriction sites. A whole-read
    alignment therefore places many reads by their telomere repeats or by a ligated fragment, not by their subtelomere.

What the mode does, per measured read
    1. Orientation. The read is turned so that it starts with the C-rich telomere and runs inward (T orientation).
    2. Boundary. The last canonical repeat doublet (CCCTAACCCTAA) at or before Telometer's telomere end.
    3. In-silico digestion of the read. The query is the read from that boundary to the first intact restriction
       site; a read with no site keeps everything up to MAX_FRAGMENT_BP.
    4. In-silico digestion of the reference. Every reference chromosome end is cut at its own first site, so sequence
       ligated on beyond the true fragment has nothing to align to.
    5. Scoring per arm. The query is aligned to every digested reference end that shares k-mers with it; an arm's
       score is that of its best haplotype. The best arm is compared with each rival only where both reference ends
       have sequence, because ends are masked to different depths and cut at different sites, and an arm must not win
       by starting earlier or reaching further.
    6. Outcome. `arm` when one arm leads every other by MIN_MARGIN; `family` when it does not (the arms it fails to
       lead are listed with it); otherwise the read is not placed by the reference.

The end catalogue (`--end_catalog`)
    One cell line has a fixed set of chromosome ends, and each end carries its own pattern of variant repeats next to
    the subtelomere. A catalogue describes every end of one line by the rare 16-mers of the last 800 bp of telomere
    plus the fragment, and gives each end an id and, where it is known, its arm or family of arms. A read is put on
    the end whose description it resembles most (cosine similarity of rarity-weighted 16-mer sets), provided the
    resemblance is high enough and clearly better than to the next end. The read then takes that end's assignment,
    which can rest on evidence no single capture read carries (whole-genome reads of the line, for instance).
    A read the catalogue does not place falls back on the reference, if one was given.

What is reported per read
    `chr_arm`      the arm (chr7q), or the arms of the family joined by `|`, or empty when the assignment failed
    `end_id`       the catalogued end the read sits on, when a catalogue is used and places it
    `end_status`   `arm`, `family` or `failed`

The reference
    A FASTA (optionally gzipped) of chromosome ends from one or more assemblies, in the layout of Telogator2's
    `telogator-ref.fa.gz`: contig names ending in `_chr<N><p|q>` (or just `chr<N><p|q>`), with the telomere masked by
    N at the start of p-arm contigs and at the end of q-arm contigs. A contig without terminal N is taken to begin
    (p) or end (q) at the telomere boundary.

Alignment uses edlib, an optional dependency: `pip install "telometer[end_aware]"`.
"""
from __future__ import annotations

import json
import math
import os
import re
from collections import Counter
from typing import NamedTuple

import numpy as np

from .telometer_variant_support import reverse_complement_iupac

DEFAULT_SITES = ('GANTC', 'GTAC')      # HinfI, RsaI: the enzymes of the Telometer capture protocol
MAX_FRAGMENT_BP = 4000                 # longest fragment kept from a read or a reference end that has no site
MIN_FRAGMENT_BP = 20                   # a shorter read fragment is not scored
MIN_ALIGNED_BP = 40                    # alignment columns the best reference end must cover ...
MIN_IDENTITY = 0.85                    # ... and the identity it must reach, for a read to be placed at all
MIN_MARGIN = 0.05                      # lead over every other arm (share of a perfect score) needed to name an arm;
                                       # arms the best one does not lead by this much are listed as candidates
SEED_K = 11                            # reference ends are shortlisted by the k-mers they share with the read fragment
SHORTLIST_SHARE = 0.5                  # ... keeping every end with at least this share of the best end's count
SHORTLIST_MAX = 80
RIVAL_MIN_COLUMNS = 20                 # a rival arm with a shorter alignment than this is ignored
EDGE_SLACK = 5                         # an alignment within this many bp of a reference end's edge reached that edge
MATCH, MISMATCH, GAP_OPEN, GAP_EXTEND = 2, -4, -4, -2
CANONICAL_DOUBLET = re.compile('(?=(CCCTAACCCTAA))')
ARM_NAME = re.compile(r'(?:^|_)(chr(?:[0-9]+|[XY]))([pq])$')
IUPAC = {'A': 'A', 'C': 'C', 'G': 'G', 'T': 'T', 'N': '[ACGT]', 'R': '[AG]', 'Y': '[CT]', 'S': '[CG]', 'W': '[AT]', 'K': '[GT]',
         'M': '[AC]', 'B': '[CGT]', 'D': '[AGT]', 'H': '[ACT]', 'V': '[ACG]'}
_CIGAR = re.compile(r'(\d+)([=XID])')

# The catalogue: how an end is described and when a read is put on it.
CATALOG_FORMAT = 'telometer-end-catalog/1'
CATALOG_K = 16                         # ends are described by k-mers of this length ...
CATALOG_TELOMERE_BP = 800              # ... taken from this much telomere next to the boundary, plus the fragment
CATALOG_MIN_READS = 3                  # a k-mer describes ends only if it recurs in at least this many reads ...
CATALOG_MAX_SHARE = 0.25               # ... and in at most this share of them
CATALOG_MIN_KMERS = 25                 # a read with fewer describing k-mers is not placed
CATALOG_MIN_SIMILARITY = 0.25          # similarity to the best end, and ...
CATALOG_MIN_LEAD = 0.10                # ... its lead over the next end, needed to place a read

STATUSES = ('arm', 'family', 'failed')
# In end-aware mode these replace `chromosome` and `arm` at the front of the main table ...
END_ASSIGNMENT_COLUMNS = ['chr_arm', 'end_id', 'end_status', 'aligned_contig']
# ... and these follow every other column.
END_AWARE_COLUMNS = ['end_similarity', 'end_identity', 'end_margin', 'end_reference', 'end_fragment_bp', 'end_tail_bp']


class EndUnit(NamedTuple):
    name: str          # reference contig
    arm: str           # chr7q
    sequence: str      # T-oriented, from the telomere boundary to its first restriction site


def site_pattern(sites=DEFAULT_SITES):
    """Compiled pattern matching any of the recognition sites (IUPAC codes allowed) on either strand."""
    if isinstance(sites, str):
        sites = [s for s in sites.replace(' ', '').split(',') if s]
    if not sites:
        raise ValueError('--end_sites needs at least one recognition site')
    forms = set()
    for site in sites:
        site = site.upper()
        if not site or any(base not in IUPAC for base in site):
            raise ValueError(f'--end_sites: {site!r} is not a recognition site written in IUPAC codes')
        if len(site) < 4:
            raise ValueError(f'--end_sites: {site!r} is shorter than 4 bp')
        forms.update((site, reverse_complement_iupac(site)))
    return re.compile('|'.join(''.join(IUPAC[base] for base in form) for form in sorted(forms)))


def _first_site_end(sequence, pattern, start=0):
    match = pattern.search(sequence, max(0, start))
    return match.end() if match else None


def read_fragment(sequence, telomere_start, telomere_end, pattern):
    """(T-oriented read, boundary, end of the fragment) for a read as sequenced, or None without a boundary.

    The read is turned so that it starts with the C-rich telomere; the boundary is the last canonical repeat doublet at
    or before the called telomere end; the fragment runs from there to the first intact restriction site."""
    telomere = sequence[telomere_start:telomere_end]
    if telomere.count('CCCTAA') >= telomere.count('TTAGGG'):
        oriented, start, end = sequence, telomere_start, telomere_end
    else:
        oriented = reverse_complement_iupac(sequence)
        start, end = len(sequence) - telomere_end, len(sequence) - telomere_start
    boundary = None
    for match in CANONICAL_DOUBLET.finditer(oriented, start, min(len(oriented), end + 12)):
        boundary = match.start() + 12
    if boundary is None:
        return None
    cut = _first_site_end(oriented, pattern, boundary - 4)
    stop = min(cut if cut is not None else len(oriented), boundary + MAX_FRAGMENT_BP)
    return oriented, boundary, stop


def load_end_reference(path, sites=DEFAULT_SITES, digest=True):
    """Reference chromosome ends, T-oriented and (unless digest is False) cut at their first site: list of EndUnit."""
    import pysam
    pattern = site_pattern(sites)
    units, unnamed = [], []
    with pysam.FastxFile(str(path)) as handle:
        for record in handle:
            match = ARM_NAME.search(record.name)
            if match is None:
                unnamed.append(record.name)
                continue
            arm = match.group(1) + match.group(2)
            sequence = record.sequence.upper()
            lead, trail = len(sequence) - len(sequence.lstrip('N')), len(sequence) - len(sequence.rstrip('N'))
            if lead or trail:
                at_start = lead >= trail                      # where the masked telomere sits
            else:
                at_start = match.group(2) == 'p'
            oriented = sequence[lead:] if at_start else reverse_complement_iupac(sequence[:len(sequence) - trail])
            oriented = oriented[:MAX_FRAGMENT_BP]
            cut = _first_site_end(oriented, pattern) if digest else None
            fragment = oriented[:cut] if cut is not None else oriented
            if 'N' in fragment:                               # an assembly gap inside the fragment: keep what precedes it
                fragment = fragment[:fragment.index('N')]
            if fragment:
                units.append(EndUnit(record.name, arm, fragment))
    if not units:
        hint = f' (for example {unnamed[0]!r})' if unnamed else ''
        raise ValueError(f'--end_reference {path}: no contig name ends in chr<N>p or chr<N>q{hint}')
    return units


def _local(fragment, unit, edlib):
    """Best-scoring local stretch shared by a read fragment and a reference end.

    Returns (score, read_start, read_end, matches, columns, unit_start, unit_end). edlib fits the shorter sequence
    inside the longer one end to end; scoring that path with match/mismatch/gap values and keeping its best contiguous
    part lets unrelated sequence at either end (variant repeats the reference masks, a ligated fragment) drop out, as a
    local alignment would. The shorter sequence is the one fitted, so the path is never spread thin over a longer one."""
    if not fragment or not unit:
        return 0, 0, 0, 0, 0, 0, 0
    if len(unit) <= len(fragment):
        found = edlib.align(unit, fragment, mode='HW', task='path')
        r, u, read_ops, unit_ops = found['locations'][0][0], 0, '=XD', '=XI'
    else:
        found = edlib.align(fragment, unit, mode='HW', task='path')
        r, u, read_ops, unit_ops = 0, found['locations'][0][0], '=XI', '=XD'
    best = (0, 0, 0, 0, 0, 0, 0)
    score = matches = columns = 0
    r0 = u0 = 0
    for count, op in _CIGAR.findall(found['cigar']):
        n = int(count)
        if op == '=':
            if score <= 0:
                score, r0, u0, matches, columns = 0, r, u, 0, 0
            score += MATCH * n
            matches += n
            columns += n
            r += n
            u += n
            if score > best[0]:
                best = (score, r0, r, matches, columns, u0, u)
            continue
        score += MISMATCH * n if op == 'X' else GAP_OPEN + GAP_EXTEND * (n - 1)
        if op in read_ops:
            r += n
        if op in unit_ops:
            u += n
        columns += n
        if score <= 0:
            score = 0
    return best


class EndScorer:
    """Scores read fragments against digested reference ends. Built once per worker process."""

    def __init__(self, units, sites=DEFAULT_SITES):
        try:
            import edlib
        except ImportError as error:
            raise ImportError('--end_aware needs edlib, an optional dependency: pip install "telometer[end_aware]" '
                              '(or pip install edlib)') from error
        self._edlib = edlib
        seen, unique = set(), []
        for unit in units:                                 # haplotypes often share a fragment: score each once per arm
            if (unit.arm, unit.sequence) not in seen:
                seen.add((unit.arm, unit.sequence))
                unique.append(unit)
        self.units = unique
        self._seeds = {}
        for index, unit in enumerate(self.units):
            for start in range(len(unit.sequence) - SEED_K + 1):
                self._seeds.setdefault(unit.sequence[start:start + SEED_K], set()).add(index)
        self.pattern = site_pattern(sites)
        self.arms = sorted({unit.arm for unit in self.units})

    # -- read side -----------------------------------------------------------------------------------------------
    def fragment(self, sequence, telomere_start, telomere_end):
        """(T-oriented read, boundary, end of the query) for a read as sequenced, or None without a boundary."""
        return read_fragment(sequence, telomere_start, telomere_end, self.pattern)

    # -- scoring -------------------------------------------------------------------------------------------------
    def _best_per_arm(self, query):
        """{arm: (score, unit index, read_start, read_end, matches, columns, unit_start, unit_end)} over the reference
        ends that share k-mers with the query."""
        edlib = self._edlib
        shared = Counter()
        for start in range(len(query) - SEED_K + 1):
            for index in self._seeds.get(query[start:start + SEED_K], ()):
                shared[index] += 1
        if not shared:
            return {}
        ranked = shared.most_common(SHORTLIST_MAX)
        shortlist = [index for index, count in ranked if count >= SHORTLIST_SHARE * ranked[0][1]]
        best = {}
        for i in shortlist:
            unit = self.units[i]
            found = _local(query, unit.sequence, edlib)
            if found[0] > best.get(unit.arm, (0,))[0]:
                best[unit.arm] = (found[0], i) + found[1:]
        return best

    def assign(self, sequence, telomere_start, telomere_end):
        """What the reference says about one read (sequence as sequenced, telomere interval as Telometer called it):
        end_status `arm`, `family` or `unplaced`, the arm, the candidate arms, and the alignment figures."""
        out = dict(end_status='unplaced', end_arm=None, end_candidates=None, end_identity=None, end_margin=None,
                   end_reference=None, end_fragment_bp=None, end_tail_bp=None)
        located = self.fragment(sequence, telomere_start, telomere_end)
        if located is None:
            return out
        oriented, boundary, stop = located
        query = oriented[boundary:stop]
        if len(query) < MIN_FRAGMENT_BP:
            return out
        best = self._best_per_arm(query)
        if not best:
            return out
        ranked = sorted(best.items(), key=lambda item: (-item[1][0], item[0]))
        arm, (score, index, q_start, q_end, matches, columns, _, _) = ranked[0]
        identity = matches / columns if columns else 0.0
        if columns < MIN_ALIGNED_BP or identity < MIN_IDENTITY:
            return out
        edlib, unit = self._edlib, self.units[index]
        margin, candidates = 1.0, [arm]
        for rival, (_, rival_index, r_start, r_end, _, rival_columns, t_start, t_end) in ranked[1:]:
            if rival_columns < RIVAL_MIN_COLUMNS:
                continue
            rival_unit = self.units[rival_index]
            # Compare the two arms only where both reference ends have sequence. A rival whose alignment begins at the
            # first base of its unit, or stops at its last, ran out of reference there (masking depth, its own
            # restriction site), which says nothing about the read; a rival that stops inside its unit truly diverges.
            lo = q_start if t_start > EDGE_SLACK else max(q_start, r_start)
            hi = q_end if len(rival_unit.sequence) - t_end > EDGE_SLACK else min(q_end, r_end)
            if hi - lo < MIN_ALIGNED_BP:
                margin = min(margin, 0.0)                     # too little in common to tell the two arms apart
                candidates.append(rival)
                continue
            shared = query[lo:hi]
            lead = (_local(shared, unit.sequence, edlib)[0] -
                    _local(shared, rival_unit.sequence, edlib)[0]) / float(MATCH * len(shared))
            margin = min(margin, lead)
            if lead < MIN_MARGIN:
                candidates.append(rival)
        named = margin >= MIN_MARGIN
        out.update(end_status='arm' if named else 'family', end_arm=arm if named else None,
                   end_candidates='|'.join(candidates), end_identity=round(identity, 3), end_margin=round(margin, 3),
                   end_reference=unit.name, end_fragment_bp=q_end - q_start, end_tail_bp=len(oriented) - (boundary + q_end))
        return out


_BASE_CODE = np.full(256, 255, dtype=np.uint8)
for _letters, _code in (('Aa', 0), ('Cc', 1), ('Gg', 2), ('Tt', 3)):
    for _letter in _letters:
        _BASE_CODE[ord(_letter)] = _code


def _encode(kmers, k):
    """k-mers written as numbers, two bits a base (A, C, G, T in that order, so the numbers sort as the k-mers do)."""
    if len(kmers) == 0:
        return np.empty(0, dtype=np.uint64)
    bases = _BASE_CODE[np.frombuffer(''.join(kmers).encode('ascii'), dtype=np.uint8)].reshape(len(kmers), k).astype(np.uint64)
    return (bases << (2 * np.arange(k - 1, -1, -1, dtype=np.uint64))).sum(axis=1, dtype=np.uint64)


def _decode(code, k):
    return ''.join('ACGT'[(int(code) >> (2 * (k - 1 - position))) & 3] for position in range(k))


def _describing_kmers(text, k):
    """The distinct k-mers of a signature as sorted numbers (see _encode), without those of the plain canonical repeat
    and without any that holds a letter other than A, C, G, T. As numbers, the k-mers of many thousands of reads stay
    small in memory."""
    if not text or len(text) < k:
        return np.empty(0, dtype=np.uint64)
    bases = _BASE_CODE[np.frombuffer(text.encode('ascii', 'replace'), dtype=np.uint8)]
    windows = np.lib.stride_tricks.sliding_window_view(bases, k)
    windows = windows[(windows != 255).all(axis=1)].astype(np.uint64)
    codes = np.unique((windows << (2 * np.arange(k - 1, -1, -1, dtype=np.uint64))).sum(axis=1, dtype=np.uint64))
    canonical = 'CCCTAA' * (k // 6 + 2)
    return codes[~np.isin(codes, _encode([canonical[i:i + k] for i in range(6)], k))]


def _columns(kept, own):
    """Where a read's k-mers sit among the kept ones (both sorted): the columns of those that are kept."""
    if not len(kept) or not len(own):
        return np.empty(0, dtype=np.int64)
    at = np.minimum(np.searchsorted(kept, own), len(kept) - 1)
    return at[kept[at] == own]


def describe_reads(signatures, k=CATALOG_K):
    """What tells the reads of a line apart: the k-mers kept (sorted numbers), their rarity weights, and for each read
    the columns of the kept k-mers it holds. A k-mer is kept if it recurs in at least CATALOG_MIN_READS reads and in at
    most CATALOG_MAX_SHARE of them. Every read counts, with or without a signature."""
    per_read = [_describing_kmers(text, k) for text in signatures]
    if not sum(map(len, per_read)):
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=np.float32), [np.empty(0, dtype=np.int64) for _ in per_read]
    codes, counts = np.unique(np.concatenate(per_read), return_counts=True)
    keep = (counts >= CATALOG_MIN_READS) & (counts <= CATALOG_MAX_SHARE * len(per_read))
    kept = codes[keep]
    idf = np.log(len(per_read) / counts[keep]).astype(np.float32)
    return kept, idf, [_columns(kept, own) for own in per_read]


class EndCatalog:
    """The chromosome ends of one cell line, each described by rarity-weighted k-mers, with what is known of its arm.

    Needs numpy only. Build one with EndCatalog.build, keep it with save, read it with EndCatalog.load."""

    def __init__(self, kmers, idf, centroids, end_ids, statuses, chr_arms, params):
        self.kmers = [str(kmer) for kmer in kmers]
        self.idf = np.asarray(idf, dtype=np.float32)
        self.centroids = np.asarray(centroids, dtype=np.float32)       # ends x k-mers; every row has length 1
        self.end_ids = [str(end) for end in end_ids]
        self.statuses = [str(status) for status in statuses]
        self.chr_arms = [str(arm) if arm else None for arm in chr_arms]
        self.params = dict(params)
        if not (len(self.end_ids) == len(self.statuses) == len(self.chr_arms) == self.centroids.shape[0]):
            raise ValueError('end catalogue: the ends and their descriptions do not line up')
        if self.centroids.shape[1] != len(self.kmers) or len(self.idf) != len(self.kmers):
            raise ValueError('end catalogue: the k-mers and their weights do not line up')
        for status in self.statuses:
            if status not in STATUSES:
                raise ValueError(f'end catalogue: {status!r} is not one of {", ".join(STATUSES)}')
        if self.params['k'] > 32 or any(len(kmer) != self.params['k'] for kmer in self.kmers):
            raise ValueError('end catalogue: its k-mers are not of the length it states')
        codes = _encode(self.kmers, self.params['k'])
        self._order = np.argsort(codes, kind='stable')          # column of each k-mer once the k-mers are sorted
        self._sorted = codes[self._order]
        self.pattern = site_pattern(self.params['sites'])

    # -- reading and writing -----------------------------------------------------------------------------------
    def save(self, path):
        rows, columns = np.nonzero(self.centroids)
        with open(path, 'wb') as handle:
            np.savez_compressed(
                handle, format=np.array(CATALOG_FORMAT), params=np.array(json.dumps(self.params, sort_keys=True)),
                kmers=np.array(self.kmers, dtype='S'), idf=self.idf, shape=np.array(self.centroids.shape),
                rows=rows.astype(np.int32), columns=columns.astype(np.int32), values=self.centroids[rows, columns],
                end_id=np.array(self.end_ids, dtype='U'), end_status=np.array(self.statuses, dtype='U'),
                chr_arm=np.array([arm or '' for arm in self.chr_arms], dtype='U'))

    @classmethod
    def load(cls, path):
        if not os.path.isfile(path):
            raise ValueError(f'--end_catalog {path}: no such file')
        try:
            with np.load(path, allow_pickle=False) as stored:
                if str(stored['format']) != CATALOG_FORMAT:
                    raise ValueError(f"format {str(stored['format'])!r}")
                centroids = np.zeros(tuple(stored['shape']), dtype=np.float32)
                centroids[stored['rows'], stored['columns']] = stored['values']
                return cls([kmer.decode('ascii') for kmer in stored['kmers']], stored['idf'], centroids, stored['end_id'],
                           stored['end_status'], stored['chr_arm'], json.loads(str(stored['params'])))
        except Exception as error:                              # numpy reports a foreign file in several ways
            raise ValueError(f'--end_catalog {path}: not a Telometer end catalogue ({CATALOG_FORMAT})') from error

    # -- building ----------------------------------------------------------------------------------------------
    @classmethod
    def build(cls, signatures, groups, labels, sites=DEFAULT_SITES, description=''):
        """A catalogue from reads already grouped into ends.

        signatures   one per read: EndCatalog.signature_of(...) (None or '' for a read without one)
        groups       one per read: the id of the end the read belongs to, or None for a read in no end
        labels       {end id: (status, chr_arm)} in the order the ends are to be kept; status is `arm` (chr_arm an
                     arm such as chr7q), `family` (chr_arm the arms joined by `|`) or `failed` (chr_arm None)
        Every read counts towards how rare a k-mer is; only grouped reads shape the description of an end."""
        if isinstance(sites, str):
            sites = [site for site in sites.replace(' ', '').split(',') if site]
        kept, idf, held = describe_reads(signatures, CATALOG_K)
        if not len(kept):
            raise ValueError('end catalogue: no k-mer recurs in enough reads; too few reads, or too few ends')
        members = {}
        for read, group in enumerate(groups):
            if group is not None and group in labels:
                members.setdefault(group, []).append(read)
        end_ids = [end for end in labels if end in members]
        centroids = np.zeros((len(end_ids), len(kept)), dtype=np.float64)
        for row, end in enumerate(end_ids):
            for read in members[end]:
                columns = held[read]
                if len(columns):
                    weights = idf[columns].astype(np.float64)
                    centroids[row, columns] += weights / math.sqrt(float(weights @ weights))
            length = math.sqrt(float(centroids[row] @ centroids[row]))
            if length == 0:
                raise ValueError(f'end catalogue: the reads of {end} share no describing k-mer')
            centroids[row] /= length
        params = dict(k=CATALOG_K, telomere_bp=CATALOG_TELOMERE_BP, min_kmers=CATALOG_MIN_KMERS, min_similarity=CATALOG_MIN_SIMILARITY,
                      min_lead=CATALOG_MIN_LEAD, sites=list(sites), reads=len(signatures), reads_in_ends=sum(map(len, members.values())),
                      description=description)
        return cls([_decode(code, CATALOG_K) for code in kept], idf, centroids, end_ids, [labels[end][0] for end in end_ids],
                   [labels[end][1] for end in end_ids], params)

    # -- placing a read ----------------------------------------------------------------------------------------
    def signature(self, sequence, telomere_start, telomere_end):
        return self.signature_of(sequence, telomere_start, telomere_end, self.pattern, self.params['telomere_bp'])

    @staticmethod
    def signature_of(sequence, telomere_start, telomere_end, pattern, telomere_bp=CATALOG_TELOMERE_BP):
        """The part of a read that tells ends apart: the telomere next to the boundary, then the fragment."""
        located = read_fragment(sequence, telomere_start, telomere_end, pattern)
        if located is None:
            return None
        oriented, boundary, stop = located
        return oriented[max(0, boundary - telomere_bp):stop]

    def place(self, signature):
        """(row of the end or None, similarity to the best end, lead over the next end)."""
        if not signature:
            return None, None, None
        columns = np.sort(self._order[_columns(self._sorted, _describing_kmers(signature, self.params['k']))])
        if len(columns) < self.params['min_kmers']:
            return None, None, None
        weights = self.idf[columns]
        scores = self.centroids[:, columns] @ weights / math.sqrt(float(weights @ weights))
        best = int(np.argmax(scores))
        top = float(scores[best])
        lead = top - float(np.max(np.delete(scores, best))) if len(scores) > 1 else top
        if top < self.params['min_similarity'] or lead < self.params['min_lead']:
            return None, top, lead
        return best, top, lead


class EndCaller:
    """The assignment of one read, from a catalogue, a reference, or both. Built once per worker process."""

    def __init__(self, units=None, sites=DEFAULT_SITES, catalog=None):
        if units is None and catalog is None:
            raise ValueError('end-aware mode needs a reference of chromosome ends, an end catalogue, or both')
        self.scorer = EndScorer(units, sites) if units is not None else None
        self.catalog = catalog

    def call(self, sequence, telomere_start, telomere_end):
        """chr_arm, end_id, end_status and the END_AWARE_COLUMNS for one read as sequenced."""
        out = dict(chr_arm=None, end_id=None, end_status='failed', end_similarity=None, end_identity=None, end_margin=None,
                   end_reference=None, end_fragment_bp=None, end_tail_bp=None)
        if self.scorer is not None:
            scored = self.scorer.assign(sequence, telomere_start, telomere_end)
            for key in ('end_identity', 'end_margin', 'end_reference', 'end_fragment_bp', 'end_tail_bp'):
                out[key] = scored[key]
            if scored['end_status'] == 'arm':
                out.update(end_status='arm', chr_arm=scored['end_arm'])
            elif scored['end_status'] == 'family':
                out.update(end_status='family', chr_arm=scored['end_candidates'])
        if self.catalog is not None:
            row, similarity, _ = self.catalog.place(self.catalog.signature(sequence, telomere_start, telomere_end))
            if similarity is not None:
                out['end_similarity'] = round(similarity, 3)
            if row is not None:                                # the end's assignment stands for all of its reads
                out.update(end_id=self.catalog.end_ids[row], end_status=self.catalog.statuses[row], chr_arm=self.catalog.chr_arms[row])
        return out


class EndCollector:
    """What `telometer build` keeps of each measured read: its signature and, with a reference, what the reference
    says about it. Stands in for an EndCaller in the worker processes."""

    def __init__(self, units=None, sites=DEFAULT_SITES):
        self.scorer = EndScorer(units, sites) if units is not None else None
        self.pattern = site_pattern(sites)

    def call(self, sequence, telomere_start, telomere_end):
        out = {'_end_signature': EndCatalog.signature_of(sequence, telomere_start, telomere_end, self.pattern),
               '_end_reference_status': None, '_end_reference_arm': None, '_end_reference_candidates': None}
        if self.scorer is not None:
            scored = self.scorer.assign(sequence, telomere_start, telomere_end)
            out.update(_end_reference_status=scored['end_status'], _end_reference_arm=scored['end_arm'],
                       _end_reference_candidates=scored['end_candidates'])
        return out


def summarize(rows):
    """Counts for the console: reads per end_status, and how many sit on a catalogued end."""
    counts = Counter(row.get('end_status') for row in rows)
    out = {key: counts.get(key, 0) for key in STATUSES}
    out['on_catalogued_end'] = sum(row.get('end_id') is not None for row in rows)
    return out
