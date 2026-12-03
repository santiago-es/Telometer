#!/usr/bin/env python3
"""Exact 6-mer variant support and repeat-screened proximal-flank proxy.

Coordinates in computations are relative to available SEQ in original sequencing
orientation. Public *_forward coordinates add the original-orientation leading
hard-clip offset, when present. No absent sequence is recovered or invented.
"""
from __future__ import annotations
from functools import lru_cache
import re
import warnings
from typing import NamedTuple
import numpy as np
from .telometer_variant_support import reverse_complement_iupac

BASE_COLUMNS = ['chromosome', 'reference_start', 'reference_end', 'telomere_length',
                'read_id', 'mapping_quality', 'read_length', 'arm', 'direction']
VARIANT_COLUMNS = ['variant_motif', 'variant_present', 'variant_tract_count',
                   'variant_supported_bp', 'variant_repeat_equivalents', 'pre_variant_bp',
                   'pre_variant_status', 'anchor_status', 'telomeric_query_side',
                   'weak_proximal_variant_evidence', 'variant_boundary_truncated', 'variant_overlap_flag']
TRACT_COLUMNS = ['read_id', 'record_id', 'tract_id', 'query_start_forward', 'query_end_forward',
                 'span_bp', 'supported_bp', 'nonoverlapping_units', 'mean_q', 'min_q',
                 'boundary_left_truncated', 'boundary_right_truncated', 'touches_telomere_start',
                 'touches_telomere_end', 'touches_query_start', 'touches_query_end',
                 'sequence_left_missing', 'sequence_right_missing', 'overlap_flag', 'phase_template']


class PeriodicRun(NamedTuple):
    start: int
    end: int
    phase: str


@lru_cache(maxsize=32)
def motif_family(motif):
    """Deduplicated rotations/RCs; deterministic, cached per process."""
    motif = motif.upper()
    rc = reverse_complement_iupac(motif)
    return tuple(sorted({s[i:] + s[:i] for s in (motif, rc) for i in range(6)}))


def minimum_period(motif):
    return next(p for p in (1, 2, 3, 6) if motif == motif[:p] * (6//p))


def validate_variant_options(motif=None, min_units=None, emit_warnings=True):
    if motif is None:
        if min_units is not None:
            raise ValueError('--min-variant-units requires --variant-motif')
        return None, 2
    motif = str(motif).upper()
    if re.fullmatch('[ACGT]{6}', motif) is None:
        raise ValueError('--variant-motif must be exactly six A/C/G/T bases (not a regex)')
    if motif in motif_family('TTAGGG'):
        raise ValueError('The variant motif must not be canonical-equivalent under rotation/RC')
    units = 2 if min_units is None else min_units
    if isinstance(units, bool) or not isinstance(units, int) or units < 2:
        raise ValueError('--min-variant-units must be an integer at least 2')
    if emit_warnings and (minimum_period(motif) < 6 or len(set(motif)) <= 2):
        warnings.warn('Low-complexity variant motif: periodicity/base diversity may reduce specificity; '
                      'exact support is not biological validation.', UserWarning, stacklevel=2)
    return motif, units


@lru_cache(maxsize=32)
def _motif_search(motif):
    family = motif_family(motif)
    # Lookahead enumerates overlapping 6-bp hits, never consumes a gap.
    pattern = re.compile('(?=(' + '|'.join(family) + '))')
    # A phase key is the six-base periodic template at absolute query indices mod 6.
    phase_keys = {(m, r): (m[-r:] + m[:-r] if r else m) for m in family for r in range(6)}
    return pattern, phase_keys


def strict_runs(seq, motif, min_units=2):
    """Maximal phase-consistent covered runs; no unsupported-gap/phase bridging.

    Adjacent/overlapping exact hits may join ONLY within the identical global
    periodic template. Distinct templates remain separate, including overlaps.
    Partial end units can be covered by overlapping exact hits; admission still
    requires floor(span/6) >= min_units non-overlapping complete units.
    """
    if not seq:
        return []
    pattern, phase_keys = _motif_search(motif.upper())
    current, finished = {}, []
    for hit in pattern.finditer(seq):
        start, end = hit.start(), hit.start() + 6
        phase = phase_keys[(hit.group(1), start % 6)]
        previous = current.get(phase)
        if previous is not None and start <= previous[1]:
            current[phase] = (previous[0], max(previous[1], end))
        else:
            if previous is not None:
                finished.append(PeriodicRun(previous[0], previous[1], phase))
            current[phase] = (start, end)
    finished.extend(PeriodicRun(s, e, phase) for phase, (s, e) in current.items())
    # Same-template overlaps/containments already coalesced, distinct phases are not.
    return sorted(set(r for r in finished if r.end-r.start >= 6*min_units))


def union_intervals(intervals):
    merged = []
    for s, e in sorted((int(s), int(e)) for s, e in intervals if e > s):
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(e, merged[-1][1]))
        else:
            merged.append((s, e))
    return merged


def union_bp(intervals):
    return sum(e-s for s, e in union_intervals(intervals))


def overlap_flags(intervals):
    # Sorted sweep: mark every member of a positive-overlap group, not adjacency.
    indexed = sorted((s, e, i) for i, (s, e) in enumerate(intervals))
    flags = [False] * len(indexed)
    active = []
    for s, e, i in indexed:
        active = [(pe, pi) for pe, pi in active if pe > s]
        for _, pi in active:
            flags[pi] = flags[i] = True
        active.append((e, i))
    return flags


def coverage_prefix(length, runs):
    if not runs:
        return None
    mask = np.zeros(length, dtype=np.uint8)
    for run in runs:
        mask[run.start:run.end] = 1
    prefix = np.empty(length+1, dtype=np.int64)
    prefix[0] = 0
    np.cumsum(mask, out=prefix[1:])
    return prefix


@lru_cache(maxsize=32)
def _canonical_pattern(pattern):
    # Standard re and regex have identical semantics for this literal alternation.
    return re.compile(pattern)


def combined_window_density(window_seq, window_start, canonical_pattern, canonical_count, prefix):
    """Augment the ORIGINAL non-overlapping canonical-window matches, not all registers."""
    if prefix is None:
        return canonical_count * 6 / len(window_seq)
    end = window_start + len(window_seq)
    variant_bp = int(prefix[end]-prefix[window_start])
    if variant_bp == 0:
        return canonical_count * 6 / len(window_seq)
    shared = sum(int(prefix[window_start+m.end()] - prefix[window_start+m.start()])
                 for m in _canonical_pattern(canonical_pattern).finditer(window_seq))
    return (canonical_count * 6 + variant_bp - shared) / len(window_seq)


def stored_to_forward(length, start, end, is_reverse, offset=0):
    if not (0 <= start <= end <= length):
        raise ValueError('Query interval is out of bounds')
    s, e = (length-end, length-start) if is_reverse else (start, end)
    return s+offset, e+offset


def clipping(cigar, is_reverse):
    cigar = cigar or []
    left_h = cigar[0][1] if cigar and cigar[0][0] == 5 else 0
    right_h = cigar[-1][1] if cigar and cigar[-1][0] == 5 else 0
    soft = [n for op, n in cigar if op == 4]
    return {'query_forward_offset': right_h if is_reverse else left_h,
            'sequence_left_missing': bool(right_h if is_reverse else left_h),
            'sequence_right_missing': bool(left_h if is_reverse else right_h),
            'hard_clip_left': left_h, 'hard_clip_right': right_h,
            'hard_clipped_sequence': bool(left_h or right_h), 'soft_clipped_bases': sum(soft)}


def aligned_intervals_forward(length, cigar, is_reverse):
    query, intervals = 0, []
    for op, n in cigar or []:
        if op in (0, 7, 8):
            intervals.append(stored_to_forward(length, query, query+n, is_reverse))
        if op in (0, 1, 4, 7, 8):
            query += n
    if cigar and query != length:
        raise ValueError('CIGAR query-consuming length does not match available SEQ')
    return union_intervals(intervals)


def evaluate_anchor(length, start, end, cigar, is_reverse, repeat_intervals):
    """Require exactly one terminal side, 50 M/=/X bases, and no strict repeat run."""
    if not (0 <= start < end <= length):
        raise ValueError('Invalid telomere interval')
    left, right = start < 100, end > length-100
    out = {'telomeric_query_side': 'ambiguous' if left and right else ('left' if left else 'right' if right else 'none'),
           'anchor_status': 'ambiguous_terminal_side', 'proximal_boundary_local': None,
           'flank_start_local': None, 'flank_end_local': None, 'flank_aligned_bp': None,
           'flank_repeat_intersection': None}
    if left == right:
        return out
    lo, hi = (end, end+50) if left else (start-50, start)
    out.update(proximal_boundary_local=end if left else start, flank_start_local=lo, flank_end_local=hi)
    if lo < 0 or hi > length:
        out['anchor_status'] = 'insufficient_flank'
        return out
    aligned = aligned_intervals_forward(length, cigar, is_reverse)
    covered = sum(max(0, min(hi, e)-max(lo, s)) for s, e in aligned)
    repeated = any(s < hi and e > lo for s, e in repeat_intervals)
    out.update(flank_aligned_bp=covered, flank_repeat_intersection=bool(repeated))
    out['anchor_status'] = ('unaligned_flank' if covered != 50 else
                            'repeat_supported_flank' if repeated else 'supported_proxy')
    return out


def common_distance(intervals, start, end, anchor):
    if not intervals:
        return None, 'no_supported_tract'
    if anchor['anchor_status'] != 'supported_proxy':
        return None, 'anchor_unresolved'
    if anchor['telomeric_query_side'] == 'right':
        distance = min(s for s, e in intervals)-start
    else:
        distance = end-max(e for s, e in intervals)
    if not 0 <= distance <= end-start:
        raise AssertionError('Invalid pre-variant distance')
    return int(distance), 'estimated_proxy'


def quality_diagnostics(qualities, start, end):
    if qualities is None or len(qualities) < end:
        return None, None
    values = qualities[start:end]
    return (float(sum(values)/len(values)), int(min(values))) if len(values) else (None, None)


def characterize_intervals(seq, qualities, start, end, intervals, motif, cigar, is_reverse,
                           read_id, record_id, min_units=2, phases=None, strict_definition=True):
    """Annotate supplied intervals, preserving a comparator's intervals unchanged.

    The flank always screens canonical + variant runs at TWO units, even if the
    chosen variant-admission threshold is higher. It is not a mapping-uniqueness test.
    """
    length = len(seq)
    if any(not start <= s < e <= end for s, e in intervals):
        raise AssertionError('Tract lies outside the selected telomere interval')
    full_weak = strict_runs(seq, motif, min_units=1)
    strict_repeat_intervals = [(r.start, r.end) for r in full_weak if r.end-r.start >= 12]
    strict_repeat_intervals.extend((r.start, r.end) for r in strict_runs(seq, 'TTAGGG', 2))
    anchor = evaluate_anchor(length, start, end, cigar, is_reverse, strict_repeat_intervals)
    distance, status = common_distance(intervals, start, end, anchor)
    clip = clipping(cigar, is_reverse)
    offset = clip['query_forward_offset']
    overlaps = overlap_flags(intervals)
    phases = phases or ['']*len(intervals)
    rows = []
    for i, ((s, e), phase) in enumerate(zip(intervals, phases), 1):
        left_cut = any(r.start < s == start < r.end for r in full_weak)
        right_cut = any(r.start < e == end < r.end for r in full_weak)
        mean_q, min_q = quality_diagnostics(qualities, s, e)
        rows.append(dict(read_id=read_id, record_id=record_id, tract_id=i,
                         query_start_forward=s+offset, query_end_forward=e+offset,
                         span_bp=e-s, supported_bp=e-s,
                         nonoverlapping_units=(e-s)//6 if strict_definition else None,
                         mean_q=mean_q, min_q=min_q, boundary_left_truncated=bool(left_cut),
                         boundary_right_truncated=bool(right_cut), touches_telomere_start=s == start,
                         touches_telomere_end=e == end, touches_query_start=s == 0, touches_query_end=e == length,
                         sequence_left_missing=clip['sequence_left_missing'], sequence_right_missing=clip['sequence_right_missing'],
                         overlap_flag=overlaps[i-1], phase_template=phase))
    local_weak = strict_runs(seq[start:end], motif, 1)
    weak_intervals = [(r.start+start, r.end+start) for r in local_weak if r.end-r.start < 6*min_units]
    # Includes extraction-boundary fragments shorter than one complete motif.
    fragments = [(max(start, r.start), min(end, r.end)) for r in full_weak if r.start < end and r.end > start]
    weak_intervals += [(s, e) for s, e in fragments if 0 < e-s < 6*min_units]
    side = anchor['telomeric_query_side']
    proximal_region = ((start, min(s for s, e in intervals)) if intervals else (start, end)) if side == 'right' else (
                      (max(e for s, e in intervals), end) if intervals else (start, end))
    weak_flag = (any(s < proximal_region[1] and e > proximal_region[0] for s, e in weak_intervals)
                 if side in ('left', 'right') else None)
    boundary_truncated = any(r.start < start < r.end or r.start < end < r.end for r in full_weak)
    boundary_truncated |= any((r.start == 0 and clip['sequence_left_missing']) or
                              (r.end == length and clip['sequence_right_missing']) for r in full_weak
                              if r.start < end and r.end > start)
    coverage = union_bp(intervals)
    public = dict(variant_motif=motif, variant_present=bool(intervals), variant_tract_count=len(intervals),
                  variant_supported_bp=coverage, variant_repeat_equivalents=coverage/6,
                  pre_variant_bp=distance, pre_variant_status=status, anchor_status=anchor['anchor_status'],
                  telomeric_query_side=side, weak_proximal_variant_evidence=weak_flag,
                  variant_boundary_truncated=bool(boundary_truncated), variant_overlap_flag=any(overlaps))
    details = {**clip, **anchor, 'query_start_forward': start+offset, 'query_end_forward': end+offset,
               'query_available_start_forward': offset, 'query_available_end_forward': length+offset,
               'proximal_boundary_forward': (anchor['proximal_boundary_local']+offset
                                              if anchor['proximal_boundary_local'] is not None else None),
               'local_query_start': start, 'local_query_end': end,
               'missing_sequence': False, 'missing_quality': qualities is None,
               'native_subtelomeric_junction_verified': False}
    return public, rows, details


def summarize_variant(seq, qualities, start, end, motif, min_units, read_data):
    # Requalification uses only the final extracted telomere, never outside support.
    local = strict_runs(seq[start:end], motif, min_units)
    intervals = [(r.start+start, r.end+start) for r in local]
    return characterize_intervals(seq, qualities, start, end, intervals, motif,
                                  read_data.get('_variant_cigar', []), read_data['is_reverse'],
                                  read_data['query_name'], read_data['_ranking_fields']['record_digest'],
                                  min_units=min_units, phases=[r.phase for r in local], strict_definition=True)
