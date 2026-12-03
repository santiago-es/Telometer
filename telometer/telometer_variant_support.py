#!/usr/bin/env python3
"""Small, explicit helpers used by isolated Telometer v1.0 patches."""
from __future__ import annotations
from array import array
from collections import Counter
from functools import lru_cache
import hashlib
import math
import sqlite3
import zlib

import numpy as np
import regex

_COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVNacgtryswkmbdhvn', 'TGCAYRSWMKVHDBNtgcayrswmkvhdbn')
_ERROR_PROB = np.power(10.0, -np.arange(256, dtype=float) / 10.0)
_DOUBLET = regex.compile(r'(?:TTAGGG){2}|(?:CCCTAA){2}')
NOTES = Counter()
RECOVERY_COUNTS = Counter()


def reset_notes():
    NOTES.clear()


def note(key, value=1):
    NOTES[key] += value


def reverse_complement_iupac(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def native_read_q(read):
    if not read.has_tag('qs'):
        return 0.0
    try:
        value = float(read.get_tag('qs'))
    except (ValueError, TypeError):
        return 0.0
    return value if math.isfinite(value) else 0.0


def probability_mean_q(qualities):
    if not len(qualities):
        return 0.0
    q = np.asarray(qualities, dtype=np.uint8)
    return float(-10.0 * np.log10(_ERROR_PROB[q].mean()))


@lru_cache(maxsize=16)
def _compiled(pattern):
    return regex.compile(pattern)


def cached_findall(pattern, text):
    return _compiled(pattern).findall(text)


def refine_doublet_boundaries(seq, start, end, radius=120):
    left = max(0, start-radius)
    right = min(len(seq), start+radius+12)
    starts = [left+m.start() for m in _DOUBLET.finditer(seq[left:right], overlapped=True)
              if abs(left+m.start()-start) <= radius]
    left2 = max(0, end-radius-12)
    right2 = min(len(seq), end+radius)
    ends = [left2+m.end() for m in _DOUBLET.finditer(seq[left2:right2], overlapped=True)
            if abs(left2+m.end()-end) <= radius]
    if not starts or not ends:
        note('boundary_unresolved')
        return None
    refined_start = min(starts, key=lambda x:(abs(x-start), x<start, x))
    refined_end = min(ends, key=lambda x:(abs(x-end), x>end, x))
    if refined_start >= refined_end:
        note('boundary_empty_or_reversed')
        return None
    assert abs(refined_start-start) <= radius and abs(refined_end-end) <= radius
    return refined_start, refined_end


def flank_support(length, start, end, cigar, hardclips_as_soft=False):
    left_terminal, right_terminal = start < 100, end > length-100
    if not left_terminal and not right_terminal:
        return False, 'none', 'not_terminal'
    left_distance, right_distance = start, length-end
    if left_terminal and right_terminal and left_distance == right_distance:
        return False, 'ambiguous', 'equal_terminal_proximity'
    side = 'left' if left_terminal and (not right_terminal or left_distance < right_distance) else 'right'
    lo, hi = (end,end+50) if side == 'left' else (start-50,start)
    if lo < 0 or hi > length:
        return False, side, 'insufficient_proximal_sequence'
    query, covered = 0, 0
    for op, n in (cigar or []):
        if op in (0,7,8):
            covered += max(0, min(query+n,hi)-max(query,lo))
        if op in (0,1,4,7,8) or (op == 5 and hardclips_as_soft):
            query += n
    return covered == 50, side, 'supported' if covered == 50 else 'proximal_flank_not_fully_match_aligned'


def alignment_fields(read):
    cigar = read.cigartuples or []
    try:
        alignment_score = float(read.get_tag('AS')) if read.has_tag('AS') else None
        if alignment_score is not None and not math.isfinite(alignment_score):
            alignment_score = None
    except (TypeError, ValueError):
        alignment_score = None
    return {'reference_name':read.reference_name or '',
            'reference_start':read.reference_start if read.reference_start is not None else -1,
            'reference_end':read.reference_end if read.reference_end is not None else -1,
            'is_reverse':bool(read.is_reverse), 'flag':int(read.flag), 'cigar':read.cigarstring or '',
            'record_digest':hashlib.sha256(read.to_string().encode()).hexdigest(),
            'mapping_quality':int(read.mapping_quality),
            'alignment_class':2 if read.is_secondary else (1 if read.is_supplementary else 0),
            'aligned_query_bases':sum(n for op,n in cigar if op in (0,7,8)),
            'alignment_score':alignment_score}


def stable_record_key(fields):
    return (fields['reference_name'],fields['reference_start'],fields['reference_end'],
            int(fields['is_reverse']),fields['flag'],fields['cigar'],fields['record_digest'])


def length_neutral_key(fields):
    negative_score = -fields['alignment_score'] if fields['alignment_score'] is not None else math.inf
    return (-fields['mapping_quality'],fields['alignment_class'],-fields['aligned_query_bases'],
            negative_score,stable_record_key(fields))


@lru_cache(maxsize=4)
def _donor_connection(path):
    return sqlite3.connect(f'file:{path}?mode=ro', uri=True)


class RecoveredRead:
    """Sequence/quality view retaining the original alignment record and its identity."""
    def __init__(self, original, sequence, qualities):
        self._original = original
        self.query_sequence = sequence
        self.query_qualities = array('B', qualities)
        self.recovered_full_sequence = True

    def __getattr__(self, name):
        return getattr(self._original, name)

    def get_forward_sequence(self):
        return reverse_complement_iupac(self.query_sequence) if self.is_reverse else self.query_sequence

    def get_forward_qualities(self):
        return self.query_qualities[::-1] if self.is_reverse else self.query_qualities


def recover_record(read, donor_db):
    cigar = read.cigartuples or []
    hard = [(i,n) for i,(op,n) in enumerate(cigar) if op == 5]
    seq, qualities = read.query_sequence, read.query_qualities
    incomplete = bool(hard) or not seq or qualities is None or not len(qualities)
    if not incomplete:
        return read
    RECOVERY_COUNTS['incomplete_records'] += 1
    if not donor_db:
        raise ValueError('Variant 06 needs an explicitly prepared donor database.')
    row = _donor_connection(str(donor_db)).execute(
        'SELECT sequence,qualities,length,conflict FROM donors WHERE read_id=?',(read.query_name,)).fetchone()
    if row is None or row[3]:
        RECOVERY_COUNTS['missing_or_conflicting_donor'] += 1
        return None
    if any(i not in (0,len(cigar)-1) for i,n in hard):
        RECOVERY_COUNTS['internal_hard_clip'] += 1
        return None
    full_length = row[2]
    leading_h = cigar[0][1] if cigar and cigar[0][0]==5 else 0
    trailing_h = cigar[-1][1] if cigar and cigar[-1][0]==5 else 0
    inferred_length = sum(n for op,n in cigar if op in (0,1,4,5,7,8))
    if not cigar and seq:
        inferred_length = len(seq)
    if inferred_length != full_length:
        RECOVERY_COUNTS['inferred_length_conflict'] += 1
        return None
    donor_sequence = zlib.decompress(row[0]).decode('ascii')
    donor_quality = zlib.decompress(row[1])
    if read.is_reverse:
        donor_sequence = reverse_complement_iupac(donor_sequence)
        donor_quality = donor_quality[::-1]
    stop = full_length-trailing_h
    expected_sequence = donor_sequence[leading_h:stop]
    expected_quality = donor_quality[leading_h:stop]
    if seq and seq != expected_sequence:
        RECOVERY_COUNTS['retained_sequence_conflict'] += 1
        return None
    if qualities is not None and len(qualities) and bytes(qualities) != expected_quality:
        RECOVERY_COUNTS['retained_quality_conflict'] += 1
        return None
    if len(donor_sequence) != full_length or len(donor_quality) != full_length:
        raise AssertionError('Invalid donor database SEQ/QUAL length.')
    RECOVERY_COUNTS['recovered_records'] += 1
    return RecoveredRead(read,donor_sequence,donor_quality)
