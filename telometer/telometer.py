#!/usr/bin/env python3
# Telometer v2.5

# Created by: Santiago E Sanchez
# Artandi Lab, Stanford University, 2024

# Measures telomeres from ONT long reads

# Simple Usage: telometer measure -b sorted_t2t.bam -o output.tsv

__version__ = "2.5"

import pysam
from pathlib import Path
#from variant_support_v2 import (BASE_COLUMNS, VARIANT_COLUMNS, TRACT_COLUMNS,
#    validate_variant_options, strict_runs, coverage_prefix, combined_window_density, summarize_variant)
import regex as re
import pandas as pd
import time
import argparse
import sys
from multiprocessing import Pool, cpu_count
import numpy as np
from scipy.signal import savgol_filter
#from telometer_variant_support import alignment_fields, cached_findall, note, reverse_complement_iupac, stable_record_key

from .variant_support_v2 import (
    BASE_COLUMNS,
    VARIANT_COLUMNS,
    TRACT_COLUMNS,
    validate_variant_options,
    strict_runs,
    coverage_prefix,
    combined_window_density,
    summarize_variant,
)

from .telometer_variant_support import (
    alignment_fields,
    cached_findall,
    note,
    reverse_complement_iupac,
    stable_record_key,
)

from .variant_tolerant import (
    TOLERANT_READ_COLUMNS,
    TOLERANT_TRACT_COLUMNS,
    summarize_variant_tolerant,
)

from .end_aware import (
    DEFAULT_SITES,
    END_ASSIGNMENT_COLUMNS,
    END_AWARE_COLUMNS,
    EndCaller,
    EndCatalog,
    EndCollector,
    load_end_reference,
    site_pattern,
    summarize as summarize_ends,
)

VARIANT_ENGINES = ('exact', 'tolerant')
DEFAULT_VARIANT_ENGINE = 'tolerant'

# End-aware mode: one caller per worker process, built by the pool initializer.
_END_CALLER = None


def _init_end_aware(end_units, end_sites, end_catalog_path):
    global _END_CALLER
    catalog = EndCatalog.load(end_catalog_path) if end_catalog_path is not None else None
    _END_CALLER = EndCaller(end_units, end_sites, catalog)


def _init_end_collector(end_units, end_sites):
    """Worker set-up for `telometer build`: each measured read keeps its signature, not an assignment."""
    global _END_CALLER
    _END_CALLER = EndCollector(end_units, end_sites)


def reverse_complement(seq):
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    return "".join(complement[base] for base in reversed(seq))

def get_telomere_repeats():
    telomere_repeats = ['CCCTAA', 'TTAGGG']
    telomere_repeats_rc = [reverse_complement(repeat) for repeat in telomere_repeats]
    return telomere_repeats + telomere_repeats_rc

def identify_telomere_regions(seq, base_qualities, telomere_motifs, window_size=120, step_size=12,
                              density_threshold=0.1, max_gap_length=20, quality_threshold=15, variant_motif=None, min_variant_units=2):
    variant_prefix = coverage_prefix(len(seq), strict_runs(seq, variant_motif, min_variant_units)) if variant_motif is not None else None
    telomere_regions = []
    current_start = None
    gap_length = 0
    has_large_gap = False
    densities = []

    combined_motif_pattern = '|'.join(f'({motif})' for motif in telomere_motifs)

    for i in range(0, len(seq) - window_size + 1, step_size):
        window_seq = seq[i:i + window_size]
        motif_count = len(cached_findall(combined_motif_pattern, window_seq))
        density = motif_count / (window_size / len(telomere_motifs[0]))
        if variant_prefix is not None:
            density = combined_window_density(window_seq, i, combined_motif_pattern, motif_count, variant_prefix)
        densities.append(density)

        if density >= density_threshold:
            if current_start is None:
                current_start = i
            gap_length = 0
        else:
            if current_start is not None:
                gap_length += step_size

                gap_start = i - gap_length
                gap_end = i
                gap_quality = base_qualities[gap_start:gap_end]

                if len(gap_quality) > 0:
                    avg_gap_quality = sum(gap_quality) / len(gap_quality)
                else:
                    avg_gap_quality = 0

                if avg_gap_quality < quality_threshold:
                    gap_length = 0
                    continue

                if gap_length > max_gap_length:
                    mismatch_motif_count = len(cached_findall(f"({combined_motif_pattern}){{e<=1}}", window_seq))
                    mismatch_density = mismatch_motif_count / (window_size / len(telomere_motifs[0]))

                    if mismatch_density >= density_threshold:
                        gap_length = 0
                    else:
                        has_large_gap = True
                        telomere_regions.append((current_start, i - gap_length + step_size))
                        current_start = None
                        gap_length = 0

    if current_start is not None:
        telomere_regions.append((current_start, len(seq)))

    return telomere_regions, densities, has_large_gap, combined_motif_pattern

def detect_discontinuities(base_qualities, window_length=11, polyorder=2, gradient_threshold=-1):
    if len(base_qualities) < window_length:
        window_length = len(base_qualities) if len(base_qualities) % 2 == 1 else len(base_qualities) - 1

    if len(base_qualities) > polyorder:
        smoothed_qualities = savgol_filter(base_qualities, window_length=window_length, polyorder=polyorder)
    else:
        smoothed_qualities = base_qualities

    gradient = np.diff(smoothed_qualities)
    discontinuities = np.where(gradient < gradient_threshold)[0]

    return discontinuities, smoothed_qualities

def check_gap(seq, base_qualities, telomere_regions, gradient_threshold=-1, quality_threshold=15):
    if not telomere_regions:
        return []
    merged_regions = []
    current_start, current_end = telomere_regions[0]
    for start, end in telomere_regions[1:]:
        gap_quality = base_qualities[current_end:start]
        discontinuities, smoothed_qualities = detect_discontinuities(gap_quality, gradient_threshold=gradient_threshold)
        avg_gap_quality = sum(gap_quality) / len(gap_quality) if len(gap_quality) > 0 else 0
        if avg_gap_quality < quality_threshold or len(discontinuities) == 0:
            current_end = max(current_end, end)
        else:
            merged_regions.append((current_start, current_end))
            current_start, current_end = start, end
    merged_regions.append((current_start, current_end))
    return merged_regions

def measure_telomere_length(seq, telomere_motifs, base_qualities, window_size=120, step_size=12,
                                         density_threshold=0.1, max_gap_length=20, quality_threshold=15,
                                         variant_motif=None, min_variant_units=2):

    telomere_regions, densities, has_large_gap, combined_motif_pattern = identify_telomere_regions(
        seq, base_qualities, telomere_motifs, window_size, step_size, density_threshold, max_gap_length, quality_threshold,
        variant_motif=variant_motif, min_variant_units=min_variant_units)

    if not telomere_regions:
        return 0, 0, 0, densities, has_large_gap, combined_motif_pattern


    if not any(density >= 0.75 for density in densities):
        return 0, 0, 0, densities, has_large_gap, combined_motif_pattern


    merged_telomere_regions = check_gap(seq, base_qualities, telomere_regions, gradient_threshold=-1, quality_threshold=quality_threshold)

    terminus_regions = []
    for start, end in merged_telomere_regions:
        if start < 100 or end > len(seq) - 100:
            terminus_regions.append((start, end))

    if not terminus_regions:
        return 0, 0, 0, densities, has_large_gap, combined_motif_pattern


    telomere_start, telomere_end = terminus_regions[0]
    if not any(density >= 0.75 and telomere_start <= j * step_size and
               j * step_size + window_size <= telomere_end
               for j, density in enumerate(densities)):
        note('candidate_local_dense_failed')
        return 0, 0, 0, densities, has_large_gap, combined_motif_pattern
    telomere_length = telomere_end - telomere_start

    return telomere_start, telomere_end, telomere_length, densities, has_large_gap, combined_motif_pattern


def process_read(read_data, telomere_motifs, max_gap_length, min_read_len, variant_motif=None, min_variant_units=2,
                 variant_engine=DEFAULT_VARIANT_ENGINE, end_aware=False):
    if read_data['is_unmapped'] or read_data['reference_name'] == 'chrM':
        return None

    if read_data['reference_start'] > 30000 and read_data['reference_end'] < read_data['reference_length'] - 30000:
        return None

    seq = read_data['query_sequence']
    base_qualities = read_data['query_qualities']
    if seq is None or len(seq) < min_read_len:
        return None
    if read_data['is_reverse']:
        seq = reverse_complement_iupac(seq)
        base_qualities = base_qualities[::-1]

    alignment_start = read_data['reference_start']
    alignment_end = read_data['reference_end']
    reference_genome_length = read_data['reference_length']

    near_p = alignment_start <= 30000
    near_q = alignment_end >= reference_genome_length - 30000
    if near_p and not near_q:
        arm = "p"
    elif near_q and not near_p:
        arm = "q"
    elif near_p and near_q:
        arm = "ambiguous"
    else:
        arm = "unassigned"

    direction = "rev" if read_data['is_reverse'] else "fwd"

    telomere_start, telomere_end, telomere_length, densities, has_large_gap, combined_motif_pattern = measure_telomere_length(
        seq, telomere_motifs, base_qualities, max_gap_length=max_gap_length,
        variant_motif=variant_motif, min_variant_units=min_variant_units)

    if telomere_length < 1:
        return None

    if (telomere_length + 50) > len(seq):
        return None

    result = {
        'chromosome': read_data['reference_name'],
        'reference_start': alignment_start,
        'reference_end': alignment_end,
        'telomere_length': telomere_length,
        'read_id': read_data['query_name'],
        'mapping_quality': read_data['mapping_quality'],
        'read_length': len(seq),
        'arm': arm,
        'direction': direction,
        '_selection_key': stable_record_key(read_data['_ranking_fields'])
    }
    if variant_motif is not None:
        summarize = summarize_variant_tolerant if variant_engine == 'tolerant' else summarize_variant
        fields, tracts, details = summarize(seq, base_qualities, telomere_start, telomere_end,
                                            variant_motif, min_variant_units, read_data)
        result.update(fields)
        result['_variant_tracts'] = tracts
        result['_variant_details'] = details
    if end_aware:
        if _END_CALLER is None:
            raise RuntimeError('End-aware mode was requested in a process without an end reference or catalogue')
        result.update(_END_CALLER.call(seq, telomere_start, telomere_end))
    return result

def process_read_wrapper(args):
    return process_read(*args)

def estimate_memory_usage(reads_list):
    """
    Estimate the memory usage of the reads in bytes.
    Approximate size based on the size of sequences, base qualities, and metadata.
    """
    memory_usage = 0
    for read in reads_list:
        seq_len = len(read['query_sequence']) if read['query_sequence'] else 0
        quality_len = len(read['query_qualities']) if read['query_qualities'] else 0
        memory_usage += sys.getsizeof(read['query_name']) + seq_len + quality_len + sys.getsizeof(read)
    return memory_usage

def recorded_full_read_length(read):
    """Return the positive full length recorded by SEQ/CIGAR, or None if unknown.

    Includes soft clips and reported hard clips, but never reconstructs bases.
    Malformed or mutually inconsistent length metadata raises ValueError.
    """
    sequence_length = read.query_length
    if sequence_length is None:
        sequence_length = 0
    if (isinstance(sequence_length, bool) or not isinstance(sequence_length, int)
            or sequence_length < 0):
        raise ValueError('Invalid stored query length')
    cigar = read.cigartuples or []
    if not cigar:
        return sequence_length or None

    if not isinstance(cigar, (list, tuple)) or any(
            not isinstance(item, (tuple, list)) or len(item) != 2 for item in cigar):
        raise ValueError('Malformed CIGAR operations')
    query_span, hard_clips = 0, 0
    first_inner = 1 if cigar[0][0] == 5 else 0
    last_inner = len(cigar)-2 if cigar[-1][0] == 5 else len(cigar)-1
    for i, item in enumerate(cigar):
        if not isinstance(item, (tuple, list)) or len(item) != 2:
            raise ValueError('Malformed CIGAR operation')
        op, length = item
        if (isinstance(op, bool) or not isinstance(op, int) or op not in range(9)
                or isinstance(length, bool) or not isinstance(length, int) or length <= 0):
            raise ValueError('Invalid CIGAR operation or length')
        if op == 5:
            if i not in (0, len(cigar)-1):
                raise ValueError('Internal hard clip')
            hard_clips += length
        elif op == 4 and i not in (first_inner, last_inner):
            raise ValueError('Internal soft clip')
        if op in (0, 1, 4, 7, 8):
            query_span += length
    if sequence_length and sequence_length != query_span:
        raise ValueError('SEQ length disagrees with query-consuming CIGAR span')
    return query_span + hard_clips or None


class EnrichmentCounter:
    """One length/status per QNAME; no sequences or worker-local counters.

    Memory scales with distinct read IDs, independently of the -l batch target.
    This estimates only yield represented by the BAM, not reads/bases removed
    upstream. Distinct IDs count separately even for duplicate-marked reads.
    """
    def __init__(self):
        self._lengths = {}  # None: unresolved; -1: conflicting/invalid; >0: known.
        self._missing_id_records = 0
        self._paired_records = 0

    def add(self, read):
        if read.is_paired:
            self._paired_records += 1
        read_id = read.query_name
        if not isinstance(read_id, str) or not read_id.strip() or read_id == '*':
            self._missing_id_records += 1
            return
        previous = self._lengths.setdefault(read_id, None)
        if previous == -1:
            return
        try:
            length = recorded_full_read_length(read)
        except (ValueError, TypeError, IndexError):
            self._lengths[read_id] = -1
            return
        if length is None:
            return  # Another alignment can still establish this read's length.
        if previous is not None and previous != length:
            self._lengths[read_id] = -1
        else:
            self._lengths[read_id] = length

    def summarize(self, measured_read_ids):
        unknown = sum(length is None for length in self._lengths.values())
        invalid = sum(length == -1 for length in self._lengths.values())
        reasons = []
        if unknown:
            reasons.append(f'{unknown} read IDs without a usable recorded full length')
        if invalid:
            reasons.append(f'{invalid} read IDs with conflicting or invalid length metadata')
        if self._missing_id_records:
            reasons.append(f'{self._missing_id_records} records without a usable read ID')
        if self._paired_records:
            reasons.append(f'{self._paired_records} paired-end records (unpaired long reads required)')
        total_bases = None if reasons else sum(self._lengths.values())
        total_gb = None if total_bases is None else total_bases / 1_000_000_000
        rate = measured_read_ids * 1_000_000_000 / total_bases if total_bases else None
        if total_bases == 0:
            reasons.append('zero total recorded bases in the input BAM')
        return {'unique_read_ids': len(self._lengths), 'total_bases': total_bases,
                'total_gb': total_gb, 'telomeres_per_gb': rate,
                'warning': 'Enrichment unavailable: ' + '; '.join(reasons) if reasons else None}


_MAIN_VARIANT_COLUMNS = ['variant_motif', 'variant_present', 'variant_tract_count', 'pre_variant_bp']


def _variant_output_fields(read_result):
    """Format existing winning tracts without changing calls or anchor checks.

    The fraction uses the called telomere's proximal-facing boundary, independently
    of whether the original pre_variant_bp proxy passes its stricter anchor gates.
    All coordinates already share the original-read frame and hard-clip offset.
    """
    tracts = read_result['_variant_tracts']
    if (len(tracts) != read_result['variant_tract_count'] or
            bool(tracts) != read_result['variant_present']):
        raise ValueError('Variant tract count/presence disagrees with the existing tract rows')
    if not tracts:
        return None, None

    details = read_result['_variant_details']
    start, end = details['query_start_forward'], details['query_end_forward']
    telomere_length = read_result['telomere_length']
    if not 0 <= start < end or telomere_length <= 0 or end-start != telomere_length:
        raise ValueError('Inconsistent called-telomere coordinates for variant output')

    lengths = []
    previous_start = None
    for index, tract in enumerate(tracts, 1):
        tract_start, tract_end = tract['query_start_forward'], tract['query_end_forward']
        span = tract['span_bp']
        if (not isinstance(span, int) or isinstance(span, bool) or
                not start <= tract_start < tract_end <= end or span != tract_end-tract_start):
            raise ValueError('Inconsistent variant tract coordinates or base-pair span')
        if tract['tract_id'] != index or (previous_start is not None and tract_start < previous_start):
            raise ValueError('Variant tract rows are not in their existing tract-ID/query order')
        lengths.append(str(span))
        previous_start = tract_start

    length_list = ','.join(lengths)
    side = details['telomeric_query_side']
    if side == 'right':
        distance = min(tract['query_start_forward'] for tract in tracts)-start
    elif side == 'left':
        distance = end-max(tract['query_end_forward'] for tract in tracts)
    else:
        return length_list, None
    fraction = distance / telomere_length
    if not 0 <= fraction <= 1:
        raise ValueError('Variant fractional position lies outside the called telomere')
    return length_list, fraction


def measure_reads(bam_file_path, max_gap_length=20, min_read_len=1000, num_processes=8, memory_limit_gb=8, variant_motif=None,
                  min_variant_units=2, variant_engine=DEFAULT_VARIANT_ENGINE, end_aware=False, worker_setup=None,
                  enrichment_counter=None):
    """Measure every telomere-bearing read of one BAM: {read id: result of process_read for its chosen alignment record}.

    worker_setup is (initializer, arguments) for the worker processes; with end_aware each result also carries what the
    workers' end caller returns for the read."""
    bam_file = pysam.AlignmentFile(bam_file_path, "rb")
    telomere_motifs = get_telomere_repeats()

    results = []
    read_results = {}
    total_reads = 0
    memory_limit_bytes = memory_limit_gb * (1024 ** 3)

    batch = []
    batch_memory = 0
    if worker_setup is not None:
        pool = Pool(processes=num_processes, initializer=worker_setup[0], initargs=worker_setup[1])
    else:
        pool = Pool(processes=num_processes)

    def process_batch(batch_data):
        nonlocal total_reads, read_results

        for result in pool.imap_unordered(process_read_wrapper, [(rd, telomere_motifs, max_gap_length, min_read_len, variant_motif, min_variant_units, variant_engine, end_aware) for rd in batch_data]):
            if result:
                total_reads += 1
                existing_result = read_results.get(result['read_id'])
                if existing_result:
                    if (result['mapping_quality'] > existing_result['mapping_quality'] or
                        (result['mapping_quality'] == existing_result['mapping_quality'] and
                         result['telomere_length'] > existing_result['telomere_length']) or
                        (result['mapping_quality'] == existing_result['mapping_quality'] and
                         result['telomere_length'] == existing_result['telomere_length'] and
                         result['_selection_key'] < existing_result['_selection_key'])):
                        read_results[result['read_id']] = result
                else:
                    read_results[result['read_id']] = result

        batch_data.clear()

    for read in bam_file:
        if enrichment_counter is not None:
            enrichment_counter.add(read)
        if read.reference_name is not None and read.reference_name != 'chrM':
            if read.is_unmapped:
                continue
            if read.reference_start > 30000 and read.reference_end < bam_file.get_reference_length(read.reference_name) - 30000:
                continue
            if read.query_sequence is None or len(read.query_sequence) < min_read_len:
                continue
            base_qualities = read.query_qualities

            if base_qualities is not None and len(base_qualities) > 0:
                avg_phred_score = sum(base_qualities) / len(base_qualities)
            else:
                avg_phred_score = 0
                #print("no phred score")

            if avg_phred_score > 9:
                read_data = {
                    'query_name': read.query_name,
                    'is_unmapped': read.is_unmapped,
                    'is_reverse': read.is_reverse,
                    'reference_start': read.reference_start,
                    'reference_end': read.reference_end,
                    'reference_name': read.reference_name,
                    'mapping_quality': read.mapping_quality,
                    'query_sequence': read.query_sequence,
                    'query_qualities': base_qualities,
                    '_ranking_fields': alignment_fields(read),
                    'reference_length': bam_file.get_reference_length(read.reference_name) if read.reference_name is not None else None
                }

                if variant_motif is not None:
                    read_data['_variant_cigar'] = read.cigartuples or []
                read_memory = estimate_memory_usage([read_data])
                batch_memory += read_memory
                batch.append(read_data)

                if batch_memory >= memory_limit_bytes:
                    print(f"Processing batch of {len(batch)} reads, approx memory used: {batch_memory / (1024 ** 3):.2f} GB")
                    process_batch(batch)
                    batch_memory = 0
                    batch = []
            #else:
                #print("low phred")

    if batch:
        print(f"Processing final batch of {len(batch)} reads")
        process_batch(batch)

    pool.close()
    pool.join()
    bam_file.close()
    return read_results


def process_bam_file(bam_file_path, output_file_path, max_gap_length=20, min_read_len=1000, num_processes=8, memory_limit_gb=8,
                     variant_motif=None, min_variant_units=None, enrichment=False, variant_engine=None,
                     end_aware=False, end_reference=None, end_sites=None, end_catalog=None):
    variant_motif, min_variant_units = validate_variant_options(variant_motif, min_variant_units)
    # The engine only matters when a variant motif is given; naming one without a motif is a mistake.
    if variant_engine is not None and variant_engine not in VARIANT_ENGINES:
        raise ValueError('--variant-engine must be one of: ' + ', '.join(VARIANT_ENGINES))
    if variant_engine is not None and variant_motif is None:
        raise ValueError('--variant-engine requires --variant-motif')
    variant_engine = variant_engine or DEFAULT_VARIANT_ENGINE
    tolerant = variant_motif is not None and variant_engine == 'tolerant'
    # End-aware mode is off unless asked for, or unless a catalogue is given; its other options mean nothing without it.
    end_aware = bool(end_aware) or end_catalog is not None
    if not end_aware and (end_reference is not None or end_sites is not None):
        raise ValueError('--end_reference and --end_sites require --end_aware TRUE or a catalogue (-c)')
    end_units = end_caller = None
    if end_aware:
        if end_reference is None and end_catalog is None:
            raise ValueError('--end_aware TRUE requires a catalogue (-c, the ends of this cell line), '
                             '--end_reference (a FASTA of chromosome ends), or both')
        if end_sites is not None and end_reference is None:
            raise ValueError('--end_sites applies to --end_reference; an end catalogue carries its own sites')
        end_sites = tuple(DEFAULT_SITES) if end_sites is None else end_sites
        site_pattern(end_sites)                                  # refuse a malformed site before any work is done
        if end_reference is not None:
            end_units = load_end_reference(end_reference, end_sites)
        # built here as well as in every worker: a bad catalogue or a missing edlib stops the run before it starts
        end_caller = EndCaller(end_units, end_sites, EndCatalog.load(end_catalog) if end_catalog is not None else None)
    enrichment_counter = EnrichmentCounter() if enrichment else None
    start_time = time.time()
    read_results = measure_reads(bam_file_path, max_gap_length, min_read_len, num_processes, memory_limit_gb, variant_motif,
                                 min_variant_units, variant_engine, end_aware,
                                 (_init_end_aware, (end_units, end_sites, end_catalog)) if end_aware else None, enrichment_counter)

    enrichment_summary = enrichment_counter.summarize(len(read_results)) if enrichment_counter is not None else None
    output_records = list(read_results.values())
    results_df = pd.DataFrame(output_records, columns=BASE_COLUMNS + (_MAIN_VARIANT_COLUMNS if variant_motif is not None else []))
    if enrichment_summary is not None:
        rate = enrichment_summary['telomeres_per_gb']
        results_df['telomeres_per_gb'] = rate if rate is not None else np.nan
    if variant_motif is not None:
        variant_output = [_variant_output_fields(result) for result in output_records]
        results_df['variant_tract_lengths'] = [fields[0] for fields in variant_output]
        results_df['percent_pre_variant'] = [fields[1] for fields in variant_output]
        if tolerant:
            for column in TOLERANT_READ_COLUMNS:
                results_df[column] = [result[column] for result in output_records]
            # whole numbers that can be missing: keep them integers in the file
            results_df['distal_unreadable_bp'] = results_df['distal_unreadable_bp'].astype('Int64')
    if end_aware:
        # chr_arm, end_id and end_status take the place of `chromosome` and `arm`; the contig of the alignment record the
        # other alignment columns describe is kept as aligned_contig.
        for column in ('chr_arm', 'end_id', 'end_status') + tuple(END_AWARE_COLUMNS):
            results_df[column] = [result[column] for result in output_records]
        for column in ('end_fragment_bp', 'end_tail_bp'):         # whole numbers that can be missing
            results_df[column] = results_df[column].astype('Int64')
        results_df = results_df.rename(columns={'chromosome': 'aligned_contig'}).drop(columns=['arm'])
        others = [column for column in results_df.columns if column not in END_ASSIGNMENT_COLUMNS and column not in END_AWARE_COLUMNS]
        results_df = results_df[END_ASSIGNMENT_COLUMNS + others + END_AWARE_COLUMNS]
    results_df.to_csv(output_file_path, sep='\t', index=False, na_rep='NA')
    if variant_motif is not None:
        tract_rows = [tract for result in read_results.values() for tract in result['_variant_tracts']]
        tract_path = Path(output_file_path).with_name(Path(output_file_path).stem + '_variant_tracts.tsv')
        tract_df = pd.DataFrame(tract_rows, columns=TRACT_COLUMNS + (TOLERANT_TRACT_COLUMNS if tolerant else []))
        if tolerant:
            tract_df['spacer_to_next_proximal_units'] = tract_df['spacer_to_next_proximal_units'].astype('Int64')
        tract_df.to_csv(tract_path, sep='\t', index=False)

    print(f"Telometer completed successfully. Total telomeres measured: {len(read_results)}")
    if variant_motif is not None:
        print(f"Variant engine: {variant_engine}")
    if end_aware:
        ends = summarize_ends(output_records)
        sources = []
        if end_caller.catalog is not None:
            sources.append(f"catalogue of {len(end_caller.catalog.end_ids)} ends, {ends['on_catalogued_end']} reads on one of them")
        if end_caller.scorer is not None:
            sources.append(f"{len(end_units)} reference ends, {len(end_caller.scorer.arms)} arms")
        print(f"End-aware mode: {'; '.join(sources)}; "
              f"reads assigned to an arm: {ends['arm']}, to a family of arms: {ends['family']}, failed: {ends['failed']}")
    print(f"Total processing time: {time.time() - start_time:.2f} seconds")
    if enrichment_summary is not None:
        for key, label in [('total_bases', 'Nonredundant recorded bases in BAM'),
                           ('total_gb', 'Recorded sequencing yield in BAM (Gb)'),
                           ('telomeres_per_gb', 'Telomeres measured per Gb')]:
            value = enrichment_summary[key]
            print(f"{label}: {value if value is not None else 'NA'}")
        if enrichment_summary['warning']:
            print(f"Warning: {enrichment_summary['warning']}", file=sys.stderr)
    # After the final print statements
    if len(read_results) > 0:
        # Convert read results to a DataFrame for easy statistical computation
        results_df = pd.DataFrame(list(read_results.values()))

        # Calculate summary statistics for the 'telomere_length' column
        telomere_lengths = results_df['telomere_length']

        min_length = telomere_lengths.min()
        percentile_25 = telomere_lengths.quantile(0.25)
        median_length = telomere_lengths.median()
        mean_length = telomere_lengths.mean()
        percentile_75 = telomere_lengths.quantile(0.75)
        max_length = telomere_lengths.max()

        # Print summary statistics
        print("\nTelomere Length Summary Statistics:")
        print(f"Min: {min_length:.2f}")
        print(f"25th Percentile: {percentile_25:.2f}")
        print(f"Median: {median_length:.2f}")
        print(f"Mean: {mean_length:.2f}")
        print(f"75th Percentile: {percentile_75:.2f}")
        print(f"Max: {max_length:.2f}")
    else:
        print("No telomere measurements to summarize.")


def _true_false(text):
    """TRUE or FALSE on the command line, in any case."""
    value = str(text).strip().lower()
    if value in ('true', 't', 'yes', '1'):
        return True
    if value in ('false', 'f', 'no', '0'):
        return False
    raise argparse.ArgumentTypeError(f'expected TRUE or FALSE, not {text!r}')


def _run_measure(argv):
    parser = argparse.ArgumentParser(
        prog='telometer measure',
        description=f'Telometer v{__version__}: telomere length with optional 6-bp variant-repeat tracts, enrichment and end-aware arm assignment. '
                    '`telometer -b ... -o ...` without the word measure does the same.',
        epilog='To build the end catalogue of a cell line for -c: telometer build -h')
    parser.add_argument('--version', action='version', version=f'Telometer v{__version__}')
    parser.add_argument('-b', '--bam', help='The path to the sorted BAM file.', required=True)
    parser.add_argument('-o', '--output', help='The path to the output file.', required=True)
    parser.add_argument('-m', '--minreadlen', default=1000, type=int, help='Minimum read length to consider (Default: 1000 for telomere capture, use 4000 for WGS). Optional', required=False)
    parser.add_argument('-g', '--maxgaplen', default=20, type=int, help='Maximum allowed gap length between telomere regions. Optional', required=False)
    parser.add_argument('-t', '--threads', default=cpu_count(), type=int, help='Number of processing threads to use. Optional', required=False)
    parser.add_argument('-l', '--memlimit', default=8, type=int, help="Maximum amount of memory to commit per batch of reads while processing. Optional, default = 8 Gb", required=False)
    parser.add_argument('-e', '--enrichment', action='store_true', help='Append telomeres_per_gb and print sample totals using one recorded full length per read ID across the entire BAM. Optional; off by default.')
    parser.add_argument('--variant-motif', default=None, help='Optional noncanonical 6-bp DNA motif; rotations and reverse complements are included.')
    parser.add_argument('--min-variant-units', default=None, type=int, help='Minimum units in a variant tract (effective default: 2; requires --variant-motif). With --variant-engine exact these are non-overlapping exact 6-bp units.')
    parser.add_argument('--variant-engine', default=None, choices=VARIANT_ENGINES,
                        help='How variant tracts are called (requires --variant-motif). tolerant (default): a unit with one mismatch or indel '
                             'still counts, tracts separated only by unreadable sequence are joined, and each tract end is labelled. '
                             'exact: runs of exact 6-bp units, with the 2.0.x tables unchanged.')
    parser.add_argument('--end_aware', '--end-aware', default=None, type=_true_false, metavar='TRUE|FALSE',
                        help='End-aware mode (default FALSE, or TRUE when a catalogue is given with -c). TRUE names the chromosome end of each read from its telomere-adjacent '
                             'fragment only: the read and the reference ends are digested in silico at the capture enzymes\' sites, so '
                             'fragments ligated on at those sites are ignored. The main table then starts with chr_arm, end_id and '
                             'end_status (arm, family or failed) in place of chromosome and arm. Requires --end_catalog, '
                             '--end_reference, or both.')
    parser.add_argument('-c', '--catalog', '--end_catalog', '--end-catalog', dest='end_catalog', default=None, metavar='CATALOG',
                        help='End catalogue of the cell line, as written by `telometer build`. Turns end-aware mode on: each read is '
                             'put on one of the line\'s chromosome ends (end_id) and takes that end\'s arm or family. Reads it does not '
                             'place fall back on --end_reference, if one is given.')
    parser.add_argument('--end_reference', '--end-reference', default=None,
                        help='FASTA of chromosome ends for --end_aware TRUE (may be gzipped): contigs named ..._chr<N><p|q> with the '
                             'telomere masked by N, as in the Telogator2 reference. Needs edlib.')
    parser.add_argument('--end_sites', '--end-sites', default=None,
                        help='Recognition sites of the capture digest, used with --end_reference: comma-separated, IUPAC codes '
                             'allowed (default: GANTC,GTAC for HinfI and RsaI).')
    args = parser.parse_args(argv)
    try:
        validate_variant_options(args.variant_motif, args.min_variant_units, emit_warnings=False)
    except ValueError as error:
        parser.error(str(error))
    if args.variant_engine is not None and args.variant_motif is None:
        parser.error('--variant-engine requires --variant-motif')
    if args.end_aware is False and args.end_catalog is not None:
        parser.error('a catalogue (-c) turns end-aware mode on; it cannot be combined with --end_aware FALSE')
    args.end_aware = bool(args.end_aware) or args.end_catalog is not None
    if not args.end_aware and (args.end_reference is not None or args.end_sites is not None):
        parser.error('--end_reference and --end_sites require --end_aware TRUE or a catalogue (-c)')
    if args.end_aware and args.end_reference is None and args.end_catalog is None:
        parser.error('--end_aware TRUE requires a catalogue (-c, the ends of this cell line), '
                     '--end_reference (a FASTA of chromosome ends), or both')
    if args.end_sites is not None and args.end_reference is None:
        parser.error('--end_sites applies to --end_reference; an end catalogue carries its own sites')
    if args.end_catalog is not None:
        try:
            EndCatalog.load(args.end_catalog)
        except ValueError as error:
            parser.error(str(error))
    if args.end_sites is not None:
        try:
            site_pattern(args.end_sites)
        except ValueError as error:
            parser.error(str(error))
    process_bam_file(args.bam, args.output, max_gap_length=args.maxgaplen, min_read_len=args.minreadlen, num_processes=args.threads, memory_limit_gb=args.memlimit,
                     variant_motif=args.variant_motif, min_variant_units=args.min_variant_units, enrichment=args.enrichment,
                     variant_engine=args.variant_engine,
                     end_aware=args.end_aware, end_reference=args.end_reference, end_sites=args.end_sites,
                     end_catalog=args.end_catalog)

def _run_build(argv):
    from .build import MAX_READS_GROUPED, MIN_READS_PER_END, SUFFIX, build_catalog
    parser = argparse.ArgumentParser(
        prog='telometer build',
        description=f'Telometer v{__version__}: build the end catalogue of one cell line from BAM files of that line. Reads are '
                    'measured as by `telometer measure`, grouped into chromosome ends by the sequence around the telomere '
                    'boundary, and each end is given an id and, where it can be told, an arm or family of arms. '
                    'Use the catalogue with `telometer measure -c`.')
    parser.add_argument('inputs', nargs='+', metavar='BAM_OR_DIRECTORY',
                        help='Sorted BAM files of one cell line, or directories holding them. Pool as many libraries as there are.')
    parser.add_argument('-o', '--output', default=None,
                        help=f'Catalogue to write (default: the name of the first input with {SUFFIX}, in the current directory). '
                             'A table of the ends is written beside it with the ending .tsv.')
    parser.add_argument('-r', '--end_reference', '--end-reference', default=None,
                        help='FASTA of chromosome ends used to give ends an arm or family (may be gzipped; as for telometer measure). Needs edlib.')
    parser.add_argument('-p', '--previous', default=None, metavar='CATALOG',
                        help='An earlier catalogue of the same line. Its ends are kept, with their ids and assignments: reads that sit '
                             'on one of them belong to it, and only the reads it does not place are grouped, into new ends.')
    parser.add_argument('--end_sites', '--end-sites', default=None,
                        help='Recognition sites the signature fragment and the reference ends are cut at, comma-separated, IUPAC '
                             'codes allowed (default: GANTC,GTAC for HinfI and RsaI).')
    parser.add_argument('--min-reads', default=MIN_READS_PER_END, type=int, help=f'Smallest group of reads kept as an end (default {MIN_READS_PER_END}).')
    parser.add_argument('--max-reads', default=MAX_READS_GROUPED, type=int,
                        help=f'Group at most this many reads (default {MAX_READS_GROUPED}; memory grows with its square); with more, a '
                             'random sample is grouped and the other reads are placed on the ends found.')
    parser.add_argument('--description', default=None, help='A line of text kept in the catalogue, such as the name of the cell line.')
    parser.add_argument('-m', '--minreadlen', default=1000, type=int, help='Minimum read length to consider (default 1000).')
    parser.add_argument('-g', '--maxgaplen', default=20, type=int, help='Maximum allowed gap length between telomere regions.')
    parser.add_argument('-t', '--threads', default=cpu_count(), type=int, help='Number of processing threads to use.')
    parser.add_argument('-l', '--memlimit', default=8, type=int, help='Maximum memory to commit per batch of reads, in Gb (default 8).')
    args = parser.parse_args(argv)
    try:
        build_catalog(args.inputs, args.output, end_reference=args.end_reference, end_sites=args.end_sites, previous=args.previous,
                      min_reads=args.min_reads, max_reads=args.max_reads, num_processes=args.threads, min_read_len=args.minreadlen,
                      max_gap_length=args.maxgaplen, memory_limit_gb=args.memlimit, description=args.description)
    except (ValueError, ImportError) as error:
        parser.error(str(error))


def run_telometer(argv=None):
    """telometer measure ... | telometer build ... | telometer ... (the same as measure)."""
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] == 'build':
        return _run_build(argv[1:])
    if argv and argv[0] == 'measure':
        argv = argv[1:]
    return _run_measure(argv)


if __name__ == "__main__":
    run_telometer()
