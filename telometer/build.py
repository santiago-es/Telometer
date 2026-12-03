#!/usr/bin/env python3
"""`telometer build`: the end catalogue of one cell line, from BAMs of that line.

What it does
    1. Measures every BAM as `telometer measure` does and keeps, for each measured read, its signature: the last 800 bp
       of telomere before the boundary plus the fragment up to the first restriction site.
    2. Groups the reads of all BAMs by signature, without a reference: each read is described by the rare 16-mers of
       its signature, reads are compared by cosine similarity, joined by average linkage, and the tree is cut at
       CUT_DISTANCE. A group of at least --min-reads reads is a chromosome end.
    3. Gives each end an assignment. With --end_reference, from what the reference says about the end's reads: an arm
       when enough of them are named and agree, otherwise the family of arms most of them fit when enough of them fit
       a family at all, otherwise none. With
       --previous, the ends of an earlier catalogue of the line are kept as they are, with their ids and the
       assignments they have (which may rest on evidence the reference does not give, such as whole-genome reads): a
       read that sits on one of them belongs to it, and only the reads it does not place are grouped, into new ends.
    4. Writes the catalogue (.npz, for `telometer measure -c`) and a table of its ends beside it (.tsv).

Reads of different library types of the same line can be pooled: the signature is cut at the same sites in silico
whatever the library was digested with. Reads of different lines must not be pooled.

Needs scipy for the grouping, and edlib when a reference is given.
"""
from __future__ import annotations

import math
import random
import re
import sys
import time
from collections import Counter, OrderedDict
from pathlib import Path

import numpy as np
import pandas as pd

from .end_aware import (
    CATALOG_K,
    CATALOG_MIN_KMERS,
    DEFAULT_SITES,
    EndCatalog,
    EndCollector,
    describe_reads,
    load_end_reference,
    site_pattern,
)

CUT_DISTANCE = 0.6            # reads further apart than this (1 - cosine similarity, average linkage) are different ends
MIN_READS_PER_END = 20        # a smaller group is not kept as an end
MAX_READS_GROUPED = 12000     # more reads than this are grouped from a random sample; the rest are placed afterwards
NAME_MIN_READS = 5            # an end takes an arm from the reference when at least this many of its reads are named ...
NAME_MIN_AGREEMENT = 0.9      # ... this share of them agree ...
NAME_MIN_NAMED = 0.15         # ... and they are at least this share of the end's reads; a family needs as many reads
                              # (NAME_MIN_READS, NAME_MIN_NAMED) that the reference fits to a family
KEEP_MIN_READS = 5            # an end of a previous catalogue is kept when at least this many of the reads given sit on it
SUFFIX = '.telometer_ends.npz'

def find_bams(inputs):
    """The BAM files named, and those directly inside the directories named."""
    found = []
    for item in inputs:
        path = Path(item)
        if path.is_dir():
            inside = sorted(p for p in path.iterdir() if p.suffix == '.bam')
            if not inside:
                raise ValueError(f'{path}: no .bam file in this directory')
            found.extend(inside)
        elif path.is_file():
            found.append(path)
        else:
            raise ValueError(f'{path}: no such file or directory')
    seen, unique = set(), []
    for path in found:
        if path.resolve() not in seen:
            seen.add(path.resolve())
            unique.append(path)
    return unique


def default_output(inputs):
    first = Path(inputs[0])
    name = first.resolve().name if first.is_dir() else re.sub(r'(_tels)?\.bam$', '', first.name)
    return Path(name + SUFFIX)


def group_reads(signatures, min_reads=MIN_READS_PER_END, max_reads=MAX_READS_GROUPED, seed=0, only=None):
    """Group reads by signature. Returns one group number per read (None for a read in no kept group); groups are
    numbered from 0 by falling size. With `only` (read indices), just those reads are grouped; how rare a k-mer is is
    still judged over all the reads."""
    try:
        import scipy.sparse as sparse
        from scipy.cluster.hierarchy import fcluster, linkage
    except ImportError as error:
        raise ImportError('telometer build needs scipy to group reads into chromosome ends') from error
    kept, idf, held = describe_reads(signatures, CATALOG_K)
    if not len(kept):
        raise ValueError('no 16-mer recurs in enough reads to tell chromosome ends apart: too few reads')
    usable = [i for i in (range(len(held)) if only is None else only) if len(held[i]) >= CATALOG_MIN_KMERS]
    if len(usable) < 2:
        raise ValueError('fewer than two reads carry enough distinctive sequence next to the telomere to be grouped')
    sample = usable if len(usable) <= max_reads else sorted(random.Random(seed).sample(usable, max_reads))
    rows, columns, values = [], [], []
    for row, read in enumerate(sample):
        weights = idf[held[read]].astype(np.float64)
        rows.append(np.full(len(weights), row, dtype=np.int32))
        columns.append(held[read])
        values.append((weights / math.sqrt(float(weights @ weights))).astype(np.float32))
    n = len(sample)
    matrix = sparse.csr_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))), shape=(n, len(kept)))
    # Distances go straight into the condensed form the linkage wants (pair i<j at n*i - i*(i+1)/2 + j - i - 1), a block of
    # rows at a time, so the full square matrix is never held.
    condensed = np.empty(n * (n - 1) // 2, dtype=np.float64)
    transposed = matrix.T.tocsr()
    for first in range(0, n, 500):
        block = (matrix[first:first + 500] @ transposed).toarray()
        for i in range(first, min(first + 500, n) - (1 if first + 500 >= n else 0)):
            start = n * i - i * (i + 1) // 2
            condensed[start:start + n - i - 1] = 1.0 - block[i - first, i + 1:]
    np.clip(condensed, 0.0, 1.0, out=condensed)
    cluster = fcluster(linkage(condensed, method='average'), t=CUT_DISTANCE, criterion='distance')
    del condensed
    kept = [c for c, size in Counter(cluster).most_common() if size >= min_reads]      # most_common: by falling size
    number = {c: n for n, c in enumerate(kept)}
    groups = [None] * len(signatures)
    for read, c in zip(sample, cluster):
        groups[read] = number.get(c)
    return groups, len(usable), len(sample)


def name_from_reference(calls):
    """(status, chr_arm, reads named, top arm, its share) for one end, from (status, arm, candidates) of its reads."""
    named = Counter(arm for status, arm, _ in calls if status == 'arm')
    total = sum(named.values())
    top, top_count = named.most_common(1)[0] if named else (None, 0)
    share = top_count / total if total else None
    if total >= NAME_MIN_READS and share >= NAME_MIN_AGREEMENT and total >= NAME_MIN_NAMED * len(calls):
        return 'arm', top, total, top, share
    families = Counter('|'.join(sorted(candidates.split('|'))) for status, _, candidates in calls if status == 'family' and candidates)
    fitted = sum(families.values())                              # one or two such reads among hundreds do not name an end
    if fitted >= NAME_MIN_READS and fitted >= NAME_MIN_NAMED * len(calls):
        family = families.most_common(1)[0][0]
        return ('family' if '|' in family else 'arm'), family, total, top, share   # one candidate arm is that arm
    return 'failed', None, total, top, share


def collect_reads(bams, units=None, sites=DEFAULT_SITES, num_processes=8, min_read_len=1000, max_gap_length=20, memory_limit_gb=8):
    """Measure the BAMs and keep, per measured read: (library, read id, telomere length, signature, what the reference
    says about it as (status, arm, candidates))."""
    from .telometer import _init_end_collector, measure_reads
    reads = []
    for bam in bams:
        bam = Path(bam)
        library = re.sub(r'(_tels)?\.bam$', '', bam.name)
        results = measure_reads(str(bam), max_gap_length, min_read_len, num_processes, memory_limit_gb, end_aware=True,
                                worker_setup=(_init_end_collector, (units, sites)))
        for result in results.values():
            reads.append((library, result['read_id'], result['telomere_length'], result['_end_signature'],
                          (result['_end_reference_status'], result['_end_reference_arm'], result['_end_reference_candidates'])))
        print(f'{bam.name}: {len(results)} telomeres measured')
    return reads


def _group_new(signatures, indices, min_reads, max_reads, sites):
    """Group the reads at `indices` into ends: ({read index: group number}, reads usable, reads grouped)."""
    if len(indices) < 2:
        return {}, 0, 0
    try:
        groups, usable, grouped = group_reads(signatures, min_reads, max_reads, only=indices)
    except ValueError:                                           # too few reads left to describe: no new end
        return {}, 0, 0
    found = sorted({g for g in groups if g is not None})
    if found and grouped < usable:                               # the reads left out of the sample join the end they resemble
        draft = EndCatalog.build(signatures, groups, OrderedDict((g, ('failed', None)) for g in found), sites)
        for i in indices:
            if groups[i] is None and signatures[i]:
                row, _, _ = draft.place(signatures[i])
                if row is not None:
                    groups[i] = int(draft.end_ids[row])
    return {i: groups[i] for i in indices if groups[i] is not None}, usable, grouped


def catalog_from_reads(reads, sites=DEFAULT_SITES, previous_catalog=None, min_reads=MIN_READS_PER_END, max_reads=MAX_READS_GROUPED,
                       description=''):
    """Group collected reads into ends, give the ends ids and assignments, and return (catalogue, rows of the table of
    ends, figures for the console).

    With a previous catalogue its ends are kept as they are: a read that sits on one of them belongs to it, and only the
    reads it does not place are grouped, into new ends. Each end is then described afresh from the reads given."""
    if not reads:
        raise ValueError('no telomere-bearing read was measured in the BAM files given')
    if min_reads < 2:
        raise ValueError('--min-reads must be at least 2')
    signatures = [read[3] for read in reads]
    groups = [None] * len(reads)                                 # ('kept', row of the previous catalogue) or ('new', number)
    kept_rows, dropped = [], []
    if previous_catalog is not None:
        rows = [previous_catalog.place(signature)[0] for signature in signatures]
        counts = Counter(row for row in rows if row is not None)
        kept_rows = [row for row in range(len(previous_catalog.end_ids)) if counts[row] >= KEEP_MIN_READS]
        dropped = [previous_catalog.end_ids[row] for row in range(len(previous_catalog.end_ids)) if counts[row] < KEEP_MIN_READS]
        for i, row in enumerate(rows):
            if row is not None and counts[row] >= KEEP_MIN_READS:
                groups[i] = ('kept', row)
    rest = [i for i, group in enumerate(groups) if group is None]
    new_group, usable, grouped = _group_new(signatures, rest, min_reads, max_reads, sites)
    for i, g in new_group.items():
        groups[i] = ('new', g)
    ends = [('kept', row) for row in kept_rows] + [('new', g) for g in sorted(set(new_group.values()))]
    if not ends:
        raise ValueError(f'no group of at least {min_reads} reads was found; give more reads of the line or lower --min-reads')

    members = {end: [] for end in ends}
    for i, group in enumerate(groups):
        if group is not None:
            members[group].append(i)
    numbers = [int(m.group(1)) for m in (re.fullmatch(r'end(\d+)', e) for e in (previous_catalog.end_ids if previous_catalog else [])) if m]
    next_number = max(numbers, default=0) + 1
    width = max(2, len(str(next_number + len(ends))))
    labels, table = OrderedDict(), []
    for end in ends:                                             # the previous catalogue's ends in its order, then new ones by falling size
        status, chr_arm, named, top, share = name_from_reference([reads[i][4] for i in members[end]])
        inherited = None
        if end[0] == 'kept':
            row = end[1]
            end_id = inherited = previous_catalog.end_ids[row]
            if previous_catalog.statuses[row] != 'failed':       # an earlier assignment stands: it may rest on more than the reference
                status, chr_arm = previous_catalog.statuses[row], previous_catalog.chr_arms[row]
        else:
            end_id = f'end{next_number:0{width}d}'
            next_number += 1
        labels[end] = (end_id, status, chr_arm)
        per_library = Counter(reads[i][0] for i in members[end])
        table.append(dict(end_id=end_id, end_status=status, chr_arm=chr_arm, reads=len(members[end]),
                          median_telomere_length=int(np.median([reads[i][2] for i in members[end]])), reads_named_by_reference=named,
                          reference_arm=top, reference_arm_share=round(share, 2) if share is not None else None, same_end_in_previous=inherited,
                          reads_per_library=';'.join(f'{library}={count}' for library, count in sorted(per_library.items()))))
    catalog = EndCatalog.build(signatures, [labels[group][0] if group is not None else None for group in groups],
                               OrderedDict((labels[end][0], labels[end][1:]) for end in ends), sites, description)
    figures = dict(reads=len(reads), usable=usable, grouped=grouped, in_ends=sum(group is not None for group in groups),
                   on_previous=sum(group is not None and group[0] == 'kept' for group in groups), kept=len(kept_rows),
                   new=len(ends) - len(kept_rows), dropped=dropped)
    return catalog, table, figures


def build_catalog(inputs, output=None, end_reference=None, end_sites=None, previous=None, min_reads=MIN_READS_PER_END,
                  max_reads=MAX_READS_GROUPED, num_processes=8, min_read_len=1000, max_gap_length=20, memory_limit_gb=8,
                  description=None):
    """Build and save the end catalogue of the cell line the BAMs come from. Returns (catalogue path, table path)."""
    started = time.time()
    bams = find_bams(inputs)
    output = Path(output) if output is not None else default_output(inputs)
    table_path = output.with_suffix('.tsv')
    sites = tuple(DEFAULT_SITES) if end_sites is None else end_sites
    site_pattern(sites)
    units = load_end_reference(end_reference, sites) if end_reference is not None else None
    EndCollector(units, sites)                                   # fails here, not in a worker, if edlib is missing
    previous_catalog = EndCatalog.load(previous) if previous is not None else None
    if min_reads < 2:
        raise ValueError('--min-reads must be at least 2')
    reads = collect_reads(bams, units, sites, num_processes, min_read_len, max_gap_length, memory_limit_gb)
    catalog, rows, figures = catalog_from_reads(reads, sites, previous_catalog, min_reads, max_reads,
                                                description or f'built by telometer build from {len(bams)} BAM file(s), {len(reads)} reads')
    catalog.save(output)
    pd.DataFrame(rows).to_csv(table_path, sep='\t', index=False, na_rep='NA')

    status = Counter(catalog.statuses)
    if previous_catalog is None:
        print(f"End catalogue: {len(bams)} BAM file(s), {figures['reads']} reads, {figures['usable']} with enough distinctive sequence"
              + (f" ({figures['grouped']} grouped, the rest placed afterwards)" if figures['grouped'] < figures['usable'] else ''))
        print(f"  {len(catalog.end_ids)} ends of at least {min_reads} reads, holding {figures['in_ends']} reads ({figures['in_ends'] / figures['reads']:.1%}); "
              f"assigned to an arm: {status['arm']}, to a family of arms: {status['family']}, without a name: {status['failed']}")
    else:
        print(f"End catalogue: {len(bams)} BAM file(s), {figures['reads']} reads, {figures['on_previous']} on an end of {previous}")
        print(f"  ends kept from it: {figures['kept']} of its {len(previous_catalog.end_ids)}; new ends: {figures['new']}"
              + (f" (of at least {min_reads} reads, among the {figures['reads'] - figures['on_previous']} reads it does not place)" if figures['new'] else ''))
        if figures['dropped']:
            print(f"  ends of it left out, with fewer than {KEEP_MIN_READS} reads here: {', '.join(figures['dropped'])}")
        print(f"  {len(catalog.end_ids)} ends, holding {figures['in_ends']} reads ({figures['in_ends'] / figures['reads']:.1%}); "
              f"assigned to an arm: {status['arm']}, to a family of arms: {status['family']}, without a name: {status['failed']}")
    if units is None and previous_catalog is None:
        print('  no --end_reference and no --previous: the ends have ids but no arm or family', file=sys.stderr)
    print(f'  catalogue: {output}\n  table of ends: {table_path}')
    print(f'Total processing time: {time.time() - started:.2f} seconds')
    return output, table_path
