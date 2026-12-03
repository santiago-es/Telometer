# Telometer

![Telometer Logo](https://i.imgur.com/te0QfrR.png)

v2.5
Quantitative single-molecule telomere measurement from nanopore long-reads.

Dependencies: numpy, pandas, pysam, regex, scipy (installed with the package), plus samtools and minimap2 to prepare the BAM. edlib is needed only when a reference of chromosome ends is given (`--end_reference`).

Simple Usage:
```
pip install telometer
telometer measure -b /path/to/sorted.bam -o /path/to/output.tsv
```

Telometer has two commands:

```
telometer measure -b sorted.bam -o output.tsv                        # measure telomeres
telometer build directory_of_bams/ -o line.telometer_ends.npz        # build the chromosome-end catalogue of one cell line
telometer measure -b sorted.bam -o output.tsv -c line.telometer_ends.npz   # measure, and assign reads to chromosome ends
```

`telometer -b sorted.bam -o output.tsv`, without the word `measure`, still works and does the same as `telometer measure`.

# Description

Telometer looks for telomeric repeats using regular expressions and measures telomeres from the sequencing adapter sequence to the last telomeric repeat of the form 5'-TTAGGG-3' or 5'-AATCCC-3'.
Because ONT reads are noisy and frequently miscall telomeres (see [Tan et al Gen. Bio. 2022](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-022-02751-6)) in stereotypical modes, Telometer originally counted these frequently miscalled motifs as telomeric repeats. That said, since this code was initially created improved telomere basecalling has been integrated into the default R10 chemistry dorado basecalling model and R10 high accuracy basecalling with dorado is now the recommended sequencing chemistry and basecalling model for telomere measurement and support for R9 has been deprecated.

Additionally, Telometer only searches reads which align to the first or last several thousand base pairs of their reference chromosome and only measures telomeres from reads longer than 1000 bp to ensure any analyzed read would be sufficiently long to contain likely intact telomeres. It then checks that the first or last 100 bp of a read are telomere-rich to ensure telomere measurements are from terminal and not interstitial telomere sequences.

By default, telometer only considers reads with read length greater than 1000 bp and this minimum is recommended for telomere capture libraries. For whole genome sequencing, this should be raised to 4000 bp.

The sub/telomeric boundary in humans tends to contain stretches of highly variable length which consist of canonical telomere motifs with one mismatch (see [Stephens and Kocher, 2024](https://link.springer.com/article/10.1186/s12859-024-05807-5)). Occasionally, these stretches are internal to a longer stretch of canonical telomere motifs. The latest version of telometer accounts for internal stretches of variants with 1 bp mismatch and counts them within the telomere length, but this may change as we learn more about telomere measurement by long read sequencing.

For a benchtop protocol for performing telomere capture library preparation in simplex or multiplex, please see TelometerLibraryPrep.docx in this repo.

If this code or library prep method is helpful, please cite the original article:

[Sanchez, S. E. et al. Digital telomere measurement by long-read sequencing distinguishes healthy aging from disease. _Nature Communications_ 2024](https://www.nature.com/articles/s41467-024-49007-4)

# 2.5 Updates

1. Two commands. `telometer measure` is what Telometer has always done, and the old form `telometer -b ... -o ...` still works. `telometer build` is new.

2. End-aware mode (`telometer measure -c catalogue.npz`), off by default. Each read is assigned to a chromosome end from the sequence right next to its telomere, instead of from the whole-read alignment. The output gains `chr_arm` (for example `chr3p`), `end_id` and `end_status` (`arm`, `family` or `failed`). See [End-aware mode](#end-aware-mode).

3. `telometer build` makes the chromosome-end catalogue of one cell line from BAM files of that line. The catalogue is the file passed to `telometer measure` with `-c`. See [Building a catalogue](#building-a-catalogue-telometer-build).

4. With `--variant-motif`, variant-repeat tracts are now called by a tolerant engine that lets a tract continue across a repeat unit with one sequencing error. `--variant-engine exact` gives the tracts and tables of 2.0.x. See [Variant repeats](#variant-repeats).

5. Without `-c`, `--end_aware` and `--variant-motif`, the output is the same as in 2.0.3.

# 2.0 Updates

1. Improved telomere boundary detection, Small number of artefactual 12 bp terminal telomere repeats on non-telomere ends which are not representative of true shortest measured telomere lengths should no longer appear in the output.

2. Performance improvements reduce memory usage by 50% and improve runtime by 100%

3. Added the -e or --enrichment tag which adds a "telomeres_per_gb" column to the output to better understand per-sample telomere enrichment. Use only when using telometer from bam files which have not been subsetted from the original sequencing experiment.

4. Added the --variant-motif function which accepts a 6 character string which will be interpreted as a possible variant telomere motif to be counted as valid telomere repeats. Useful for experiments or samples containing mutant telomerase templates which produce mutant telomere repeats or for quantifying the abundance of specific variants in telomere regions. Additional citation for this functionality coming soon.

# Output Structure

| Column   | Description |
| -------- | ------- |
| chromosome | Identity of Aligned Contig for Read (As listed in reference)    |
| reference_start / *_end | Start and End of Alignment in Reference     |
| telomere_length    | Telomere Length    |
| read_id| read_id assigned by sequencer |
| mapping_quality| MAPQ score given by minimap2 |
| read_length | read length |
| arm | p or q chromosome arm |
| direction| forward (fwd) or reverse (rev) read orientation |

`-e` adds `telomeres_per_gb`. `--variant-motif` adds the columns listed under [Variant repeats](#variant-repeats). In end-aware mode `chromosome` and `arm` are replaced by the columns listed under [End-aware mode](#end-aware-mode). Missing values are written as `NA`. Row order can differ between runs, so compare outputs by `read_id`.

# Workflow

Install telometer
```
pip install telometer
```

Download the latest human t2t assembly from https://github.com/marbl/CHM13 (chm13v2.0.fa)

Append [Stong 2014](https://pubmed.ncbi.nlm.nih.gov/24676094/) subtelomere assemblies and index (stong_subtels.fa provided with source):
```
cat chm13v2.0.fa stong_subtels.fa > t2t-and-subtel.fa
samtools faidx t2t-and-subtel.fa
```

FASTQ reads should be aligned to the Stong+T2T-CHM13-2.0 genome with minimap2.

```
minimap2 -ax map-ont \
 -t [Max # of Threads for Your Machine] \
/path/to/reference/t2t-and-subtel.fa \
/path/to/fastq_dir/*.fastq  \
-o output.sam
```
Convert the sam output to bam, sort, and index

```
samtools view -bho output.bam output.sam
samtools sort -o output-sort.bam output.bam
samtools index output-sort.bam
```

To save space, it is recommended to delete the initial sam and unsorted bam outputs and compress sorted bams.

Run Telometer

```
telometer measure -b /path/to/output-sort.bam -o /path/to/output.tsv -m [minimum read length to consider, default 1000 for telomere capture experiments, use 4000 for WGS] -g [maximum non-telomeric gap tolerated within telomere sequence, default 20]
```
Minimal test data subsampled from a telomere capture experiment is included with source. To test:

```
telometer measure -b minimal_tels.bam -o output.tsv
```
The minimal dataset should produce 738 measurements with the following summary statistics using telometer default settings:
```
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
    480    2892    3876    3998    4848   31800
```

# Options

## `telometer measure`

| Argument      | Short Flag | Type    | Description                                                                                  |
| ------------- | ---------- | ------- | -------------------------------------------------------------------------------------------- |
| `--bam`       | `-b`       | String  | The path to the sorted BAM file (required).                                                   |
| `--output`    | `-o`       | String  | The path to the output file (required).                                                       |
| `--minreadlen`| `-m`       | Integer | Minimum read length to consider (optional). Default: 1000 for telomere capture, use 4000 for WGS. |
| `--maxgaplen` | `-g`       | Integer | Maximum allowed "gap" of non-canonical or 1bp mismatch sequence within telomere region (optional). Default: 20. |
| `--threads`   | `-t`       | Integer | Number of processing threads to use (optional). Default: Uses all available CPU threads.       |
| `--memlimit`   | `-l`       | Integer | Nominal RAM allocation per read batch in Gb, not a limit on total memory (optional). Default: 8     |
| `--enrichment` | `-e`      | Switch  | Add `telomeres_per_gb` to the output and print sample totals (optional). See [Enrichment](#enrichment). |
| `--variant-motif` |        | String  | A 6-bp variant repeat to quantify, for example `GTTGCG` (optional). Rotations and reverse complements are included. |
| `--min-variant-units` |    | Integer | Minimum repeat units in a variant tract (optional, needs `--variant-motif`). Default: 2. |
| `--variant-engine` |       | String  | `tolerant` (default) or `exact`, the 2.0.x caller (optional, needs `--variant-motif`). |
| `--catalog`   | `-c`       | String  | The end catalogue of the cell line the library comes from, as written by `telometer build` (optional). Turns end-aware mode on. `--end_catalog` is accepted too. |
| `--end_aware` |            | TRUE/FALSE | Turn end-aware mode on without a catalogue; needs `--end_reference` (optional). Default: FALSE, or TRUE when `-c` is given. |
| `--end_reference` |        | String  | FASTA of chromosome ends from one or more assemblies, used to name the reads a catalogue does not place, or on its own with `--end_aware TRUE` (optional). Needs edlib. |
| `--end_sites` |            | String  | Recognition sites of the capture digest, used with `--end_reference` (optional). Default: `GANTC,GTAC` (HinfI, RsaI). |

## `telometer build`

```
telometer build BAM_OR_DIRECTORY [BAM_OR_DIRECTORY ...] [-o catalogue.telometer_ends.npz] [-r chromosome_ends.fa.gz] [-p earlier_catalogue.npz]
```

| Argument      | Short Flag | Type    | Description                                                                                  |
| ------------- | ---------- | ------- | -------------------------------------------------------------------------------------------- |
| `BAM_OR_DIRECTORY` |       | String  | One or more sorted BAM files of one cell line, or directories holding them (required). Pool every library there is of the line. Never pool different lines. |
| `--output`    | `-o`       | String  | The catalogue to write (optional). Default: the first input's name with `.telometer_ends.npz`, in the current directory. A table of the ends is written beside it with the ending `.tsv`. |
| `--end_reference` | `-r`   | String  | FASTA of chromosome ends used to give each end an arm or family of arms (optional). Needs edlib. Without it, and without `-p`, ends have ids but no arm. |
| `--previous`  | `-p`       | String  | An earlier catalogue of the same line (optional). Its ends, ids and names are kept and only reads it does not place are grouped into new ends. |
| `--min-reads` |            | Integer | Smallest group of reads kept as a chromosome end (optional). Default: 20. |
| `--max-reads` |            | Integer | Group at most this many reads; with more, a random sample is grouped and the rest are placed on the ends found (optional). Default: 12000. Memory grows with its square. |
| `--end_sites` |            | String  | Recognition sites the reads and the reference ends are cut at (optional). Default: `GANTC,GTAC`. |
| `--description` |          | String  | A line of text kept in the catalogue (optional). |
| `-m`, `-g`, `-t`, `-l` |   |         | As for `telometer measure`. |

# End-aware mode

```
# with the end catalogue of the cell line; -c turns the mode on
telometer measure -b sorted.bam -o output.tsv -c line.telometer_ends.npz
# catalogue first, reference for the reads it does not place (the reference needs edlib)
pip install edlib          # or: pip install "telometer[end_aware]"
telometer measure -b sorted.bam -o output.tsv -c line.telometer_ends.npz --end_reference telogator-ref.fa.gz
# reference alone, for a line without a catalogue
telometer measure -b sorted.bam -o output.tsv --end_aware TRUE --end_reference telogator-ref.fa.gz
```

The mode is off by default and Telometer then behaves exactly as before. It is on when a catalogue is given with `-c`, or with `--end_aware TRUE`, which then needs `-c`, `--end_reference`, or both. Everything stays in the one output file. The mode works with or without `--variant-motif` and `-e`.

## Why

Capture libraries are digested with frequent cutters (HinfI and RsaI in the Telometer protocol). A read keeps only the subtelomere between its telomere and the first restriction site, about 120 bp on most chromosome ends, and usually continues with unrelated genomic fragments ligated on at restriction sites. The `chromosome` and `arm` columns come from a whole-read alignment, which often places such a read by its telomere repeats or by a ligated fragment. End-aware mode uses only the sequence around the telomere boundary.

## What it does

1. Turns the read so it starts with the C-rich telomere, and takes the last canonical repeat doublet at or before the called telomere end as the boundary.
2. Digests the read in silico: the fragment is the read from that boundary to its first intact restriction site.
3. **With a catalogue.** Describes the read by the rare 16-mers of its last 800 bp of telomere plus the fragment, and puts it on the catalogued chromosome end it resembles most, if the resemblance is at least 0.25 and leads the next end by 0.10. The read takes that end's `end_id` and its arm or family. Variant repeats next to the boundary differ between chromosome ends, so this separates ends that share their fragment.
4. **With a reference.** Cuts each reference chromosome end at its own first site, scores the fragment against every reference end, and keeps the best score per arm. The best arm is compared with each rival only where both reference ends have sequence. A read the catalogue placed keeps its end's assignment; any other read takes the reference's.

The reference is a FASTA of chromosome ends, optionally gzipped, laid out like `telogator-ref.fa.gz` of [Telogator2](https://github.com/zstephens/telogator2) (in `source/resources/`): contig names ending in `_chr<N><p|q>`, telomere masked with N at the start of p-arm contigs and at the end of q-arm contigs. A contig without terminal N is taken to begin (p) or end (q) at the boundary. More haplotypes give fewer wrong names.

## Columns

In end-aware mode the output starts with these four, in place of `chromosome` and `arm`:

| Column | Meaning |
| --- | --- |
| `chr_arm` | The chromosome end in reference terms: `chr3p`, `chr12q`. For a `family` read, the arms of the family joined by `\|`. `NA` when the assignment failed. |
| `end_id` | The catalogued end the read sits on (`end07`). `NA` without a catalogue, or when the catalogue does not place the read. Two ends can carry the same `chr_arm`: the two homologues, where they differ next to the telomere. |
| `end_status` | `arm`: the read is assigned to one arm. `family`: to a group of arms that cannot be told apart. `failed`: neither. A read on a catalogued end whose arm is not known has an `end_id` and `failed`. |
| `aligned_contig` | The contig of the alignment record that `reference_start`, `reference_end`, `mapping_quality` and `direction` describe: what `chromosome` holds in the default mode. |

These six follow all other columns:

| Column | Meaning |
| --- | --- |
| `end_similarity` | Resemblance of the read to the catalogued end it is most like (0 to 1), reported whether or not the read was placed. `NA` without a catalogue or for a read too plain to compare. |
| `end_identity` | Identity of the fragment to its best reference end. `NA` without a reference. |
| `end_margin` | Smallest lead of the best reference arm over any other arm, as a share of a perfect score. |
| `end_reference` | The reference contig the fragment matched best. |
| `end_fragment_bp` | Read bases matched to that reference end: the telomere-adjacent fragment. |
| `end_tail_bp` | Read bases beyond the fragment: ligated sequence, or subtelomere the reference end does not have. |

## Building a catalogue: `telometer build`

```
telometer build bams_of_one_line/ -o line.telometer_ends.npz -r telogator-ref.fa.gz
telometer build one_library.bam                                  # writes one_library.telometer_ends.npz here
telometer build more_bams/ -o line_v2.telometer_ends.npz -r telogator-ref.fa.gz -p line.telometer_ends.npz
```

A catalogue is one `.npz` file for one cell line. `telometer build` takes sorted BAM files of that line, or directories holding them, and:

1. measures every BAM as `telometer measure` does, keeping each measured read's signature (the last 800 bp of telomere before the boundary plus the fragment);
2. groups the reads of all BAMs by signature, without a reference: rare 16-mers, cosine similarity, average linkage cut at 0.6. A group of at least `--min-reads` reads (default 20) is a chromosome end;
3. gives each end an assignment. With `-r`, an end takes an arm when at least 5 of its reads are named by the reference, 90% of them agree and they are at least 15% of the end's reads; otherwise the family of arms most of its reads fit, when the reads the reference fits to a family are at least 5 and at least 15% of the end's reads; otherwise none. With `-p`, the ends of an earlier catalogue of the line are kept as they are, with their `end_id` and the assignment they have: a read that sits on one of them belongs to it, and only the reads that catalogue does not place are grouped, into new ends;
4. writes the catalogue and, beside it with the ending `.tsv`, a table of the ends: id, assignment, reads, median telomere length, what the reference said, and reads per library.

Libraries of different types (capture with different enzymes, whole genome) can be pooled if they are the same line: the signature is cut at the same sites in silico whatever the library was digested with. An end of an earlier catalogue (`-p`) with fewer than 5 of the new reads is left out. In Python, `telometer.build.build_catalog(...)` does what the command does, and `telometer.end_aware.EndCatalog` loads a catalogue.

## Limits

- A catalogue belongs to one cell line. How reads of another line behave against it has not been measured.
- A catalogue's arm names are only as good as the evidence behind each end. `telometer build` names ends from the reference only; it does not yet use whole-genome reads of the line.
- A read is placed on the end it resembles most among the ends the catalogue holds. A chromosome end the catalogue lacks can lose reads to a catalogued end with the same fragment.
- From the reference alone an arm name is only as good as the reference. In a leave-one-haplotype-out simulation on the 11 Telogator2 haplotypes with HinfI/RsaI fragments, 30% of ends were named correctly, 2% were named wrongly, and the rest were `family` or failed. About 11 of 48 arms are nameable in most haplotypes.
- `family` is the expected outcome from the reference for most chromosome ends with this digest: the sequence next to the telomere is shared between arms. The candidate list is a guide; in the same simulation it omitted the true arm for about 6% of ends.
- Grouping reads into ends was tuned on high-accuracy basecalls of capture libraries from one hESC line. On other data, check the table of ends that `telometer build` writes.
- Thresholds are constants in `telometer/end_aware.py` and `telometer/build.py`, set on that dataset and one simulation.

# Variant repeats

```
# tolerant engine (default whenever a variant motif is given)
telometer measure -b sorted.bam -o output.tsv --variant-motif GTTGCG
# the 2.0.x tracts and tables
telometer measure -b sorted.bam -o output.tsv --variant-motif GTTGCG --variant-engine exact
```

`GTTGCG` is an example, not a default motif. `--variant-engine` takes `tolerant` (default) or `exact` (the 2.0.x behaviour). Telomere detection and telomere length are the same under both engines; only the variant tracts differ. The console log names the engine used. A companion table, `<output_stem>_variant_tracts.tsv`, has one row per tract.

## Main output columns

With `--variant-motif`, these columns follow `direction` (`telomeres_per_gb` only with `-e`):

```text
variant_motif
variant_present
variant_tract_count
pre_variant_bp
telomeres_per_gb
variant_tract_lengths
percent_pre_variant
```

- `variant_tract_lengths` contains integer base-pair spans, separated by commas without spaces, one entry per qualifying tract, in order of position on the read as sequenced. Reads without qualifying tracts have `NA`.
- `percent_pre_variant` is a **0–1 fraction**, not a 0–100 percentage. It describes the first qualifying tract's position from the called telomere's subtelomeric-facing end toward its distal end. A tract at the proximal boundary gives a genuine zero. It measures position within the called telomere interval and, unlike `pre_variant_bp`, does not require a supported alignment anchor, so it can be numeric when `pre_variant_bp` is `NA`.

## Tolerant engine: what a tract is

A tract is a run of contiguous variant repeat units in which a unit with one mismatch or one indel still counts. A canonical unit, exact or with one error, always ends a tract. The engine works on the G strand of the called telomere, with the variant written in the frame of `TTAGGG` (`GTTGCG` becomes `TTGCGG`).

- **Seed.** Every tract contains an exact run of at least two variant units, as the exact engine defines one. The tolerant engine therefore extends or joins the exact engine's tracts and never makes a read variant-positive on its own.
- **Ambiguous units.** A unit one edit from both repeats (`TTGGGG`, `TTACGG`, the `TTAGCGG` junction unit) counts inside a tract but cannot start or finish one.
- **Bridging.** Two tracts with no canonical unit between them and at most 300 bp apart are joined. The units in between are counted from their length and reported as bridged, so the length of such a tract is an estimate.
- **Ends.** Each tract end is labelled by what lies beyond it: `canonical`, `junction` (one ambiguous unit, then canonical), `terminus` (the repeats stop and at most 115 bp follow, i.e. adapter), `interval_edge` (the called telomere starts there) or `unreadable`. A tract is `complete` when neither end is `unreadable` or `interval_edge`. The length of an incomplete tract is a lower bound.

## Tolerant engine: added columns, main output

`variant_tract_count`, `variant_tract_lengths`, `pre_variant_bp` and `percent_pre_variant` describe the tolerant tracts. These columns follow them:

| Column | Meaning |
| --- | --- |
| `variant_engine` | `tolerant` |
| `telomere_start`, `telomere_end` | The called telomere on the read as sequenced. It includes any adapter at the read end. |
| `telomere_terminus` | Read position where the repeats end and adapter begins. |
| `telomere_strand` | `C` if the read carries the C-rich strand of the telomere, `G` otherwise. |
| `variant_units` | Variant units in all tracts, bridged units included. |
| `variant_exact_units`, `variant_bridged_units` | The exact units among them, and the units estimated across unreadable sequence. |
| `variant_fraction` | `variant_units` as a fraction of the repeat units between the subtelomere boundary and the terminus. |
| `variant_tract_units` | Units per tract, comma-separated, ordered from the terminus inwards. `NA` without tracts. |
| `variant_complete_tracts` | Number of tracts whose two ends are readable. |
| `variant_unreadable_adjacent_bp` | Unreadable sequence touching a tract end, up to where two exact units in a row resume. `variant_units` plus this over 6 bounds the variant content from above. |
| `distal_unreadable_bp` | Sequence within 1 kb of the terminus that holds no exact repeat unit for at least 24 bp and has mean base quality below 15. Reported for every read; above zero, the absence of a tract is not evidence of absence. `NA` without base qualities. |
| `variant_structure` | Unit-by-unit picture around the tracts, subtelomere side first, tracts in brackets, e.g. `C19 a1 [V6 v1 V5] C2 [V3] C4`. `V` exact variant unit, `v` variant with one edit, `a` ambiguous, `C` canonical, `c` canonical with one error, `x` anything else. |

## Tolerant engine: added columns, tract table

`<output_stem>_variant_tracts.tsv` keeps its 20 columns; `nonoverlapping_units` now holds the tract's unit count. These follow:

| Column | Meaning |
| --- | --- |
| `units`, `exact_units`, `damaged_units`, `bridged_units` | Units in the tract; those read exactly; those with one edit; those estimated across unreadable sequence. |
| `proximal_end`, `distal_end` | What lies beyond the subtelomere-side and terminus-side end (see Ends). |
| `complete` | `True` when both ends are readable. |
| `tract_index_from_terminus` | 1 for the tract nearest the terminus. |
| `dist_to_terminus_bp` | From the tract's terminus-side end to `telomere_terminus`. |
| `spacer_to_next_proximal_units` | Units between this tract and the next one towards the subtelomere; empty for the last. |
| `q_beyond_proximal`, `q_beyond_distal` | Mean base quality of the 12 bp beyond each end. |

## Limits

- An array the basecaller mis-read from end to end contains no exact seed and is not called; `distal_unreadable_bp` is the only trace of it.
- `terminus` allows up to 115 bp after the tract, so a few unreadable units can hide between a tract and the adapter.
- Bridging can join two tracts across a single canonical unit that itself carries two or more errors.

# Enrichment

`-e` adds `telomeres_per_gb`:

`final measured unique read-ID count * 1,000,000,000 / nonredundant recorded read bases in the BAM`

Each read ID contributes one full length before filtering; repeated alignments do not multiply bases. The sample-wide value is repeated on every measured row, not calculated per read. Use it only on BAM files which have not been subsetted from the original sequencing experiment: the BAM cannot recover reads removed upstream. If read lengths cannot be resolved the value is `NA` and the measurements are still written.
