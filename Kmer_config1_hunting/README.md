# K-mer census of mitochondrial genome structures in *Chlamydomonas reinhardtii*

Code for the k-mer census in [manuscript reference to be added]. It counts, in the sequencing reads of 16 strains (one dataset each), exact k-mers across the junctions that tell the mitochondrial genome structures apart (configuration 1, configuration 2 and the structure of the reference genome NC_001638.1), and scales each count by k-mers that occur once per genome unit in every structure. The result is the number of copies of each junction per genome unit (Figure [n], panel B; Table S[n]).

`run_kmer_census.sh` is the guide: every command, in order, from whole-genome reads to the counts. The Python programs it runs are in `scripts/`.

## K-mer sets

Positions are those of the 15,029-bp unit of CC-5325 (`c2`; configuration 1 positions 1-15,029). Spacer: the 142 bp of NC_001638.1 (positions 15,085-15,226) that configuration 1 does not have.

| set | site name in the output | junction or place | expected copies per unit: configuration 1 / NC_001638.1 / configuration 2 |
|---|---|---|---|
| I | `J1_config1_turn` | c2 142 joined to the reverse complement of c2 4,118 | 1 / 0 / 0 |
| II | `J2_c2_86_to_piece` | c2 86 joined to spacer 1 | 0 / 1 / 0 |
| III | `present_piece_71_72` | inside the spacer, 71-72 | 0 / 1 / 0 |
| IV | `J3_piece_to_c2_532` | spacer 142 joined to the reverse complement of c2 532 | 0 / 1 / 0 |
| V | `J4_end_to_start` | c2 15,029 joined to c2 1 (positive control) | 1 / 1 / 1 |
| VI | `present_c2_4126_4127` | c2 4,126-4,127 (positive control) | 1 / 1 / 1 |
| VII | `neg_1_c1copy142_to_rc532` | c2 142 joined to the reverse complement of c2 532 (negative control) | 0 / 0 / 0 |
| VIII | `neg_2_c1copy86_to_rc4126` | c2 86 joined to the reverse complement of c2 4,126 (negative control) | 0 / 0 / 0 |
| IX | `IX_config2_join` | core 15,010-15,029 followed by unit 1-160 (one 180-mer; HiFi only) | 0 / 0 / 1 |

Reference (denominator): 11 single-copy sites in the core (c2 4,500, 5,500 ... 14,500), 16 31-mers each (176 in all), or one 180-mer each for set IX. Background: 24 artificial 31-mer joins and 10 artificial 180-mer joins that no structure has.

## Method in short

1. **Mitochondrial reads.** Illumina reads trimmed with fastp, with the same settings for all 12 datasets. Reads aligned to configuration 1 of CC-5325 or to NC_001638.1 (minimap2).
2. **Each strain's own sequence.** Consensus of its mitochondrial reads on c2 and the spacer (samtools consensus: a base where at least 60% of at least 10 reads agree; HiFi: the first 3,000 reads). Where no base is called, the reference base is used. Bases that a strain has in addition to the reference, or lacks, are kept in its sequence.
3. **K-mers.** Every 31-mer that crosses the site with at least 8 bases on each side, built from the strain's own sequence. At a junction, bases that both sides share (microhomology) do not count towards these 8. A junction k-mer must be absent from the unit and the spacer of the reference and of the strain (both strands); a single-copy k-mer must occur once.
4. **Counts.** Every exact occurrence of each k-mer in each read, on both strands (`junction_census.py`, `census_controls.py`; set IX: `census_v2_set_IX.py`).
5. **Copies per unit.** Median count of the set's k-mers divided by the median count of the 176 single-copy k-mers (set IX: the 180-mer's count divided by the median of the 11 single-copy 180-mers). This assumes even read depth along the unit. In CC-4533, depth falls along the unit from left to right, so its values for sets V and VI depend on their position in the unit and are not copy numbers.
6. **Check.** The 31-mers are counted again with Jellyfish, strand by strand (`jellyfish_check.py`).

## Inputs

Put the HiFi reads in `reads/` under these names, and the Illumina reads as downloaded from the SRA in `reads/raw/` under their run names (`SRR1797971_1.fastq.gz`, `SRR1797971_2.fastq.gz` etc.); the guide trims the Illumina reads into `reads/` under the names below:

| dataset | reads | accession | file names in `reads/` |
|---|---|---|---|
| CC-5325 | PacBio HiFi | SRR41325606 | `CC-5325_HiFi.fastq.gz` |
| CC-4533 | Illumina, paired, 101 bases | SRR7890533 | `CC-4533_R1.fastq.gz`, `CC-4533_R2.fastq.gz` |
| CC-4603 | Illumina, paired, 100 bases | SRR1797971 | `CC-4603_R1.fastq.gz`, `CC-4603_R2.fastq.gz` |
| CC-4425 | Illumina, paired, 50 bases | SRR1797954 | `CC-4425_R1.fastq.gz`, `CC-4425_R2.fastq.gz` |
| CC-4051 | Illumina, paired, 50 bases | SRR1797967 | `CC-4051_R1.fastq.gz`, `CC-4051_R2.fastq.gz` |
| CC-124 | Illumina, paired, 50 and 100 bases | SRR1797946 | `CC-124_R1.fastq.gz`, `CC-124_R2.fastq.gz` |
| CC-125 | Illumina, paired, 50 and 100 bases | SRR1793656 | `CC-125_R1.fastq.gz`, `CC-125_R2.fastq.gz` |
| CC-4532 | Illumina, paired, 151 bases | SRR21976013 | `CC-4532_R1.fastq.gz`, `CC-4532_R2.fastq.gz` |
| CC-1690 | Illumina, paired, 50 bases | SRR1797963 | `CC-1690_R1.fastq.gz`, `CC-1690_R2.fastq.gz` |
| CC-5816 | PacBio HiFi | SRR22216323 | `CC-5816_HiFi.fastq.gz` |
| UL-1690 | PacBio HiFi | SRR28119098 | `UL-1690_HiFi.fastq.gz` |
| CC-400 | PacBio HiFi | SRR28119097 | `CC-400_HiFi.fastq.gz` |
| CC-1952 | Illumina, paired, 51 bases | SRR1734613 | `CC-1952_R1.fastq.gz`, `CC-1952_R2.fastq.gz` |
| CC-2342 | Illumina, paired, 51 bases | SRR1734599 | `CC-2342_R1.fastq.gz`, `CC-2342_R2.fastq.gz` |
| CC-2343 | Illumina, paired, 51 bases | SRR1734601 | `CC-2343_R1.fastq.gz`, `CC-2343_R2.fastq.gz` |
| CC-2936 | Illumina, paired, 51 bases | SRR1734604 | `CC-2936_R1.fastq.gz`, `CC-2936_R2.fastq.gz` |

The reads of all 12 Illumina datasets were trimmed with fastp 1.3.3 (default settings and `--detect_adapter_for_pe`); 91-97% of the reads passed. In the SRA files of CC-4603, CC-4051 and CC-4425, R1 and R2 hold different numbers of reads and are out of step towards the end; their reads were first paired by name with `seqkit pair` (reads without their mate left out), because fastp pairs reads by position.

`reference/`: `config1.fa` (configuration 1 of CC-5325, 19,289 bp; [GenBank accession to be added]) and `NC_001638.1.fasta` (GenBank). Step 0 of the guide makes `c2_and_NCpiece.fa` and `mito_selection_ref.fa` from them.

`datasets.tsv`: strain, read type and dataset name, in the column order of the output table. Read types: `HiFi`; `PE50`, `PE100` and `PE150`, Illumina paired reads of 50 or 51, 100 or 101, and 151 bases; `PE50/100`, one run with both lengths.

## Programs

Versions used: fastp 1.3.3, minimap2 2.30, samtools 1.21, seqkit 2.10.0, Jellyfish 2.2.10, Python 3.10-3.13 (standard library only, except openpyxl 3.1.5 for `kmer_count_table.py`). The guide uses bash.

## Outputs

Per dataset, in `work/<dataset>/`:
* `<dataset>_consensus_on_c2.fa`: the strain's own sequence on c2 and the spacer.
* `<dataset>_census_sites.tsv`: one line per site (sets I-VI, single-copy sites, background): number of k-mers, median count, copies per unit (`per_unit_copy`).
* `<dataset>_census_kmers.tsv`: one line per k-mer: its sequence and count.
* `<dataset>_census_controls_sites.tsv`, `<dataset>_census_controls_kmers.tsv`: the same for sets VII and VIII.
* HiFi datasets: `<dataset>_set_IX_sites.tsv`, `<dataset>_set_IX_kmers.tsv` (set IX, the 180-mer single-copy reference and background).
* `<dataset>_jellyfish_kmers.tsv`, `<dataset>_jellyfish_sites.tsv`: census count and Jellyfish count of every 31-mer.

In `results/`:
* `census_sites.tsv`, `census_controls_sites.tsv`, `set_IX_sites.tsv`: the per-dataset site tables joined.
* `kmer_counts.xlsx`: every k-mer count of every dataset in one matrix, with the k-mer sequence searched in each strain.
* `random_junction_kmer_counts.xlsx`: the same for the 24 random 31-mer junctions and the ten random 180-mer junctions (negative control).
* `copies_per_unit.tsv`: copies per unit of sets I-IX in each dataset.

## Run time

About 30 minutes for steps 2-8 on the mitochondrial reads with at most 8 threads; step 1 depends on the size of the whole-genome read files.
