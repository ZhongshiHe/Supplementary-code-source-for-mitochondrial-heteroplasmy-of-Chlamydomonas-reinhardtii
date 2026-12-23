"""Census v2, set IX: one 180-base k-mer across the configuration 2 join, counted exactly in accurate long reads.

Usage: python3 -I census_v2_set_IX.py SEQUENCE_PREFIX DATASET OUT_PREFIX READS [READS ...]
  SEQUENCE_PREFIX  output prefix of build_core_end_sequences.py for the dataset (made from the strain's own consensus)
  READS            FASTQ or FASTA, plain or gzipped; each read is searched as written and as its reverse complement
Writes OUT_PREFIX_sites.tsv (one line per site) and OUT_PREFIX_kmers.tsv (one line per k-mer, with its sequence).

Same algorithm as the 31-mer census (junction_census.py), with k = 180 instead of 31:
  - exact match, both strands; every occurrence in a read is counted, as in census v2;
  - per_unit_copy = count of the site's k-mer / median count of the 11 single-copy k-mers.
A 180-mer cannot be read in 50-150-base Illumina reads, so set IX is counted in HiFi reads only.

Sites (all 180 bases = 20 bases before the place + 160 after it; positions as in configuration 1 = c2):
  IX_config2_join     core 15,010-15,029 + unit 1-160 (configuration 2: the unit goes on after the core end)
  check_config1       core 15,010-15,029 + copy 1-142 + reverse complement of 4,118 -> 4,101 (configuration 1)
  check_NC            core 15,010-15,029 + copy 1-86 + spacer 1-74 (NC_001638.1)
  single_copy_P       unit P-19 .. P+160, P = 4,500, 5,500 ... 14,500 (11 sites, one copy per unit in every form)
  background_k        10 joins of two pieces of the unit that no form has (artificial0-9 in the sequence file)
check_config1 and check_NC are the 180-base counterparts of set I and sets II-IV; they are not in the figure.
Each k-mer is tested against the strain's own unit and spacer, both strands: the single-copy k-mers must occur
there exactly once, the others not at all (column unique_ok).
"""
import gzip
import statistics
import sys

COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.upper())
    return {k: ''.join(v) for k, v in seqs.items()}


def reads(paths):
    for p in paths:
        fh = gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
        first = fh.readline()
        if first.startswith('@'):
            line = first
            while line:
                seq = fh.readline().strip().upper()
                fh.readline()
                fh.readline()
                yield seq
                line = fh.readline()
        else:
            buf = []
            for line in [first] + list(fh):
                if line.startswith('>'):
                    if buf:
                        yield ''.join(buf).upper()
                    buf = []
                else:
                    buf.append(line.strip())
            if buf:
                yield ''.join(buf).upper()
        fh.close()


prefix, dataset, out_prefix, read_paths = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
unit = read_fasta(prefix + '_c2.fa')['c2']
nc = read_fasta(prefix + '_NC.fa')
spacer = list(nc.values())[0][1086:1228]                    # the spacer as used for this strain (core end at 1,000)
own = unit + 'N' + spacer                                  # one strand; the check below adds the reverse complement

sites = []                                                   # (name, type, description, k-mer)
s = list(read_fasta(prefix + '_config2.fa').values())[0]
sites.append(('IX_config2_join', 'junction', 'core 15,010-15,029 + unit 1-160 (configuration 2)', s[980:1160]))
s = list(read_fasta(prefix + '_config1.fa').values())[0]
sites.append(('check_config1', 'check', 'core 15,010-15,029 + copy 1-142 + reverse complement of 4,118 -> 4,101',
              s[980:1160]))
s = list(nc.values())[0]
sites.append(('check_NC', 'check', 'core 15,010-15,029 + copy 1-86 + spacer 1-74', s[980:1160]))
for name, s in read_fasta(prefix + '_single_copy.fa').items():
    p = int(name.split('_')[-1])
    sites.append((name, 'single_copy', f'unit {p - 19:,}-{p + 160:,}', s))
for name, s in read_fasta(prefix + '_artificial.fa').items():
    sites.append((f'background_{name}', 'background', name, s[980:1160]))

check = []
for name, kind, desc, k in sites:
    assert len(k) == 180 and 'N' not in k, name
    n_own = own.count(k) + own.count(rc(k))
    check.append(n_own == 1 if kind == 'single_copy' else n_own == 0)

patterns = [(k, rc(k)) for _, _, _, k in sites]
counts = [0] * len(sites)
reads_with = [0] * len(sites)
n_reads = n_bases = 0
for seq in reads(read_paths):
    n_reads += 1
    n_bases += len(seq)
    if len(seq) < 180:
        continue
    for i, (f, r) in enumerate(patterns):
        n = seq.count(f) + (seq.count(r) if r != f else 0)
        if n:
            counts[i] += n
            reads_with[i] += 1

sc_median = statistics.median(c for (_, kind, _, _), c in zip(sites, counts) if kind == 'single_copy')
with open(out_prefix + '_sites.tsv', 'w') as out:
    out.write('dataset\tsite\tsite_type\tdescription\tk\treads_searched\tbases_searched\tkmer_count\t'
              'reads_with_kmer\tunique_ok\tsingle_copy_median_kmer_count\tper_unit_copy\n')
    for (name, kind, desc, k), c, rw, ok in zip(sites, counts, reads_with, check):
        out.write(f'{dataset}\t{name}\t{kind}\t{desc}\t180\t{n_reads}\t{n_bases}\t{c}\t{rw}\t{ok}\t'
                  f'{sc_median:g}\t{c / sc_median if sc_median else 0:.4f}\n')
with open(out_prefix + '_kmers.tsv', 'w') as out:
    out.write('dataset\tsite\tsite_type\tk\tkmer\tcount\n')
    for (name, kind, desc, k), c in zip(sites, counts):
        out.write(f'{dataset}\t{name}\t{kind}\t180\t{k}\t{c}\n')
print(dataset, 'reads', n_reads, 'single-copy median', sc_median, 'IX', counts[0], 'all unique_ok', all(check))
