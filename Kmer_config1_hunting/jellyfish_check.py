"""The census k-mers counted again with Jellyfish, an independent k-mer counter, strand by strand.

Usage:
  python3 -I jellyfish_check.py fasta OUT.fa CENSUS_KMERS.tsv [CENSUS_KMERS.tsv ...]
      every census k-mer and its reverse complement, for 'jellyfish count --if' (counted without -C, so the two
      strands are counted apart)
  python3 -I jellyfish_check.py compare JELLYFISH_DUMP.tsv OUT_KMERS.tsv OUT_SITES.tsv CENSUS_KMERS.tsv [...]
      JELLYFISH_DUMP.tsv = 'jellyfish dump -c -t' output (k-mer, count)
      OUT_KMERS.tsv: per k-mer, the census count and the Jellyfish counts of the k-mer as written ('as_written') and of its
      reverse complement ('reverse_complement'); OUT_SITES.tsv: per site, the median of each, and the share of hits
      on the reverse-complement strand (about 0.5 when reads come from both strands equally)
CENSUS_KMERS.tsv: *_census_kmers.tsv and *_census_controls_kmers.tsv of junction_census.py and census_controls.py
(the single-copy k-mers, which are in both files, are counted once).
"""
import statistics
import sys

COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(s):
    return s.translate(COMP)[::-1]


def census_rows(paths):
    rows, seen = [], set()
    for path in paths:
        with open(path) as fh:
            head = fh.readline().rstrip('\n').split('\t')
            for line in fh:
                r = dict(zip(head, line.rstrip('\n').split('\t')))
                r.setdefault('site_type', 'single_copy' if r['site'].startswith('single_copy') else 'control')
                if (r['site'], r['kmer_number']) not in seen:
                    seen.add((r['site'], r['kmer_number']))
                    rows.append(r)
    return rows


def main():
    mode = sys.argv[1]
    rows = census_rows(sys.argv[3:] if mode == 'fasta' else sys.argv[5:])
    if mode == 'fasta':
        seen = set()
        with open(sys.argv[2], 'w') as out:
            for r in rows:
                for k in (r['kmer'], rc(r['kmer'])):
                    if k not in seen:
                        seen.add(k)
                        out.write(f'>{len(seen)}\n{k}\n')
        return
    jf = {}
    for line in open(sys.argv[2]):
        k, c = line.split()
        jf[k] = int(c)
    sites = {}
    with open(sys.argv[3], 'w') as out:
        out.write('dataset\tsite\tsite_type\tkmer_number\tkmer\tcensus_count\tjellyfish_as_written\t'
                  'jellyfish_reverse_complement\tjellyfish_total\tsame_count\n')
        for r in rows:
            k = r['kmer']
            a, b = jf.get(k, 0), jf.get(rc(k), 0)
            c = int(r['count'])
            out.write(f"{r['dataset']}\t{r['site']}\t{r['site_type']}\t{r['kmer_number']}\t{k}\t{c}\t{a}\t{b}\t{a + b}\t"
                      f"{'yes' if a + b == c else 'no'}\n")
            s = sites.setdefault((r['dataset'], r['site'], r['site_type']), [])
            s.append((c, a, b))
    with open(sys.argv[4], 'w') as out:
        out.write('dataset\tsite\tsite_type\tn_kmers\tkmers_same_count\tmedian_census_count\tmedian_jellyfish_total\t'
                  'jellyfish_as_written_sum\tjellyfish_reverse_complement_sum\tshare_reverse_complement\n')
        for (d, name, kind), v in sites.items():
            same = sum(1 for c, a, b in v if a + b == c)
            sa, sb = sum(a for c, a, b in v), sum(b for c, a, b in v)
            share = f'{sb / (sa + sb):.3f}' if sa + sb else ''
            out.write(f"{d}\t{name}\t{kind}\t{len(v)}\t{same}\t{statistics.median(c for c, a, b in v):g}\t"
                      f"{statistics.median(a + b for c, a, b in v):g}\t{sa}\t{sb}\t{share}\n")


if __name__ == '__main__':
    main()
