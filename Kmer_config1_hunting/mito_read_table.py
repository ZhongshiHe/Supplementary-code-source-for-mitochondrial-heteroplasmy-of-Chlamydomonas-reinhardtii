"""Per read: length, bases covered by mitochondrial alignments (union of all PAF hits on the read), fraction.
Usage: python3 mito_read_table.py hits.paf > table.tsv"""
import sys
reads = {}
for line in open(sys.argv[1]):
    f = line.split('\t')
    name, qlen, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
    reads.setdefault(name, [qlen, []])[1].append((qs, qe))
print('read_id\tread_length\tmito_bp\tmito_fraction')
for name, (qlen, iv) in reads.items():
    iv.sort()
    covered, cur_s, cur_e = 0, None, None
    for s, e in iv:
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                covered += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    covered += cur_e - cur_s
    print(f'{name}\t{qlen}\t{covered}\t{covered/qlen:.3f}')
