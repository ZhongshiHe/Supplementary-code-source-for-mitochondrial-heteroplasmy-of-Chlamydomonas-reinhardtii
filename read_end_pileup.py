#!/usr/bin/env python3
"""
read_end_pileup.py -- where do included reads end, along the whole 15,029-bp unit?

Why: c2 position 1 was chosen to be the Vahrenholz end, the same start as config1. That is only a coordinate
choice, but a linear config2 monomer with its own ends at some other position X would cross c2 15029|1 and look
like head-to-tail units. Its reads would then pile up at X, as config1 reads pile up at the native end (c2 43).
This counts every read start and read end (in c2 coordinates, both strands together) and lists the busiest bases,
inside and outside the native-end region c2 1-150.

Read ends are taken from the projection (first segment entry, last segment exit). Ends a few bp past c2 15029 are
reported as c2 15029 here, because such short overhangs are not projected; README 8.3/8.6 check those on the raw read.

usage: read_end_pileup.py <03.native_structure dir> <out_dir>
output: read_end_pileup.tsv (platform, region, rank, c2_position, n_read_ends)
"""
import sys, csv, collections

base, out = sys.argv[1], sys.argv[2]
inc = {r['read_id'] for r in csv.DictReader(open(f'{base}/02.results/native_structure_per_read.tsv'), delimiter='\t')
       if r['quant_status'] == 'included'}
rows = []
for plat, lab in (('hifi', 'HiFi'), ('ont', 'ONT')):
    segs = collections.defaultdict(list)
    for s in csv.DictReader(open(f'{base}/01.projection/{plat}.segments.tsv'), delimiter='\t'):
        if s['read_id'] in inc: segs[s['read_id']].append(s)
    ends = collections.Counter()
    for ss in segs.values():
        ss.sort(key=lambda s: int(s['seg_idx']))
        ends[int(ss[0]['c2_entry'])] += 1
        ends[int(ss[-1]['c2_exit'])] += 1
    n = sum(ends.values())
    regions = {'native-end region c2 1-150': lambda p: p <= 150,
               'rest of the unit c2 151-15028': lambda p: 150 < p < 15029,
               'unit end c2 15029 (projection)': lambda p: p == 15029}
    print(f'{lab}: {n:,} read ends ({n / 15029:.2f} per base on average)')
    for reg, f in regions.items():
        top = [(p, c) for p, c in ends.most_common() if f(p)][:10]
        for k, (p, c) in enumerate(top, 1):
            rows.append((lab, reg, k, p, c))
        print(f'  {reg}: ' + ', '.join(f'c2 {p}: {c}' for p, c in top[:5]))
with open(f'{out}/read_end_pileup.tsv', 'w') as o:
    o.write('platform\tregion\trank\tc2_position\tn_read_ends\n')
    for r in rows: o.write('\t'.join(map(str, r)) + '\n')
