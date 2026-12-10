#!/usr/bin/env python3
"""
circle_test.py -- is there a population of free config2 circles?

A circle broken once becomes a linear molecule of EXACTLY one unit (15,029 bp), starting and ending at the same,
random, position (a 'circular permutation'). Linear tandems give reads of any length.
So: for every clean head-to-tail read (one strand, only c2 15029|1 junctions, no inversion, no terminus) compute
its span in unit coordinates  span = n_wraps*15029 + (end - start + 1)  and look for a pile-up at 15,029 (and 30,058).
Both read ends must be aligned to within 30 bp (the rule used for native ends), so that a native end cannot hide in
unaligned bases at a read end and the span covers the whole read.
usage: circle_test.py <02.results/native_structure_per_read.tsv> <01.projection dir> <out_dir>
"""
import csv, sys, collections
table, proj, out = sys.argv[1:4]
U = 15029
keep = {}
for r in csv.DictReader(open(table), delimiter='\t'):
    if r['quant_status'] == 'included' and 'INV1' not in r['boundary_junctions'] and r['start_at_terminus'] == 'no' \
            and r['end_at_terminus'] == 'no' and not r['structure_class'].startswith(('A.', 'B.', 'C.', 'D')):
        keep[(r['platform'], r['read_id'])] = r
rows = []
for plat, tag in (('HiFi', 'hifi'), ('ONT', 'ont')):
    S = collections.defaultdict(list)
    for s in csv.DictReader(open(f'{proj}/{tag}.segments.tsv'), delimiter='\t'):
        if (plat, s['read_id']) in keep: S[s['read_id']].append(s)
    J = collections.defaultdict(list)
    for j in csv.DictReader(open(f'{proj}/{tag}.junctions.tsv'), delimiter='\t'):
        if (plat, j['read_id']) in keep: J[j['read_id']].append(j['type'])
    for rid, ss in S.items():
        if any(t != 'CIRC' for t in J[rid]): continue
        ss.sort(key=lambda x: int(x['q_start']))
        if len({s['strand'] for s in ss}) != 1: continue
        if int(ss[0]['q_start']) > 30 or int(ss[-1]['read_length']) - int(ss[-1]['q_end']) > 30: continue   # read ends aligned
        st = ss[0]['strand']; a, b = int(ss[0]['c2_entry']), int(ss[-1]['c2_exit'])
        span = len(J[rid]) * U + ((b - a + 1) if st == '+' else (a - b + 1))
        rows.append((plat, rid, int(keep[(plat, rid)]['read_length']), st, a, b, len(J[rid]), span))
with open(f'{out}/circle_test_reads.tsv', 'w') as o:
    o.write('platform\tread_id\tread_length\tstrand\tc2_start\tc2_end\tn_wraps\tspan_in_unit_coords\n')
    for r in rows: o.write('\t'.join(map(str, r)) + '\n')
with open(f'{out}/circle_test_summary.tsv', 'w') as o:
    o.write('platform\tspan_window\tn_reads\treads_per_100bp\n')
    for plat in ('HiFi', 'ONT'):
        sp = [r[7] for r in rows if r[0] == plat]
        o.write(f'{plat}\tall clean head-to-tail reads\t{len(sp)}\t-\n')
        for lo, hi in ((13000, 14000), (14000, 14900), (14900, 14980), (14980, 15040), (15040, 15100), (15100, 16000), (16000, 17000),
                       (29900, 30020), (30020, 30080), (30080, 30200)):
            n = sum(lo <= s < hi for s in sp)
            o.write(f'{plat}\t{lo}-{hi - 1}\t{n}\t{100 * n / (hi - lo):.2f}\n')
# peak test: reads with exactly one wrap, span within +-20 bp of one unit, vs. the flanking +-500 bp
import math
def pois_sf(k, lam):   # P(X >= k), summed directly so tiny p-values do not underflow to 0
    return sum(math.exp(i * math.log(lam) - lam - math.lgamma(i + 1)) for i in range(k, k + 400))
HOT = lambda p: 9550 <= p <= 9750 or p >= 14990 or p <= 60      # known read-end hotspots (monomer-centre shear, unit end, terminus)
with open(f'{out}/circle_test_peak.tsv', 'w') as o:
    o.write('platform\tsubset\treads_1wrap\tobserved(span 15009-15048)\texpected_from_flanks\tfold\tpoisson_p\tstart_1kb_bins_occupied(of 15)\n')
    for plat in ('HiFi', 'ONT'):
        for sub in ('all', 'excluding reads with an end in a read-end hotspot'):
            X = [r for r in rows if r[0] == plat and r[6] == 1 and (sub == 'all' or not (HOT(r[4]) or HOT(r[5])))]
            d = [r[7] - U for r in X]
            obs = sum(-20 <= x < 20 for x in d); lam = sum((-520 <= x < -20) or (20 <= x < 520) for x in d) / 1000 * 40
            bins = {r[4] // 1000 for r in X if -20 <= r[7] - U < 20}
            o.write(f'{plat}\t{sub}\t{len(X)}\t{obs}\t{lam:.1f}\t{obs / lam:.1f}\t{pois_sf(obs, lam):.1e}\t{len(bins)}\n')
print(open(f'{out}/circle_test_summary.tsv').read()); print(open(f'{out}/circle_test_peak.tsv').read())
