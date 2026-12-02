#!/usr/bin/env python3
"""
native_end_walks.py -- read every included read inward from each native end it carries, and ask how far it gets.

Each walk is classified by the arm it starts on:
  left   the read runs from the native end through A (c2 1-4,126) into B: the start of a unit (config1 left end,
         or a config2 unit at the left end of a concatemer)
  right  the read turns at the end of A (the config1 inversion): the inverted A of config1 (config1 right end)
  short  the read stops before either can be seen

Why: a linear config2 monomer would give reads that run from a native end through exactly one unit and stop at
the unit end (walk length ~15.0 kb, left arm). config1 molecules broken near the inner edge of a terminal inverted
repeat give reads of the same length from either arm (19.2 kb - 4.1 kb), so the left arm is compared with the right
arm, which is config1 by definition.
Second test (head-to-tail runs): left walks that pass one whole config2 unit -- do they stop at the end of the next
unit (c2 14,880-15,029)? The random expectation n * 150 / 15,029 assumes uniform stops; reads rarely reach the end of
a second unit, so it is an upper bound, and such stops include concatemers broken near the config1 TIR edge.

Note: start_at_terminus / end_at_terminus in the per-read table are in the canonical orientation (orientation_shown),
while 01.projection/*.segments.tsv is in read orientation, so the two flags are swapped for reverse_complement reads.

usage: native_end_walks.py <02.results/native_structure_per_read.tsv> <01.projection dir> <out_dir>
output: native_end_walks.tsv (one row per walk), native_end_walks_summary.tsv
"""
import csv, sys, collections

table, proj, out = sys.argv[1:4]
U, WIN, TOL = 15029, 150, 60
inc = {(r['platform'], r['read_id']): r for r in csv.DictReader(open(table), delimiter='\t') if r['quant_status'] == 'included'}

rows = []
for plat, tag in (('HiFi', 'hifi'), ('ONT', 'ont')):
    S = collections.defaultdict(list)
    for s in csv.DictReader(open(f'{proj}/{tag}.segments.tsv'), delimiter='\t'):
        if (plat, s['read_id']) in inc:
            S[s['read_id']].append((int(s['q_start']), int(s['q_end']), s['strand'], int(s['c2_entry']), int(s['c2_exit'])))
    for rid, ss in S.items():
        r = inc[(plat, rid)]; L = int(r['read_length']); ss.sort()
        rc_ = r['orientation_shown'] == 'reverse_complement'
        at_start, at_end = (r['end_at_terminus'], r['start_at_terminus']) if rc_ else (r['start_at_terminus'], r['end_at_terminus'])
        walks = []                                  # each walk is read inward from the native end
        if at_start == 'yes': walks.append(('read start', ss))
        if at_end == 'yes':
            walks.append(('read end', [(L - qe, L - qs, '+' if st == '-' else '-', ex, en) for qs, qe, st, en, ex in reversed(ss)]))
        for side, w in walks:
            if w[0][2] != '+' or w[0][3] > 150: continue
            x = w[0][4]
            arm = 'left' if x >= 4426 else 'right' if (len(w) > 1 and x <= 4186) else 'short'
            run = len(w) >= 2 and arm == 'left' and x >= U - TOL and w[1][2] == '+' and r['structure_class'].startswith('E.')
            rows.append((plat, r['read_type'], rid, L, side, arm, L - w[0][0], w[-1][4], r['structure_class'][:2].rstrip('.'),
                         ('yes' if w[-1][4] >= U - WIN + 1 else 'no') if run else '-'))

with open(f'{out}/native_end_walks.tsv', 'w') as o:
    o.write('platform\tread_type\tread_id\tread_length\tnative_end_at\tarm\twalk_length\tstop_c2\tclass\truns_test_stop_at_unit_end\n')
    for r in sorted(rows): o.write('\t'.join(map(str, r)) + '\n')
with open(f'{out}/native_end_walks_summary.tsv', 'w') as o:
    o.write('# walks from a native end, by walk length (200-bp bins): left arm vs right arm (right = config1 by definition)\n')
    o.write('platform\twalk_length_bin\tleft\tright\tshort\n')
    for plat in ('HiFi', 'ONT'):
        c = collections.Counter((r[5], r[6] // 200 * 200) for r in rows if r[0] == plat)
        for k in range(13000, 17000, 200):
            o.write(f'{plat}\t{k}-{k + 199}\t{c[("left", k)]}\t{c[("right", k)]}\t{c[("short", k)]}\n')
    o.write('\n# head-to-tail runs: class E left walks through one whole config2 unit; stop in the last 150 bp of a unit?\n')
    o.write('platform\twalks\tstop_in_last_150bp\tupper_bound_expected(n*150/15029)\n')
    for plat in ('HiFi', 'ONT'):
        R = [r for r in rows if r[0] == plat and r[9] != '-']
        o.write(f'{plat}\t{len(R)}\t{sum(r[9] == "yes" for r in R)}\t{len(R) * WIN / U:.1f}\n')
print(open(f'{out}/native_end_walks_summary.tsv').read())
