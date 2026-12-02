#!/usr/bin/env python3
"""Condense validation results by structure class / exclusion category. usage: validation_class_summary.py <03.validation>"""
import csv, sys, collections
d = sys.argv[1]
R = list(csv.DictReader(open(f'{d}/validation_per_read.tsv'), delimiter='\t'))
J = list(csv.DictReader(open(f'{d}/validation_per_junction.tsv'), delimiter='\t'))
grp = lambda r: r['structure_class'] if r['quant_status'] == 'included' else '[' + r['quant_status'] + ']'
G = {}
for r in R: G[(r['platform'], r['read_id'])] = grp(r)
S = collections.defaultdict(collections.Counter)
for r in R:
    k = (r['platform'], grp(r)); S[k]['reads'] += 1
    S[k]['conf'] += r['verdict'].startswith('CONFIRMED'); S[k][r['verdict']] += 1
for j in J:
    k = (j['platform'], G[(j['platform'], j['read_id'])])
    if j['verdict'].startswith('untestable'): S[k]['j_untest'] += 1; continue
    S[k]['j'] += 1; S[k]['j_conf'] += j['verdict'] == 'CONFIRMED'
with open(f'{d}/validation_summary_by_class.tsv', 'w') as o:
    o.write('platform\tclass\treads_sampled\treads_confirmed\tpct_confirmed\tjunction_windows_tested\tjunction_windows_confirmed\t'
            'pct_junctions_confirmed\tjunction_windows_untestable\tverdict_breakdown\n')
    for k in sorted(S):
        c = S[k]
        vb = ';'.join(f'{x}:{v}' for x, v in sorted(c.items()) if x not in ('reads', 'conf', 'j', 'j_conf', 'j_untest'))
        pj = f"{100 * c['j_conf'] / c['j']:.1f}" if c['j'] else '-'
        o.write(f"{k[0]}\t{k[1]}\t{c['reads']}\t{c['conf']}\t{100 * c['conf'] / c['reads']:.1f}\t{c['j']}\t{c['j_conf']}\t{pj}\t{c['j_untest']}\t{vb}\n")
print(open(f'{d}/validation_summary_by_class.tsv').read())
