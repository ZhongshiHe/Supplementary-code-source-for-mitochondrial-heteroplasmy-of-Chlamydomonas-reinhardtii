#!/usr/bin/env python3
"""
foldback_test.py -- what are the TERM (terminus-terminus) and FOLD (+x -> -x) palindromic junctions?

For every read with exactly one TERM or FOLD junction:
  * arm symmetry: a read that crosses one molecule forward and then comes back on the other strand
    (hairpin read-through) starts and ends at the SAME place of the molecule: first-segment entry ==
    last-segment exit (opposite strands). Two different molecules joined at the apex end at unrelated places.
  * adapter at the apex: ONT ligation-adapter sequence within +-100 bp of the apex (template-adapter-complement
    read-through), compared with control windows at ordinary head-to-tail (CIRC) junctions.
usage: foldback_test.py <01.projection dir> <ont_mito.fa> <out_dir>
"""
import csv, sys, collections, subprocess, statistics as st, parasail, random
proj, fa, out = sys.argv[1:4]
ADAPT = {'LA_top(kit14)': 'CCTGTACTTCGTTCAGTTACGTATTGCT', 'Y_top(kit9-12)': 'AATGTACTTCGTTCAGTTACGTATTGCT'}
comp = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(comp)[::-1]

def adapter_hit(w):
    best = 0
    for a in ADAPT.values():
        for q in (a, rc(a)):
            r = parasail.sw_trace_striped_16(q, w, 5, 2, parasail.dnafull)
            cig = r.cigar.decode.decode() if isinstance(r.cigar.decode, bytes) else r.cigar.decode
            ops = __import__('re').findall(r'(\d+)([=XIDM])', cig)
            m = sum(int(n) for n, op in ops if op == '='); alen = sum(int(n) for n, op in ops)
            if alen and m / alen >= 0.85: best = max(best, m)
    return best          # matched adapter bases in the best local hit with >= 85% identity (28 = full adapter)

def fetch(rid, a, b):
    o = subprocess.run(['samtools', 'faidx', fa, f'{rid}:{max(1, a)}-{b}'], capture_output=True, text=True).stdout
    return o.split('\n', 1)[1].replace('\n', '') if '\n' in o else ''

R = {r['read_id']: r for r in csv.DictReader(open(f'{proj}/ont.reads.tsv'), delimiter='\t')}
S = collections.defaultdict(list)
for r in csv.DictReader(open(f'{proj}/ont.segments.tsv'), delimiter='\t'): S[r['read_id']].append(r)
J = collections.defaultdict(list)
for j in csv.DictReader(open(f'{proj}/ont.junctions.tsv'), delimiter='\t'): J[j['read_id']].append(j)

def base(r): return __import__('re').sub(r'_\d+$', '', r)
dup = {base(r) for r in R if ';' in base(r)}
parents = set(p for d in dup for p in d.split(';'))

rows = []
random.seed(1)
for rid, js in J.items():
    pal = [j for j in js if j['type'] in ('TERM', 'FOLD')]
    if len(pal) != 1 or float(R[rid]['aligned_frac']) < 0.9 or base(rid) in parents: continue
    j = pal[0]; ss = sorted(S[rid], key=lambda x: int(x['q_start']))
    f, l = ss[0], ss[-1]
    L = int(R[rid]['read_length']); apex = int(j['read_pos'])
    left, right = apex, L - apex
    sym = f['strand'] != l['strand'] and abs(int(f['c2_entry']) - int(l['c2_exit'])) <= 100
    t5, t3 = R[rid]['start_at_terminus'] == 'yes', R[rid]['end_at_terminus'] == 'yes'
    w = fetch(rid, apex - 100, apex + 100)
    rows.append({'read_id': rid, 'type': j['type'], 'read_type': 'duplex' if ';' in base(rid) else 'simplex',
                 'read_length': L, 'apex_c2': f"{j['left_exit_c2']}|{j['right_entry_c2']}", 'left_arm': left, 'right_arm': right,
                 'arm_ratio': round(min(left, right) / max(left, right), 3), 'second_arm_shorter': 'yes' if right < left else 'no', 'distal_start_c2': f"{f['strand']}{f['c2_entry']}",
                 'distal_end_c2': f"{l['strand']}{l['c2_exit']}", 'distal_ends_match': 'yes' if sym else 'no',
                 'distal_both_termini': 'yes' if (t5 and t3) else 'no', 'adapter_bp_at_apex': adapter_hit(w)})
# control windows: ordinary head-to-tail junctions in clean reads
ctrl = []
cj = [j for js in J.values() for j in js if j['type'] == 'CIRC' and j['role'] == 'boundary']
for j in random.sample(cj, min(400, len(cj))):
    p = int(j['read_pos']); ctrl.append(adapter_hit(fetch(j['read_id'], p - 100, p + 100)))

cols = list(rows[0].keys())
with open(f'{out}/foldback_reads.tsv', 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for r in rows: o.write('\t'.join(str(r[c]) for c in cols) + '\n')
with open(f'{out}/foldback_summary.tsv', 'w') as o:
    o.write('group\tn\tdistal_ends_match_pct\tsecond_arm_shorter_pct\tmedian_arm_ratio\tadapter>=20bp_at_apex_pct\tduplex_pct\n')
    for t in ('TERM', 'FOLD'):
        for sub in ('all', 'distal ends not both termini'):
            X = [r for r in rows if r['type'] == t and (sub == 'all' or r['distal_both_termini'] == 'no')]
            if not X: continue
            o.write(f"{t} ({sub})\t{len(X)}\t{100*sum(r['distal_ends_match']=='yes' for r in X)/len(X):.1f}\t"
                    f"{100*sum(r['second_arm_shorter']=='yes' for r in X)/len(X):.1f}\t{st.median(r['arm_ratio'] for r in X):.2f}\t{100*sum(r['adapter_bp_at_apex']>=20 for r in X)/len(X):.1f}\t"
                    f"{100*sum(r['read_type']=='duplex' for r in X)/len(X):.1f}\n")
    o.write(f"control: CIRC head-to-tail junctions\t{len(ctrl)}\t-\t-\t-\t{100*sum(c>=20 for c in ctrl)/len(ctrl):.1f}\t-\n")
print(open(f'{out}/foldback_summary.tsv').read())
