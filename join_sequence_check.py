#!/usr/bin/env python3
"""
join_sequence_check.py -- re-check every head-to-tail join (c2 15029|1) directly on the raw read sequence.

Why: c2 position 1 is the first base of the 40-nt Vahrenholz end, and config1 carries the same
"end of B | Vahrenholz end" sequence internally (c1 15029|15030, followed by the 142-bp H piece and the
inversion). So the join sequence itself cannot tell config1 from config2. Two questions are tested here:
  1. Is the join strict (B end directly followed by c2 1, with no unknown sequence)?
     -> indels/mismatches in a 21-bp window centred on the join, versus the same window at a control
        point inside B (normal read error), and versus config1's internal copy of the same sequence.
  2. What follows the H piece: config2 (c2 143 onwards, same direction) or config1 (the inversion)?
     -> local alignment of the read window to both templates; the score difference comes only from
        the sequence after c2 142.

Templates (+ orientation, join at index PRE):
  T2 = c2[15029-PRE+1 .. 15029] + c2[1 .. POST]          config2 head-to-tail
  T1 = c1[15029-PRE+1 .. 15029+POST]                     config1: B end | H (c2 1-142) | inverted A

usage: join_sequence_check.py <03.native_structure dir> <hifi.fastq> <ont.fa> <out_dir>
outputs: join_sequence_check.tsv (one row per CIRC junction), join_sequence_summary.tsv
"""
import sys, csv, re, os, collections
import parasail

base, hifi_fq, ont_fa, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
PRE, POST = 500, 1100
WIN_PRE, WIN_POST = 450, 1000          # read window around the join (+ orientation)
CTRL = 250                             # control point: 250 bp before the join, inside B
HW = 10                                # half-width of the window scored around the join / control


def rd(p):
    return ''.join(l.strip() for l in open(p) if not l.startswith('>')).upper()


def rc(s):
    return s.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]


c1, c2 = rd(f'{base}/00.ref_check/c1.fa'), rd(f'{base}/00.ref_check/c2.fa')
T2 = c2[15029 - PRE:] + c2[:POST]
T1 = c1[15029 - PRE:15029 + POST]
assert T2[:PRE + 134] == T1[:PRE + 134]          # identical up to the 8-bp microhomology at c2 135-142
JOIN80 = c2[15029 - 40:] + c2[:40]               # B end + full 40-nt Vahrenholz end

# reads and classes
cls, rtype = {}, {}
for r in csv.DictReader(open(f'{base}/02.results/native_structure_per_read.tsv'), delimiter='\t'):
    if r['quant_status'] == 'included':
        cls[r['read_id']] = r['structure_class'].split('.')[0]
        rtype[r['read_id']] = {'ONT_duplex': 'duplex', 'ONT_simplex': 'simplex'}.get(r['read_type'], 'HiFi')
J = []
for plat in ('hifi', 'ont'):
    for j in csv.DictReader(open(f'{base}/01.projection/{plat}.junctions.tsv'), delimiter='\t'):
        if j['type'] == 'CIRC' and j['read_id'] in cls:
            j['plat'] = 'HiFi' if plat == 'hifi' else 'ONT'
            J.append(j)
need = {j['read_id'] for j in J}


def load(path):
    seqs = {}
    with open(path) as fh:
        first = fh.read(1)
    with open(path) as fh:
        if first == '>':
            name, buf = None, []
            for l in fh:
                if l.startswith('>'):
                    if name in need: seqs[name] = ''.join(buf)
                    name, buf = l[1:].split()[0], []
                else:
                    buf.append(l.strip())
            if name in need: seqs[name] = ''.join(buf)
        else:
            while True:
                h = fh.readline()
                if not h: break
                s = fh.readline().strip(); fh.readline(); fh.readline()
                n = h[1:].split()[0]
                if n in need: seqs[n] = s
    return seqs


SEQ = load(hifi_fq); SEQ.update(load(ont_fa))
M = parasail.matrix_create('ACGT', 2, -3)


def align(q, t):
    """local alignment; returns score, template span, and per-template-position read ops"""
    r = parasail.sw_trace_striped_16(q, t, 5, 2, M)
    cig = r.cigar
    s = cig.decode.decode() if isinstance(cig.decode, bytes) else cig.decode
    ops = [(int(n), o) for n, o in re.findall(r'(\d+)([=XIDM])', s)]
    ti, qi = cig.beg_ref, cig.beg_query
    # parasail pads the traceback with leading/trailing indel runs: strip them (D = template, I = read)
    while ops and ops[0][1] in 'DI':
        n, o = ops.pop(0)
        if o == 'D': ti += n
        else: qi += n
    while ops and ops[-1][1] in 'DI':
        ops.pop()
    beg = ti
    # events[tpos] = (mismatch, inserted read bases before this template base, deleted)
    ev = {}
    pend_ins = 0
    for n, o in ops:
        if o == 'I':
            pend_ins += n; qi += n
        elif o == 'D':
            for k in range(n):
                ev[ti + k] = (0, pend_ins if k == 0 else 0, 1); pend_ins = 0
            ti += n
        else:
            for k in range(n):
                ev[ti + k] = (1 if o == 'X' else 0, pend_ins if k == 0 else 0, 0); pend_ins = 0
            ti += n; qi += n
    return r.score, beg, ti - 1, ev


def window_errors(ev, centre):
    """mismatch + inserted + deleted bases between template centre-HW .. centre+HW-1; None if not covered"""
    keys = range(centre - HW, centre + HW)
    if not all(k in ev for k in keys): return None
    return sum(ev[k][0] + ev[k][2] + (ev[k][1] if k != centre - HW else 0) for k in keys)


rows = []
for j in J:
    seq = SEQ.get(j['read_id'])
    if seq is None: continue
    q = int(j['read_pos'])
    if j['form'] == 'f':
        w = seq[max(0, q - WIN_PRE):q + WIN_POST]
    else:
        w = rc(seq[max(0, q - WIN_POST):q + WIN_PRE])
    w = w.upper()
    s2, b2, e2, ev2 = align(w, T2)
    s1, b1, e1, ev1 = align(w, T1)
    jerr = window_errors(ev2, PRE)
    cerr = window_errors(ev2, PRE - CTRL)
    rows.append({
        'platform': j['plat'], 'read_type': rtype[j['read_id']], 'read_id': j['read_id'], 'class': cls[j['read_id']], 'role': j['role'],
        'junction_idx': j['junction_idx'], 'structural_gap_bp': j['structural_gap'],
        'score_config2_template': s2, 'score_config1_template': s1, 'score_diff_2_minus_1': s2 - s1,
        'config2_tmpl_span': f'{b2 - PRE}..{e2 - PRE}', 'bp_aligned_past_c2_142_config2': max(0, e2 - (PRE + 141)),
        'errors_21bp_at_join': '' if jerr is None else jerr, 'errors_21bp_control_in_B': '' if cerr is None else cerr,
        'exact_B40_Vahrenholz40': 'yes' if JOIN80 in w else 'no',
    })

cols = list(rows[0])
with open(f'{out}/join_sequence_check.tsv', 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for r in rows: o.write('\t'.join(str(r[c]) for c in cols) + '\n')


def med(v):
    v = sorted(v); return v[len(v) // 2] if v else ''


groups = collections.defaultdict(list)
for r in rows:
    kind = 'config1 internal B|H (reference copy)' if r['role'] == 'internal' else f"head-to-tail join, class {r['class']}"
    groups[(r['platform'], kind)].append(r)
    if r['platform'] == 'ONT': groups[(f"ONT {r['read_type']}", kind)].append(r)
with open(f'{out}/join_sequence_summary.tsv', 'w') as o:
    hdr = ['platform', 'junction_kind', 'n_joins', 'n_template_config2_wins', 'n_template_config1_wins',
           'median_bp_past_c2_142', 'n_join_window_scored', 'join_window_0_errors_pct', 'control_window_0_errors_pct',
           'join_window_mean_errors', 'control_window_mean_errors', 'exact_B40_Vahrenholz40_pct']
    o.write('\t'.join(hdr) + '\n')
    for (p, k), rr in sorted(groups.items()):
        sc = [r for r in rr if r['errors_21bp_at_join'] != '' and r['errors_21bp_control_in_B'] != '']
        je = [r['errors_21bp_at_join'] for r in sc]; ce = [r['errors_21bp_control_in_B'] for r in sc]
        line = [p, k, len(rr), sum(r['score_diff_2_minus_1'] > 0 for r in rr), sum(r['score_diff_2_minus_1'] < 0 for r in rr),
                med([r['bp_aligned_past_c2_142_config2'] for r in rr]), len(sc),
                f'{100 * sum(e == 0 for e in je) / max(len(je), 1):.1f}', f'{100 * sum(e == 0 for e in ce) / max(len(ce), 1):.1f}',
                f'{sum(je) / max(len(je), 1):.2f}', f'{sum(ce) / max(len(ce), 1):.2f}',
                f"{100 * sum(r['exact_B40_Vahrenholz40'] == 'yes' for r in rr) / len(rr):.1f}"]
        o.write('\t'.join(map(str, line)) + '\n')
print(open(f'{out}/join_sequence_summary.tsv').read())
