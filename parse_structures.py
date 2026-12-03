#!/usr/bin/env python3
"""
parse_structures.py -- infer the organisation of config1 / config2 units on single long reads.

IDEA ("project onto config2, then parse")
  config1 = c2[1..15029] + c2[1..142] + revcomp(c2[1..4126])   (100% identical, 8-bp microhomology)
  config2 has no internal repeats > ~50 bp, so every mito base of a read projects to ONE position
  and strand of config2.  Each read therefore becomes a *walk* of config2 segments.  config1 and
  config2 differ only by junctions in that walk:
      CIRC  (+15029 -> +1)        config2 wrap-around (circle / head-to-tail tandem); ALSO inside config1
      INV1  (+142   -> -4126)     the config1-specific inversion (end of H piece -> inverted TIR)
      TERM  (-~43   -> +~43)      two molecule termini joined (config1 ends are both c2 pos ~43)
      FOLD  (+x -> -x, x random)  foldback / palindromic chimera, typical library artefact
      OTHER anything else (novel junction), and a CIRC or INV1 join with more than T bp of unexplained read
            sequence between its two sides (e.g. a foreign insert or a short fold-back in the read)
  Unit rules (orientation-aware):
      * a unit containing INV1 is config1; INV1 orientation gives config1(+)/(-)
      * CIRC directly followed by the 142-bp H piece and INV1 is internal to config1;
        every other CIRC is a unit boundary
      * a unit with no INV1 whose 3' end (in + orientation) passes 15029 -> 1 and then continues
        beyond the inversion point (>= c2 400) is config2 (config1 would have inverted there)
      * otherwise the unit is shared sequence and labelled config1/2 (ambiguous)

usage: parse_structures.py --paf reads_vs_c2.paf --reads reads.fa[stq][.gz] --platform hifi|ont --out prefix
"""
import sys, argparse, collections, gzip, re
import parasail

C2LEN, HEND, TEND, C1LEN = 15029, 142, 4126, 19289
TERM_POS = 43            # empirical double-stranded terminus (c2 coordinate) of native molecules
MINEV = 300              # min aligned read bp on BOTH sides of a discriminating junction to call config1/config2


def flip(s):
    return '-' if s == '+' else '+'


def rc(s):
    return s.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]


def read_seqs(path, keep):
    op = gzip.open if path.endswith('.gz') else open
    seqs = {}
    with op(path, 'rt') as fh:
        first = fh.read(1)
    with op(path, 'rt') as fh:
        if first == '>':
            name, buf = None, []
            for l in fh:
                if l.startswith('>'):
                    if name in keep: seqs[name] = ''.join(buf)
                    name, buf = l[1:].split()[0], []
                else:
                    buf.append(l.strip())
            if name in keep: seqs[name] = ''.join(buf)
        else:
            while True:
                h = fh.readline()
                if not h: break
                s = fh.readline().strip(); fh.readline(); fh.readline()
                n = h[1:].split()[0]
                if n in keep: seqs[n] = s
    return seqs


class Seg:
    __slots__ = ('qs', 'qe', 'strand', 'entry', 'exit', 'src', 'ident')

    def __init__(self, qs, qe, strand, entry, exit_, src, ident):
        self.qs, self.qe, self.strand, self.entry, self.exit, self.src, self.ident = qs, qe, strand, entry, exit_, src, ident

    @property
    def lo(self): return min(self.entry, self.exit)

    @property
    def hi(self): return max(self.entry, self.exit)

    def __repr__(self):
        return f"{self.strand}{self.entry}..{self.exit}[{self.qs}-{self.qe}]"


# ---------------------------------------------------------------- gap rescue (Smith-Waterman)
C2 = C2RC = None


def rescue(gseq, offset, min_id):
    """align an unaligned read piece to config2 (both strands); return Seg or None"""
    best = None
    for strand, ref in (('+', C2), ('-', C2RC)):
        r = parasail.sw_trace_striped_16(gseq, ref, 5, 2, parasail.dnafull)
        if r.score <= 0: continue
        cig = r.cigar
        ops = [(int(n), o) for n, o in re.findall(r'(\d+)([=XIDM])', cig.decode.decode() if isinstance(cig.decode, bytes) else cig.decode)]
        qb, qe_, rb, re_ = cig.beg_query, r.end_query, cig.beg_ref, r.end_ref
        # parasail may pad the traceback with leading/trailing indel runs: strip them
        while ops and ops[0][1] in 'DI':
            n, o = ops.pop(0)
            if o == 'D': rb += n
            else: qb += n
        while ops and ops[-1][1] in 'DI':
            ops.pop()
        m = sum(n for n, o in ops if o == '=')
        cols = sum(n for n, o in ops)
        if cols == 0: continue
        ident = m / cols
        if best is None or r.score > best[0]:
            best = (r.score, strand, qb, qe_, rb, re_, ident, qe_ - qb + 1)
    if best is None: return None
    score, strand, qb, qe_, rb, re_, ident, alen = best
    if alen < 30 or ident < min_id: return None
    if strand == '+':
        entry, exit_ = rb + 1, re_ + 1
    else:
        entry, exit_ = C2LEN - rb, C2LEN - re_
    return Seg(offset + qb, offset + qe_ + 1, strand, entry, exit_, 'rescue', round(ident, 3))


# ---------------------------------------------------------------- junction typing
def classify(L, R, read_gap, T):
    sL, xL, sR, eR = L.strand, L.exit, R.strand, R.entry
    for form, (a, x, b, e) in (('f', (sL, xL, sR, eR)), ('r', (flip(sR), eR, flip(sL), xL))):
        if a == '+' and b == '+' and x >= C2LEN - T and e <= 1 + T and read_gap <= T:
            return 'CIRC', form
        if a == '+' and b == '-' and abs(x - HEND) <= T + 8 and abs(e - TEND) <= T + 8 and read_gap <= T:
            return 'INV1', form
        if a == '+' and b == '-' and x >= C2LEN - T and abs(e - TEND) <= T + 8 and 60 <= read_gap <= 300:
            return 'CIRC_INV1', form          # H piece present but not aligned
        if a == '-' and b == '+' and x <= 150 + T and e <= 150 + T:
            return 'TERM', 'f'
    if sL != sR and abs(xL - eR) <= 300:
        return 'FOLD', 'f'
    return 'OTHER', 'f'


def is_H(s, T):
    return s.lo <= 1 + T and s.hi <= HEND + T + 8 and (s.qe - s.qs) <= 320


# ---------------------------------------------------------------- per-read parse
def parse_read(rid, rlen, segs, seq, T, min_id):
    segs.sort(key=lambda s: (s.qs, -s.qe))
    # drop contained segments
    kept = []
    for s in segs:
        if kept and s.qe <= kept[-1].qe + 20 and (s.qe - s.qs) < (kept[-1].qe - kept[-1].qs):
            continue
        kept.append(s)
    segs = kept
    # rescue internal and terminal unaligned pieces
    if seq is not None:
        pieces = []
        bounds = [0] + [x for s in segs for x in (s.qs, s.qe)] + [rlen]
        for i in range(0, len(bounds), 2):
            a, b = bounds[i], bounds[i + 1]
            if 30 <= b - a <= 5000: pieces.append((a, b))
        for a, b in pieces:
            for _ in range(3):           # up to 3 hits per gap
                if b - a < 30: break
                r = rescue(seq[a:b], a, min_id)
                if r is None: break
                segs.append(r)
                # continue on the larger remaining side
                left, right = (a, r.qs), (r.qe, b)
                a, b = left if left[1] - left[0] >= right[1] - right[0] else right
        segs.sort(key=lambda s: (s.qs, -s.qe))
    # merge collinear neighbours
    merged = []
    for s in segs:
        if merged:
            L = merged[-1]
            if L.strand == s.strand:
                dref = (s.entry - L.exit - 1) if s.strand == '+' else (L.exit - s.entry - 1)
                dq = s.qs - L.qe
                if -50 <= dref <= 1000 and abs(dref - dq) <= 100:
                    L.qe, L.exit, L.src = max(L.qe, s.qe), s.exit, 'merged'
                    continue
            if s.qe <= L.qe:      # contained after rescue
                continue
        merged.append(s)
    segs = merged
    # junctions
    J = []
    for L, R in zip(segs, segs[1:]):
        g = R.qs - L.qe
        t, form = classify(L, R, g, T)
        J.append({'type': t, 'form': form, 'gap': g, 'xL': L.exit, 'sL': L.strand, 'eR': R.entry, 'sR': R.strand,
                  'qpos': (L.qe + R.qs) // 2})
    # internal CIRC (config1 U->H)
    for i, j in enumerate(J):
        j['internal'] = j['type'] in ('INV1', 'CIRC_INV1')
        if j['type'] == 'CIRC':
            if j['form'] == 'f' and i + 1 < len(J) and is_H(segs[i + 1], T) and J[i + 1]['type'] == 'INV1' and J[i + 1]['form'] == 'f':
                j['internal'] = True
            if j['form'] == 'r' and i - 1 >= 0 and is_H(segs[i], T) and J[i - 1]['type'] == 'INV1' and J[i - 1]['form'] == 'r':
                j['internal'] = True
    # units
    units, cur = [], [0]
    for i, j in enumerate(J):
        if j['internal']:
            cur.append(i + 1)
        else:
            units.append(cur); cur = [i + 1]
    units.append(cur)
    U = []
    for ui, idx in enumerate(units):
        first, last = idx[0], idx[-1]
        jin = [J[k] for k in range(first, last)]          # internal junctions
        jleft = J[first - 1] if first > 0 else None
        jright = J[last] if last < len(J) else None
        inv = [j for j in jin if j['type'] in ('INV1', 'CIRC_INV1')]
        u = {'segs': [segs[k] for k in idx], 'jleft': jleft, 'jright': jright, 'ref': 'c2', 'weak': False}
        if inv:
            u['ref'] = 'c1'
            if len(set(j['form'] for j in inv)) > 1 or len(inv) > 1:
                u['cfg'], u['strand'] = 'config1?', '?'
            else:
                u['cfg'], u['strand'] = 'config1', '+' if inv[0]['form'] == 'f' else '-'
            # config1 coordinates
            c1 = []
            k_inv = jin.index(inv[0]) + first          # index of seg left of inversion junction
            for k in idx:
                s = segs[k]
                if u['strand'] == '+':
                    if k <= k_inv:
                        if k == k_inv and inv[0]['type'] == 'INV1':
                            f = lambda p: p + C2LEN          # H piece
                        else:
                            f = lambda p: p                  # U part
                    else:
                        f = lambda p: C1LEN + 1 - p          # inverted tail
                else:
                    if k <= k_inv:
                        f = lambda p: C1LEN + 1 - p
                    elif k == k_inv + 1 and inv[0]['type'] == 'INV1':
                        f = lambda p: p + C2LEN
                    else:
                        f = lambda p: p
                c1 += [f(s.entry), f(s.exit)]
            u['lo'], u['hi'] = min(c1), max(c1)
            # evidence = aligned read bp on the shorter side of the inversion junction
            left = sum(segs[k].qe - segs[k].qs for k in idx if k <= k_inv)
            right = sum(segs[k].qe - segs[k].qs for k in idx if k > k_inv)
            u['evidence'] = min(left, right)
            if u['cfg'] == 'config1' and u['evidence'] < MINEV:
                u['cfg'], u['weak'] = 'config1/2', True
        else:
            s = segs[idx[0]]
            u['strand'] = s.strand
            u['lo'], u['hi'] = s.lo, s.hi
            # 3' end in + orientation
            if s.strand == '+':
                j3, nb = jright, (segs[last + 1] if last + 1 < len(segs) else None)
            else:
                j3, nb = jleft, (segs[first - 1] if first > 0 else None)
            u['evidence'] = 0
            if (s.hi >= C2LEN - T and j3 is not None and j3['type'] == 'CIRC' and not j3['internal']
                    and nb is not None and nb.hi > HEND):
                # evidence = min(unit bp before 15029|1, neighbour bp beyond the c2-142 inversion point)
                u['evidence'] = min(s.qe - s.qs, nb.hi - HEND)
                if u['evidence'] >= MINEV:
                    u['cfg'] = 'config2'
                else:
                    u['cfg'], u['weak'] = 'config1/2', True
            else:
                u['cfg'] = 'config1/2'
        U.append(u)
    return segs, J, U


def unit_label(u):
    return f"{u['cfg']}({u['strand']})"


def unit_coords(u):
    pre = 'c1' if u['cfg'].startswith('config1') and u['cfg'] != 'config1/2' else 'c2'
    if u['strand'] == '-':
        return f"{pre}:{u['hi']}-{u['lo']}"
    return f"{pre}:{u['lo']}-{u['hi']}"


def unit_full(u, T):
    if u['cfg'] == 'config1':
        return u['lo'] <= TERM_POS + T and u['hi'] >= C1LEN + 1 - TERM_POS - T
    if u['cfg'] == 'config2':
        return u['lo'] <= 1 + T and u['hi'] >= C2LEN - T
    return False


def junction_text(j, T):
    g = j['gap']
    if j['type'] == 'CIRC':
        miss = (C2LEN - j['xL']) + (j['eR'] - 1) if j['form'] == 'f' else (j['xL'] - 1) + (C2LEN - j['eR'])
    elif j['type'] == 'TERM':
        miss = (j['xL'] - TERM_POS) + (j['eR'] - TERM_POS)   # relative to native terminus (c2 43)
    else:
        miss = 0
    sg = g - miss if j['type'] in ('CIRC', 'TERM') else g
    if abs(sg) <= 2:
        txt = '0 bp'
    elif sg > 0:
        txt = f'{sg} bp gap'
    else:
        txt = f'{-sg} bp overlap'
    return txt, sg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--paf', required=True); ap.add_argument('--reads', required=True)
    ap.add_argument('--c2', required=True); ap.add_argument('--platform', choices=['hifi', 'ont'], required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    T = 30 if a.platform == 'hifi' else 60
    min_id = 0.90 if a.platform == 'hifi' else 0.80
    global C2, C2RC
    C2 = ''.join(l.strip() for l in open(a.c2) if not l.startswith('>')).upper(); C2RC = rc(C2)
    segs = collections.defaultdict(list); rlen = {}
    for l in open(a.paf):
        f = l.rstrip('\n').split('\t')
        q, ql, qs, qe, st, ts, te = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8])
        rlen[q] = ql
        if qe - qs < 100: continue
        entry, exit_ = (ts + 1, te) if st == '+' else (te, ts + 1)
        segs[q].append(Seg(qs, qe, st, entry, exit_, 'mm2', round(int(f[9]) / int(f[10]), 3)))
    seqs = read_seqs(a.reads, set(segs))
    rows, jrows, srows = [], [], []
    for rid in sorted(segs):
        S, J, U = parse_read(rid, rlen[rid], segs[rid], seqs.get(rid), T, min_id)
        L = rlen[rid]
        # molecular ends at the native terminus
        s0, sN = S[0], S[-1]
        # (segment must extend beyond the 142-bp H copy, otherwise a break inside H would look like a terminus)
        start_term = s0.qs <= 30 and s0.strand == '+' and s0.entry <= 150 and s0.hi > 300
        end_term = (L - sN.qe) <= 30 and sN.strand == '-' and sN.exit <= 150 and sN.hi > 300
        org_asread = '-'.join(unit_label(u) for u in U)
        # canonical orientation: first config1 unit (+); else first config2 unit (+); else first unit (+)
        ref = [u for u in U if u['cfg'] == 'config1'] or [u for u in U if u['cfg'] == 'config2'] or U
        flipit = ref[0]['strand'] == '-'
        items = [(u['cfg'], flip(u['strand']) if flipit else u['strand'], u['lo'], u['hi'], unit_full(u, T), u['ref'], u['weak'])
                 for u in U]
        JNAME = {'CIRC': 'head-to-tail c2:15029|1', 'TERM': 'terminus-terminus (hairpin?)', 'FOLD': 'foldback',
                 'OTHER': 'novel junction'}
        def jdesc(j):
            d = JNAME.get(j['type'], j['type'])
            if j['type'] in ('FOLD', 'OTHER'): d += f" c2:{j['sL']}{j['xL']}|{j['sR']}{j['eR']}"
            return d
        jts = [junction_text(u['jright'], T)[0] + ', ' + jdesc(u['jright']) for u in U[:-1]]
        t5, t3 = start_term, end_term
        if flipit:
            items, jts, t5, t3 = items[::-1], jts[::-1], end_term, start_term
        org = '-'.join(f'{c}({s})' for c, s, *_ in items)
        min_ev = min([u['evidence'] for u in U if u['cfg'] in ('config1', 'config2')], default=0)
        parts = ['[TERMINUS]'] if t5 else []
        for i, (c, s, lo, hi, full, pre, weak) in enumerate(items):
            crd = f'{pre}:{hi}-{lo}' if s == '-' else f'{pre}:{lo}-{hi}'
            parts.append(f"{c}({s})[{crd}{'|full' if full else ''}{'|weak' if weak else ''}]")
            if i < len(jts): parts.append(f'-[{jts[i]}]-')
        if t3: parts.append('[TERMINUS]')
        start_term, end_term = t5, t3          # from here on: termini of the organization AS SHOWN (canonical orientation),
                                               # not of the raw read; segments/junctions files stay in read orientation
        alnb = sum(s.qe - s.qs for s in S)
        flags = []
        jt = collections.Counter(j['type'] for j in J if not j['internal'])
        if jt.get('FOLD'): flags.append('foldback')
        if jt.get('OTHER'): flags.append('novel_junction')
        if any(u['cfg'] == 'config1?' for u in U): flags.append('multi_inversion')
        if any(u['weak'] for u in U): flags.append('weak_call_downgraded')
        if alnb / L < 0.8: flags.append(f'low_aligned_frac')
        rows.append([rid, L, org, ' '.join(parts), len(U), sum(unit_full(u, T) for u in U),
                     ','.join(f'{k}:{v}' for k, v in sorted(jt.items())) or '-',
                     'yes' if start_term else 'no', 'yes' if end_term else 'no',
                     f'{alnb / L:.3f}', ','.join(flags) or '-', 'reverse_complement' if flipit else 'as_read', org_asread, min_ev])
        for i, j in enumerate(J):
            txt, sg = junction_text(j, T)
            arm = min(j['qpos'], L - j['qpos']) / max(j['qpos'], L - j['qpos'], 1)
            gseq = ''
            if seqs.get(rid) and 0 < j['gap'] <= 300:
                lq = S[i].qe; gseq = seqs[rid][lq:lq + j['gap']]
            jrows.append([rid, L, i + 1, j['type'], j['form'], 'internal' if j['internal'] else 'boundary',
                          f"{j['sL']}{j['xL']}", f"{j['sR']}{j['eR']}", j['gap'], sg, txt, j['qpos'], f'{arm:.3f}', gseq or '-'])
        for i, s in enumerate(S):
            ui = next(k for k, u in enumerate(U) if s in u['segs'])
            srows.append([rid, L, i + 1, ui + 1, unit_label(U[ui]), s.qs, s.qe, s.strand, s.entry, s.exit, s.src, s.ident])
    with open(a.out + '.reads.tsv', 'w') as o:
        o.write('\t'.join(['read_id', 'read_length', 'organization', 'organization_detail', 'n_units', 'n_full_units',
                           'boundary_junctions', 'start_at_terminus', 'end_at_terminus', 'aligned_frac', 'flags',
                           'orientation_shown', 'organization_as_read', 'min_evidence_bp']) + '\n')
        for r in rows: o.write('\t'.join(map(str, r)) + '\n')
    with open(a.out + '.junctions.tsv', 'w') as o:
        o.write('\t'.join(['read_id', 'read_length', 'junction_idx', 'type', 'form', 'role', 'left_exit_c2', 'right_entry_c2',
                           'read_gap', 'structural_gap', 'gap_text', 'read_pos', 'arm_ratio', 'gap_seq']) + '\n')
        for r in jrows: o.write('\t'.join(map(str, r)) + '\n')
    with open(a.out + '.segments.tsv', 'w') as o:
        o.write('\t'.join(['read_id', 'read_length', 'seg_idx', 'unit_idx', 'unit', 'q_start', 'q_end', 'strand', 'c2_entry',
                           'c2_exit', 'source', 'identity']) + '\n')
        for r in srows: o.write('\t'.join(map(str, r)) + '\n')
    print(f'{a.platform}: {len(rows)} reads parsed', file=sys.stderr)


if __name__ == '__main__':
    main()
