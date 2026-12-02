#!/usr/bin/env python3
"""
validate_blastn.py -- independent (blastn) targeted validation of the inferred read arrangements.

For a stratified random sample of reads (up to N per platform x arrangement, all reads of rare arrangements,
plus N per exclusion category):

 TEST 1  whole-read model test
     The predicted molecule is rebuilt from the two ASSEMBLIES using only the claimed units, orientations and
     coordinates (organization_detail).  blastn aligns the read to
        MODEL       the predicted arrangement
        ALT_C1      config1 alone             (= "there is no extra config2 unit")
        ALT_C2T     config2 x 4 head-to-tail  (= "config2 circle/tandem, there is no config1 inversion")
     cov_X = fraction of the read's mito span covered by the best COLLINEAR blastn chain (one strand, query and subject
     both increasing, indels <= 1 kb tolerated; a 15029|1 wrap or an inversion can never be chained).
     A true arrangement is explained end-to-end by MODEL (cov >= 0.95 HiFi / 0.90 ONT); a wrong competitor breaks at the
     discriminating junction.  evidence_vs_X = (cov_MODEL - cov_X) * span  [bp the competitor cannot explain].
     Verdict: config1 claimed -> evidence_vs_config2tandem >= 200 bp; config2 claimed -> evidence_vs_config1 >= 200 bp;
     config1/2-only reads -> CONFIRMED_ambiguous if both evidences < 300 bp (the parser's own call threshold).

 TEST 2  junction-window test
     A +-500 bp window of the read around every junction is aligned to the two competing junction sequences:
        INV1 (config1 inversion)  PRED = config1[14664..15663] (U end-H-inverted A)   ALT = config2 continuing (c2 14664..15029,1..634)
        CIRC boundary (15029|1)   PRED = c2[14530..15029]+c2[1..500]                  ALT = config1[14530..15529] (inversion after H)
        TERM / FOLD / OTHER       PRED = assembly at the predicted left/right coordinates  ALT = left side continuing collinearly
     PASS: PRED covers >= 90% of the window and >= 15 points more than ALT.

usage: [HIFI_READS=reads.fq ONT_READS=reads.fa VALID_TMP=dir] validate_blastn.py <03.native_structure dir> <out_dir> [N=20] [seed=1] [threads=24]
"""
import sys, os, csv, re, random, subprocess, tempfile, collections
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_structures import read_seqs, rc   # noqa: E402

base, outd = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 20
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 1
THREADS = int(sys.argv[5]) if len(sys.argv) > 5 else 24
os.makedirs(outd, exist_ok=True)
TMP = os.environ.get('VALID_TMP', tempfile.mkdtemp(prefix='valid_'))
os.makedirs(TMP, exist_ok=True)

C1 = ''.join(l.strip() for l in open(f'{base}/00.ref_check/c1.fa') if not l.startswith('>')).upper()
C2 = ''.join(l.strip() for l in open(f'{base}/00.ref_check/c2.fa') if not l.startswith('>')).upper()
L2 = len(C2)


def c2circ(a, b):
    """1-based inclusive c2 interval on the circle (a may be <1 or b > L2)"""
    return ''.join(C2[(p - 1) % L2] for p in range(a, b + 1))


def c2strand(strand, x, n, side):
    """n bp of config2 adjacent to coordinate x on `strand`. side='before': bases read just before (and incl.) x;
    side='after': bases read from x onward."""
    if strand == '+':
        return c2circ(x - n + 1, x) if side == 'before' else c2circ(x, x + n - 1)
    return rc(c2circ(x, x + n - 1)) if side == 'before' else rc(c2circ(x - n + 1, x))


def flip(s): return '-' if s == '+' else '+'


# ------------------------------------------------------------------ blast helpers
def blast(q, s, task, tag):
    qf, sf = f'{TMP}/{tag}.q.fa', f'{TMP}/{tag}.s.fa'
    open(qf, 'w').write(f'>q\n{q}\n'); open(sf, 'w').write(f'>s\n{s}\n')
    cmd = ['blastn', '-task', task, '-query', qf, '-subject', sf, '-evalue', '1e-10', '-dust', 'no',
           '-outfmt', '6 qstart qend sstart send pident length bitscore']
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    os.remove(qf); os.remove(sf)
    H = []
    for l in out.splitlines():
        a = l.split('\t'); qs, qe, ss, se = map(int, a[:4])
        H.append((qs, qe, ss, se, float(a[4])))
    return H


def best_chain_cov(H, lo, hi, maxindel):
    """best collinear blastn chain (one strand; query AND subject progress monotonically; consecutive HSPs may be
    offset by an indel of <= maxindel bp). Returns (fraction of [lo,hi] covered, weighted %identity, max indel in chain).
    A wrap-around 15029|1 or an inversion cannot be chained, a sequencing/biological indel can."""
    best = (0, 0.0, 0)
    for plus in (True, False):
        X = []
        for qs, qe, ss, se, pid in H:
            if (se >= ss) != plus: continue
            a, b = (ss, se) if plus else (-ss, -se)
            qs2, qe2 = max(qs, lo), min(qe, hi)
            if qe2 < qs2: continue
            X.append((qs2, qe2, a, b, pid))
        X.sort()
        n = len(X); sc = [0] * n; pr = [-1] * n; mi = [0] * n
        for i in range(n):
            qs, qe, a, b, _ = X[i]; sc[i] = qe - qs + 1
            for k in range(i):
                qs0, qe0, a0, b0, _ = X[k]
                if qs < qs0 or qe <= qe0 or a < a0 - 100 or b <= b0: continue
                shift = abs((a - qs) - (a0 - qs0))
                if shift > maxindel: continue
                v = sc[k] + (qe - max(qs - 1, qe0))
                if v > sc[i]: sc[i], pr[i], mi[i] = v, k, max(mi[k], shift)
        if n:
            i = max(range(n), key=lambda x: sc[x])
            w = 0; tot = 0.0; j = i
            while j >= 0:
                L_ = X[j][1] - X[j][0] + 1; w += L_; tot += L_ * X[j][4]; j = pr[j]
            if sc[i] > best[0]: best = (sc[i], tot / w, mi[i])
    return best[0] / max(1, hi - lo + 1), best[1], best[2]


# ------------------------------------------------------------------ model construction
UNIT_RE = re.compile(r'(config1/2|config1|config2)\(([+-])\)\[(c[12]):(\d+)-(\d+)')


def build_model(detail):
    parts = []
    for cfg, st, ref, a, b in UNIT_RE.findall(detail):
        a, b = int(a), int(b); lo, hi = min(a, b), max(a, b)
        seq = (C1 if ref == 'c1' else C2)[lo - 1:hi]
        parts.append(rc(seq) if st == '-' else seq)
    return ''.join(parts)


ALT_C2T = C2 * 4


def junction_seqs(j):
    t, form = j['type'], j['form']
    sL, xL = j['left_exit_c2'][0], int(j['left_exit_c2'][1:])
    sR, eR = j['right_entry_c2'][0], int(j['right_entry_c2'][1:])
    if form == 'r':                      # bring to canonical form; blastn is strand-agnostic
        sL, xL, sR, eR = flip(sR), eR, flip(sL), xL
    if t in ('INV1', 'CIRC_INV1'):
        return C1[14663:15663], c2circ(14664, 15029) + c2circ(1, 634)
    if t == 'CIRC':
        return c2circ(14530, 15029) + c2circ(1, 500), C1[14529:15529]
    pred = c2strand(sL, xL, 500, 'before') + c2strand(sR, eR, 500, 'after')
    nxt = (xL + 1) if sL == '+' else (xL - 1)
    alt = c2strand(sL, xL, 500, 'before') + c2strand(sL, nxt, 500, 'after')
    return pred, alt


# ------------------------------------------------------------------ jobs
def job_read(args):
    key, seq, detail, span = args
    lo, hi = span
    model = build_model(detail)
    tol = 1000
    res = {}
    for name, subj in (('model', model), ('alt_c1', C1), ('alt_c2t', ALT_C2T)):
        if not subj:
            res[name] = (0.0, 0.0, 0); continue
        H = blast(seq[lo - 1:hi], subj, 'megablast', f'{key}.{name}')
        res[name] = best_chain_cov(H, 1, hi - lo + 1, tol)
    # whole read: any mito hit at all (for non-mito exclusions)
    H = blast(seq, C2 * 2, 'megablast', f'{key}.any')
    iv = sorted((a, b) for a, b, *_ in H)
    cov, cur = 0, None
    for a, b in iv:
        if cur is None or a > cur[1] + 1:
            if cur: cov += cur[1] - cur[0] + 1
            cur = [a, b]
        else: cur[1] = max(cur[1], b)
    if cur: cov += cur[1] - cur[0] + 1
    res['any_mito_frac_of_read'] = cov / len(seq)
    return key, res, len(model)


def job_junc(args):
    key, win, pred, alt = args
    hp = blast(win, pred, 'blastn', f'{key}.p'); ha = blast(win, alt, 'blastn', f'{key}.a')
    cp, pp, _ = best_chain_cov(hp, 1, len(win), 100)
    ca, _, _ = best_chain_cov(ha, 1, len(win), 100)
    return key, cp, ca, pp


# ------------------------------------------------------------------ main
def main():
    rows = list(csv.DictReader(open(f'{base}/02.results/native_structure_per_read.tsv'), delimiter='\t'))
    strata = collections.defaultdict(list)
    for r in rows:
        k = (r['platform'], r['organization_with_termini'] if r['quant_status'] == 'included' else '[' + r['quant_status'] + ']')
        strata[k].append(r)
    rnd = random.Random(SEED)
    sample = []
    for k in sorted(strata):
        v = strata[k]
        sample += [(k, r) for r in (v if len(v) <= N else rnd.sample(v, N))]
    print(f'{len(sample)} reads sampled from {len(strata)} strata', file=sys.stderr)

    # read sequences, mito span, junctions
    need = {'HiFi': set(), 'ONT': set()}
    for k, r in sample: need[r['platform']].add(r['read_id'])
    # read files: environment variables HIFI_READS / ONT_READS, else the project layout used here
    seqs = {'HiFi': read_seqs(os.environ.get('HIFI_READS', f'{base}/../01.HiFi_source/hifi_mito_reads.fastq'), need['HiFi']),
            'ONT': read_seqs(os.environ.get('ONT_READS', f'{base}/../02.ONT_source/ont_mito_reads.fa'), need['ONT'])}
    span, juncs = {}, collections.defaultdict(list)
    for plat, tag in (('HiFi', 'hifi'), ('ONT', 'ont')):
        for s in csv.DictReader(open(f'{base}/01.projection/{tag}.segments.tsv'), delimiter='\t'):
            if s['read_id'] in need[plat]:
                k = (plat, s['read_id']); a, b = int(s['q_start']) + 1, int(s['q_end'])
                lo, hi = span.get(k, (a, b)); span[k] = (min(lo, a), max(hi, b))
        for j in csv.DictReader(open(f'{base}/01.projection/{tag}.junctions.tsv'), delimiter='\t'):
            if j['read_id'] in need[plat]: juncs[(plat, j['read_id'])].append(j)

    rjobs, jjobs, meta = [], [], {}
    for i, (k, r) in enumerate(sample):
        key = f'r{i}'; pk = (r['platform'], r['read_id']); seq = seqs[r['platform']][r['read_id']]
        meta[key] = (k, r)
        rjobs.append((key, seq, r['organization_detail'], span[pk]))
        for j in juncs[pk]:
            if j['type'] == 'CIRC' and j['role'] == 'internal':
                continue                                   # covered by the INV1 window of the same config1 unit
            q = int(j['read_pos'])
            if q < 300 or len(seq) - q < 300:
                meta[f'{key}.j{j["junction_idx"]}'] = (k, r, j, 'untestable(<300bp to read end)'); continue
            win = seq[max(0, q - 500):q + 500]
            pred, alt = junction_seqs(j)
            jk = f'{key}.j{j["junction_idx"]}'; meta[jk] = (k, r, j, None)
            jjobs.append((jk, win, pred, alt))
    with Pool(THREADS) as P:
        RR = P.map(job_read, rjobs, chunksize=4)
        JJ = P.map(job_junc, jjobs, chunksize=8)

    # ---------------- per-read output
    hifi_thr, ont_thr, DIFF, AMB = 0.95, 0.90, 200, 300
    with open(f'{outd}/validation_per_read.tsv', 'w') as o:
        o.write('\t'.join(['stratum', 'platform', 'read_id', 'read_length', 'organization', 'quant_status', 'structure_class',
                           'mito_span_bp', 'cov_model', 'pid_model', 'cov_alt_config1', 'cov_alt_config2tandem',
                           'any_mito_frac_of_read', 'max_internal_indel_bp', 'evidence_vs_config1_bp', 'evidence_vs_config2tandem_bp', 'model_explains_read', 'config1_alt_rejected', 'config2tandem_alt_rejected',
                           'verdict']) + '\n')
        per_read = {}
        for key, res, mlen in RR:
            k, r = meta[key]; lo, hi = span[(r['platform'], r['read_id'])]; sp = hi - lo + 1
            thr = hifi_thr if r['platform'] == 'HiFi' else ont_thr
            cm, pm, indel = res['model']; c1 = res['alt_c1'][0]; c2 = res['alt_c2t'][0]
            ok = cm >= thr
            ev1, ev2 = round((cm - c1) * sp), round((cm - c2) * sp)
            rej1 = ev1 >= DIFF; rej2 = ev2 >= DIFF
            units = re.split(r'(?<=\))-', r['organization'])
            has1 = any(u.startswith('config1(') for u in units); has2 = any(u.startswith('config2(') for u in units)
            if r['quant_status'].startswith('excluded:mostly_non_mito'):
                verdict = 'CONFIRMED_non_mito' if res['any_mito_frac_of_read'] < 0.9 else 'FAIL'
            elif r['quant_status'].startswith(('excluded:artifact', 'excluded:novel')):
                verdict = ('FAIL_model' if not ok else
                           'CONFIRMED_junction_present' if (rej1 and rej2) else 'junction_explained_by_alternative')
            elif not ok:
                verdict = 'FAIL_model'
            else:
                need_ = []
                if has1: need_.append(rej2)          # config1 claimed -> config2-only explanation must fail
                if has2: need_.append(rej1)          # config2 claimed -> config1-only explanation must fail
                if not has1 and not has2:
                    verdict = 'CONFIRMED_ambiguous' if max(ev1, ev2) < AMB else 'CHECK_more_specific_than_called'
                else:
                    verdict = 'CONFIRMED' if all(need_) else 'FAIL_alt_not_rejected'
            per_read[key] = verdict
            o.write('\t'.join(map(str, [k[1], r['platform'], r['read_id'], r['read_length'], r['organization'], r['quant_status'],
                                        r['structure_class'], sp, f'{cm:.3f}', f'{pm:.2f}', f'{c1:.3f}', f'{c2:.3f}',
                                        f"{res['any_mito_frac_of_read']:.3f}", indel, ev1, ev2, ok, rej1, rej2, verdict])) + '\n')

    # ---------------- per-junction output
    jres = {jk: (cp, ca, pp) for jk, cp, ca, pp in JJ}
    with open(f'{outd}/validation_per_junction.tsv', 'w') as o:
        o.write('\t'.join(['stratum', 'platform', 'read_id', 'junction_idx', 'type', 'role', 'left_exit_c2', 'right_entry_c2',
                           'read_pos', 'cov_predicted_junction', 'pid_predicted', 'cov_alternative', 'verdict']) + '\n')
        for jk, m in meta.items():
            if '.j' not in jk: continue
            k, r, j, note = m
            if note:
                cp = ca = pp = float('nan'); v = note
            else:
                cp, ca, pp = jres[jk]
                v = 'CONFIRMED' if cp >= 0.90 and cp - ca >= 0.15 else 'FAIL'
            o.write('\t'.join(map(str, [k[1], r['platform'], r['read_id'], j['junction_idx'], j['type'], j['role'],
                                        j['left_exit_c2'], j['right_entry_c2'], j['read_pos'], f'{cp:.3f}', f'{pp:.2f}',
                                        f'{ca:.3f}', v])) + '\n')

    # ---------------- summary
    S = collections.defaultdict(collections.Counter)
    for key, v in per_read.items():
        k, r = meta[key]; S[k]['reads'] += 1; S[k]['read:' + v] += 1
    for jk, m in meta.items():
        if '.j' not in jk: continue
        k, r, j, note = m
        v = note or ('CONFIRMED' if jres[jk][0] >= 0.90 and jres[jk][0] - jres[jk][1] >= 0.15 else 'FAIL')
        S[k]['junctions'] += 1; S[k]['junc:' + ('untestable' if note else v)] += 1
    with open(f'{outd}/validation_summary.tsv', 'w') as o:
        o.write('platform\tstratum\tn_in_stratum\tn_sampled\treads_confirmed\treads_failed\tjunctions_tested\tjunctions_confirmed\t'
                'junctions_failed\tjunctions_untestable\tread_verdicts\n')
        for k in sorted(S):
            c = S[k]
            conf = sum(v for x, v in c.items() if x.startswith('read:CONFIRMED'))
            fail = sum(v for x, v in c.items() if x.startswith('read:') and not x.startswith('read:CONFIRMED'))
            vv = ';'.join(f'{x[5:]}:{v}' for x, v in sorted(c.items()) if x.startswith('read:'))
            o.write(f"{k[0]}\t{k[1]}\t{len(strata[k])}\t{c['reads']}\t{conf}\t{fail}\t"
                    f"{c['junctions'] - c['junc:untestable']}\t{c['junc:CONFIRMED']}\t{c['junc:FAIL']}\t{c['junc:untestable']}\t{vv}\n")
    print('done', file=sys.stderr)


if __name__ == '__main__':
    main()
