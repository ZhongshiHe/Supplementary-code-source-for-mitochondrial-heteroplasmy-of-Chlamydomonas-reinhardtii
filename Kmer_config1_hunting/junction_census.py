"""K-mer census: counts the k-mers across chosen junctions in a strain's reads; the k-mers are built from the strain's
own sequence.

Usage: python3 -I junction_census.py REF.fa CONSENSUS.fa LABEL OUT_PREFIX READS [READS ...]
  REF.fa        c2 plus the 142-bp piece of NC_001638.1 (reference/c2_and_NCpiece.fa; contigs 'c2' and 'NCpiece')
  CONSENSUS.fa  samtools consensus of the strain's reads on REF.fa, made with -a --show-del yes --show-ins yes --mark-ins,
                so that every reference position can be found again ('*' = base deleted in the strain, '_X' = inserted base X;
                samtools 1.21 writes '_', its help text says '+': both are read)
  READS         FASTQ or FASTA files, plain or gzipped; each read is searched on both strands
Writes OUT_PREFIX_census_sites.tsv (one line per site) and OUT_PREFIX_census_kmers.tsv (one line per k-mer).

Sites (each is the place where one piece of sequence meets the next):
  junction    J1 configuration 1 fold-back c2 142 -> reverse complement of c2 4,118 (configuration 1 = c2 + c2 1-142 +
              reverse complement of c2 4,118 -> 1; the 8 bases before the join, GGTGTGTT = c2 135-142, are also the
              reverse complement of c2 4,126 -> 4,119, so the same join can be written c2 134 -> reverse complement of
              c2 4,126);
              J2 c2 86 -> piece 1; J3 piece 142 -> reverse complement of c2 532;
              J4 end-to-start join c2 15,029 -> c2 1 (present in every form)
  present     the normal unit across c2 86|87, 142|143, 532|533, 4,126|4,127, and inside the piece (71|72): is the sequence there?
  single_copy c2 4,500|4,501, 5,500|5,501 ... 14,500|14,501 (11 sites): one copy per molecule in every form; used to scale the counts
  background  24 joins that no model predicts (12 turns to the reverse complement, 12 jumps on the same strand), fixed seed
K-mers: all 31-mers that cross the site with at least 8 bases on each side. At a junction, bases that both sides share
(microhomology; 8 bases at J1 in CC-5325, 11 in CC-4603) do not count towards these 8. A junction k-mer is kept only if it is absent from c2 and from the piece
and from the strain's own unit and piece (both strands); a present or single_copy k-mer only if it occurs once in the
strain's own unit and piece together (both strands).
Strain sequence: the consensus where it has a base, otherwise the reference base (counted in ref_fallback_bases); a contig
missing from the consensus file (the 142-bp piece in HiFi consensus files) is the reference throughout.
Where the consensus has the contig but no base (N) within 21 bases after a 'present' site, the strain carries more than one form there
(CC-4603 at c2 143-160): the forms are then read from the reads themselves (the 21 bases that follow the strain's
21 bases before the site; every form carried by at least 10% of these reads, except the junctions J1-J3), k-mers are made
for each form, and the site's count is the sum over forms of the median k-mer count. The forms are listed in the description.
per_unit_copy = median count over the site's k-mers / median count over all single_copy k-mers. Each k-mer is counted
the same way, whatever site it belongs to, so this is the number of copies of the site per molecule, read length aside.
"""
import collections
import gzip
import random
import statistics
import sys

K = 31
ANCHOR = 8
FLANK = 60
COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            if name:
                seqs[name] = ''.join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.upper())
    if name:
        seqs[name] = ''.join(buf)
    return seqs


def parse_consensus(seq):
    """List with one string per reference position: the strain's bases there ('' if deleted, 'N' if not called)."""
    out = []
    i = 0
    while i < len(seq):
        c = seq[i]
        if c in '+_':
            out[-1] += seq[i + 1]
            i += 2
            continue
        out.append('' if c == '*' else c)
        i += 1
    return out


class Strain:
    def __init__(self, ref, cons):
        self.ref = ref
        self.cons = {n: parse_consensus(s) for n, s in cons.items()}
        for n, c in self.cons.items():      # stop if the consensus does not fit the reference
            if n not in ref or len(c) != len(ref[n]):
                sys.exit(f'consensus contig {n}: {len(c)} positions, reference {len(ref.get(n, ""))}')
        self.fallback = 0

    def seg(self, name, a, b, strand):
        """Strain sequence of reference positions a..b (1-based, inclusive), on the given strand."""
        r = self.ref[name]
        c = self.cons.get(name)
        a, b = max(a, 1), min(b, len(r))
        parts = []
        for p in range(a, b + 1):
            x = c[p - 1] if c is not None and len(c) == len(r) else 'N'
            if 'N' in x:
                x = r[p - 1]
                self.fallback += 1
            parts.append(x)
        s = ''.join(parts)
        return s if strand == '+' else rc(s)

    def before(self, name, pos, strand, n=FLANK):
        """n bases read on `strand` that end with position pos."""
        return self.seg(name, pos - n + 1, pos, '+') if strand == '+' else self.seg(name, pos, pos + n - 1, '-')

    def after(self, name, pos, strand, n=FLANK):
        """n bases read on `strand` that start with position pos."""
        return self.seg(name, pos, pos + n - 1, '+') if strand == '+' else self.seg(name, pos - n + 1, pos, '-')


def common_prefix(a, b):
    n = 0
    while n < min(len(a), len(b)) and a[n] == b[n]:
        n += 1
    return n


def sites_list():
    S = []
    S.append(('J1_config1_turn', 'junction', ('c2', 142, '+'), ('c2', 4118, '-'), 'c2 142 -> c2 4,118 (reverse complement) = c2 134 -> c2 4,126'))
    S.append(('J2_c2_86_to_piece', 'junction', ('c2', 86, '+'), ('NCpiece', 1, '+'), 'c2 86 -> 142-bp piece base 1'))
    S.append(('J3_piece_to_c2_532', 'junction', ('NCpiece', 142, '+'), ('c2', 532, '-'), '142-bp piece base 142 -> c2 532 (reverse complement)'))
    S.append(('J4_end_to_start', 'junction', ('c2', 15029, '+'), ('c2', 1, '+'), 'c2 15,029 -> c2 1'))
    for p in (86, 142, 532, 4126):
        S.append((f'present_c2_{p}_{p + 1}', 'present', ('c2', p, '+'), ('c2', p + 1, '+'), f'c2 {p:,} -> {p + 1:,} (normal unit)'))
    S.append(('present_piece_71_72', 'present', ('NCpiece', 71, '+'), ('NCpiece', 72, '+'), '142-bp piece 71 -> 72'))
    for p in range(4500, 14501, 1000):
        S.append((f'single_copy_c2_{p}', 'single_copy', ('c2', p, '+'), ('c2', p + 1, '+'), f'c2 {p:,} -> {p + 1:,}'))
    # background joins: positions kept away from the unit ends, the two repeat edges and short fold-backs seen in read alignments
    avoid = [(1, 700), (3950, 4300), (14700, 15029), (1544, 1756), (2969, 3288), (6130, 6330), (618, 818),
             (11189, 11389), (12679, 12892)]
    ok = lambda p: all(not (a <= p <= b) for a, b in avoid)
    rng = random.Random(2026)
    turns, jumps = [], []
    while len(turns) < 12:
        p, q = rng.randint(1, 15029), rng.randint(1, 15029)
        if ok(p) and ok(q) and abs(p - q) > 1000:
            turns.append((p, q))
    while len(jumps) < 12:
        p, q = rng.randint(1, 15029), rng.randint(1, 15029)
        if ok(p) and ok(q) and abs(p - q) > 1000:
            jumps.append((p, q))
    for p, q in turns:
        S.append((f'bg_turn_{p}_{q}', 'background', ('c2', p, '+'), ('c2', q, '-'), f'c2 {p:,} -> c2 {q:,} (reverse complement)'))
    for p, q in jumps:
        S.append((f'bg_jump_{p}_{q}', 'background', ('c2', p, '+'), ('c2', q, '+'), f'c2 {p:,} -> c2 {q:,} (same strand)'))
    return S


def kmers_for_site(st, kind, left, right, forbid, refcat):
    L = st.before(*left)
    R = st.after(*right)
    j = len(L)
    seq = L + R
    h_r = h_l = 0
    if kind in ('junction', 'background'):
        # microhomology: how far R goes on like L's own continuation, and how far back L matches what precedes R
        lname, lpos, lstr = left
        rname, rpos, rstr = right
        lcont = st.after(lname, lpos + 1 if lstr == '+' else lpos - 1, lstr)
        rprev = st.before(rname, rpos - 1 if rstr == '+' else rpos + 1, rstr)
        h_r = common_prefix(R, lcont)
        h_l = common_prefix(L[::-1], rprev[::-1])
    out = []
    for s in range(0, len(seq) - K + 1):
        if s <= j - h_l - ANCHOR and s + K >= j + h_r + ANCHOR:
            k = seq[s:s + K]
            if 'N' in k:
                continue
            if kind in ('junction', 'background'):
                if k in forbid:
                    continue
            else:
                if refcat.count(k) + refcat.count(rc(k)) != 1:
                    continue
            out.append(k)
    return out, h_l + h_r


def read_forms(anchor, read_paths, exclude, min_share=0.10):
    """Forms that follow `anchor` in the reads: the 21 bases after it, carried by >= min_share of the reads with the anchor."""
    tally = collections.Counter()
    ra = rc(anchor)
    for seq in reads(read_paths):
        for x in (seq, None):
            if x is None:
                if ra not in seq:
                    break
                x = rc(seq)
            i = x.find(anchor)
            if i >= 0 and len(x) - i - len(anchor) >= 21:
                tally[x[i + len(anchor):i + len(anchor) + 21]] += 1
    tot = sum(tally.values())
    return [(f, n) for f, n in tally.most_common() if tot and n >= min_share * tot and not any(f.startswith(e[:12]) for e in exclude)], tot


def open_any(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def reads(paths):
    for p in paths:
        with open_any(p) as fh:
            first = fh.readline()
            if first.startswith('@'):
                while first:
                    seq = fh.readline().strip().upper()
                    fh.readline()
                    fh.readline()
                    yield seq
                    first = fh.readline()
            else:
                buf = []
                for line in [first] + list(fh):
                    if line.startswith('>'):
                        if buf:
                            yield ''.join(buf).upper()
                        buf = []
                    else:
                        buf.append(line.strip())
                if buf:
                    yield ''.join(buf).upper()


def main():
    ref_path, cons_path, label, prefix = sys.argv[1:5]
    read_paths = sys.argv[5:]
    ref = read_fasta(ref_path)
    cons = read_fasta(cons_path)
    st = Strain(ref, cons)
    # the strain's own unit and piece; present and single_copy k-mers must occur once in these, junction k-mers in neither
    own_c2 = st.seg('c2', 1, len(ref['c2']), '+')
    own_piece = st.seg('NCpiece', 1, len(ref['NCpiece']), '+')
    refcat = own_c2 + '|' + own_piece
    forbid = set()
    for s in (ref['c2'], rc(ref['c2']), ref['NCpiece'], rc(ref['NCpiece']), own_c2, rc(own_c2), own_piece, rc(own_piece)):
        for i in range(len(s) - K + 1):
            forbid.add(s[i:i + K])
    sites = []
    index = {}
    junction_right_sides = [st.after(*right) for name, kind, left, right, desc in sites_list() if kind == 'junction']
    for name, kind, left, right, desc in sites_list():
        st.fallback = 0
        forms = None
        if kind == 'present':
            cons_right = st.cons.get(right[0])
            rr = [cons_right[p - 1] if cons_right and len(cons_right) == len(ref[right[0]]) else 'N'
                  for p in range(right[1], min(right[1] + 21, len(ref[right[0]]) + 1))]
            # Forms are read from the reads only where the strain's consensus has the contig but calls no base (N) in the
            # 21 bases after the site (the reads disagree: CC-4603 at c2 143-160). A contig missing from the consensus file
            # (HiFi: long reads do not align to the 142-bp piece on its own) is taken from the reference, as at every
            # other site.
            if cons_right is not None and len(cons_right) == len(ref[right[0]]) and any('N' in x for x in rr):
                anchor = st.before(*left, n=21)
                found, tot = read_forms(anchor, read_paths, junction_right_sides)
                forms = [(anchor + f, n) for f, n in found]
                desc += ' [forms in reads: ' + ', '.join(f'{f[21:29]}... {n}/{tot}' for f, n in forms) + ']'
        if forms:
            kms, groups = [], []
            for gi, (fseq, n) in enumerate(forms):
                for s0 in range(21 - 21, 21 - 9):
                    k = fseq[s0:s0 + K]
                    if len(k) == K and refcat.count(k) + refcat.count(rc(k)) <= 1:
                        kms.append(k)
                        groups.append(gi)
            micro = 0
        else:
            kms, micro = kmers_for_site(st, kind, left, right, forbid, refcat)
            groups = [0] * len(kms)
        sites.append({'name': name, 'kind': kind, 'desc': desc, 'kmers': kms, 'micro': micro, 'fallback': st.fallback,
                      'counts': [0] * len(kms), 'groups': groups, 'reads_any': 0, 'occ': 0, 'kmer_hits_in_occ': 0})
        for ki, k in enumerate(kms):
            index.setdefault(k, []).append((len(sites) - 1, ki))
            index.setdefault(rc(k), []).append((len(sites) - 1, ki))
    n_reads = n_bases = 0
    get = index.get
    for seq in reads(read_paths):
        n_reads += 1
        n_bases += len(seq)
        hits = None
        for i in range(len(seq) - K + 1):
            h = get(seq[i:i + K])
            if h:
                if hits is None:
                    hits = {}
                for si, ki in h:
                    hits.setdefault(si, []).append((i, ki))
        if hits:
            for si, lst in hits.items():
                site = sites[si]
                site['reads_any'] += 1
                for i, ki in lst:
                    site['counts'][ki] += 1
                # occurrences in this read: hits closer than K bases belong to one copy of the site
                pos = sorted(i for i, ki in lst)
                site['occ'] += 1 + sum(1 for a, b in zip(pos, pos[1:]) if b - a > K)
                site['kmer_hits_in_occ'] += len(lst)
    sc = [c for s in sites if s['kind'] == 'single_copy' for c in s['counts']]
    sc_median = statistics.median(sc) if sc else 0
    with open(prefix + '_census_sites.tsv', 'w') as out:
        out.write('dataset\tsite\tsite_type\tdescription\treads_searched\tbases_searched\tn_kmers\tmicrohomology_bp\t'
                  'ref_fallback_bases\tmedian_kmer_count\tmin_kmer_count\tmax_kmer_count\treads_with_any_kmer\t'
                  'site_copies_in_reads\tsingle_copy_median_kmer_count\tper_unit_copy\n')
        for s in sites:
            c = s['counts']
            # sum over the forms of the site (one form except where read_forms() found several)
            med = sum(statistics.median([x for x, g in zip(c, s['groups']) if g == gi]) for gi in sorted(set(s['groups']))) if c else 0
            per = med / sc_median if sc_median else 0
            out.write(f"{label}\t{s['name']}\t{s['kind']}\t{s['desc']}\t{n_reads}\t{n_bases}\t{len(c)}\t{s['micro']}\t"
                      f"{s['fallback']}\t{med:g}\t{min(c) if c else 0}\t{max(c) if c else 0}\t{s['reads_any']}\t{s['occ']}\t"
                      f"{sc_median:g}\t{per:.4f}\n")
    with open(prefix + '_census_kmers.tsv', 'w') as out:
        out.write('dataset\tsite\tsite_type\tkmer_number\tkmer\tcount\n')
        for s in sites:
            for ki, k in enumerate(s['kmers']):
                out.write(f"{label}\t{s['name']}\t{s['kind']}\t{ki + 1}\t{k}\t{s['counts'][ki]}\n")


if __name__ == '__main__':
    main()
