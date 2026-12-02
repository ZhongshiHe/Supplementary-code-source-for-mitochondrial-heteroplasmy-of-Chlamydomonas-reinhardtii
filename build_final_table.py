#!/usr/bin/env python3
"""
build_final_table.py -- merge HiFi + ONT parser outputs into the final per-read table and summaries.

usage: build_final_table.py <proj_dir>/01.projection <out_dir>
outputs (in out_dir):
  native_structure_per_read.tsv     one row per mito read (both platforms); columns 1-4 = id, length, organization, detail
  summary_by_class.tsv              structure classes per platform, as % of included reads and of all mito reads
  summary_by_organization.tsv       every canonical organization (with TERMINUS marks) per platform
  summary_units_and_junctions.tsv   unit counts + junction-level (gap/overlap) statistics
  complete_molecules.tsv            reads spanning terminus-to-terminus = whole native molecules
"""
import csv, sys, re, os, collections

proj, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)


def units_of(org):
    return re.split(r'(?<=\))-', org)


def base_id(r):
    return re.sub(r'_\d+$', '', r)          # porechop split pieces: <id>_1, <id>_2


def compress(us):
    """config2(+)-config2(+)-config1(+) -> config2(+)x2-config1(+)"""
    outl = []
    for u in us:
        if outl and outl[-1][0] == u: outl[-1][1] += 1
        else: outl.append([u, 1])
    return '-'.join(f'{u}x{n}' if n > 1 else u for u, n in outl)


def classify(org, t5, t3):
    us = units_of(org)
    n1 = sum(u.startswith('config1(') for u in us)
    n2 = sum(u.startswith('config2(') for u in us)
    na = sum(u.startswith('config1/2') for u in us)
    if n1 == 1 and n2 == 0 and na == 0 and t5 and t3:
        return 'A. config1 monomer - complete molecule (terminus to terminus)'
    if n1 >= 1 and n2 >= 1:
        return ('B. config1+config2 concatemer - complete molecule' if t5 and t3
                else 'C. config1+config2 concatemer (partial read)')
    if n1 >= 1:
        return 'D. config1 only (partial read)' if na == 0 else 'D2. config1 + unresolved adjacent unit'
    if n2 >= 1:
        return 'E. config2 head-to-tail units (config1 junction not reached)'
    return 'F. shared sequence only (config1/config2 not distinguishable)'


rows = []
for plat in ('hifi', 'ont'):
    R = list(csv.DictReader(open(f'{proj}/{plat}.reads.tsv'), delimiter='\t'))
    parents = set()
    for r in R:
        b = base_id(r['read_id'])
        if ';' in b: parents.update(b.split(';'))
    for r in R:
        b = base_id(r['read_id'])
        if plat == 'hifi': rtype = 'HiFi'
        elif ';' in b: rtype = 'ONT_duplex'
        elif b in parents: rtype = 'ONT_simplex_parent_of_duplex'
        else: rtype = 'ONT_simplex'
        jt = r['boundary_junctions']
        if rtype == 'ONT_simplex_parent_of_duplex': q = 'excluded:duplicate_of_duplex_read'
        elif float(r['aligned_frac']) < 0.9: q = 'excluded:mostly_non_mito(aligned<0.9)'
        elif 'TERM' in jt or 'FOLD' in jt: q = 'excluded:artifact_junction(foldback/hairpin)'
        elif 'OTHER' in jt: q = 'excluded:novel_or_noisy_junction'
        else: q = 'included'
        t5, t3 = r['start_at_terminus'] == 'yes', r['end_at_terminus'] == 'yes'
        cls = classify(r['organization'], t5, t3) if q == 'included' else '-'
        org_t = '-'.join((['TERMINUS'] if t5 else []) + [compress(units_of(r['organization']))] + (['TERMINUS'] if t3 else []))
        rows.append({**r, 'platform': 'HiFi' if plat == 'hifi' else 'ONT', 'read_type': rtype, 'quant_status': q,
                     'structure_class': cls, 'organization_with_termini': org_t})

cols = ['read_id', 'read_length', 'organization', 'organization_detail', 'platform', 'read_type', 'quant_status',
        'structure_class', 'organization_with_termini', 'n_units', 'n_full_units', 'start_at_terminus', 'end_at_terminus',
        'boundary_junctions', 'aligned_frac', 'flags', 'orientation_shown', 'organization_as_read', 'min_evidence_bp']
with open(f'{out}/native_structure_per_read.tsv', 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for r in rows: o.write('\t'.join(str(r[c]) for c in cols) + '\n')

# ------------------------------------------------ class summary
with open(f'{out}/summary_by_class.tsv', 'w') as o:
    o.write('platform\tcategory\tn_reads\tpct_of_included\tpct_of_all_mito_reads\n')
    for plat in ('HiFi', 'ONT'):
        P = [r for r in rows if r['platform'] == plat]
        inc = [r for r in P if r['quant_status'] == 'included']
        o.write(f'{plat}\tALL mito reads (input)\t{len(P)}\t-\t100.0\n')
        for k, v in sorted(collections.Counter(r['quant_status'] for r in P).items()):
            o.write(f'{plat}\t[{k}]\t{v}\t-\t{100 * v / len(P):.2f}\n')
        for k, v in sorted(collections.Counter(r['structure_class'] for r in inc).items()):
            o.write(f'{plat}\t{k}\t{v}\t{100 * v / len(inc):.2f}\t{100 * v / len(P):.2f}\n')

# ------------------------------------------------ organization summary
with open(f'{out}/summary_by_organization.tsv', 'w') as o:
    o.write('platform\torganization_with_termini\tstructure_class\tn_reads\tpct_of_included\tmedian_read_length\n')
    for plat in ('HiFi', 'ONT'):
        inc = [r for r in rows if r['platform'] == plat and r['quant_status'] == 'included']
        G = collections.defaultdict(list)
        for r in inc: G[(r['organization_with_termini'], r['structure_class'])].append(int(r['read_length']))
        for (k, c), v in sorted(G.items(), key=lambda x: -len(x[1])):
            v.sort()
            o.write(f'{plat}\t{k}\t{c}\t{len(v)}\t{100 * len(v) / len(inc):.2f}\t{v[len(v) // 2]}\n')

# ------------------------------------------------ complete molecules
with open(f'{out}/complete_molecules.tsv', 'w') as o:
    o.write('platform\tread_id\tread_length\torganization\torganization_detail\n')
    for r in rows:
        if r['quant_status'] == 'included' and r['start_at_terminus'] == 'yes' and r['end_at_terminus'] == 'yes':
            o.write(f"{r['platform']}\t{r['read_id']}\t{r['read_length']}\t{r['organization']}\t{r['organization_detail']}\n")

# ------------------------------------------------ units + junctions
inc_ids = {(r['platform'], r['read_id']) for r in rows if r['quant_status'] == 'included'}
with open(f'{out}/summary_units_and_junctions.tsv', 'w') as o:
    o.write('platform\tmetric\tvalue\n')
    for plat, tag in (('HiFi', 'hifi'), ('ONT', 'ont')):
        inc = [r for r in rows if r['platform'] == plat and r['quant_status'] == 'included']
        U = collections.Counter()
        for r in inc:
            for u, part in zip(units_of(r['organization']), re.findall(r'(config[12/]+\([+-]\)\[[^\]]+\])', r['organization_detail'])):
                full = '|full' in part
                key = u.split('(')[0]
                U[key] += 1; U[key + ('_full' if full else '_partial')] += 1
        for k in sorted(U): o.write(f'{plat}\tunits:{k}\t{U[k]}\n')
        if U['config1']:
            o.write(f"{plat}\tratio config2_units/config1_units\t{U['config2'] / U['config1']:.3f}\n")
        J = [j for j in csv.DictReader(open(f'{proj}/{tag}.junctions.tsv'), delimiter='\t') if (plat, j['read_id']) in inc_ids]
        for t in ('INV1', 'CIRC'):
            for role in ('internal', 'boundary'):
                S = [int(j['structural_gap']) for j in J if j['type'] == t and j['role'] == role]
                if not S: continue
                c = collections.Counter(S)
                exact = sum(v for k, v in c.items() if abs(k) <= 2)
                o.write(f'{plat}\tjunction {t} ({role}) n\t{len(S)}\n')
                o.write(f'{plat}\tjunction {t} ({role}) structural gap, top values (bp:count)\t'
                        f'{", ".join(f"{k}:{v}" for k, v in c.most_common(5))}\n')
                o.write(f'{plat}\tjunction {t} ({role}) within +-2 bp of seamless\t{100 * exact / len(S):.1f}%\n')
        inv = collections.Counter((j['left_exit_c2'], j['right_entry_c2'], j['read_gap']) for j in J if j['type'] == 'INV1')
        o.write(f"{plat}\tINV1 breakpoint (left_exit,right_entry,read_gap) top\t"
                f"{'; '.join(f'{k}:{v}' for k, v in inv.most_common(4))}\n")
print('done:', len(rows), 'reads')
