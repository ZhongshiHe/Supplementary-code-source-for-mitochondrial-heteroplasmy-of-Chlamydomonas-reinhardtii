#!/usr/bin/env python3
"""
build_supplementary_xlsx.py -- Dataset S1 as plain tables: abbreviation, S1 read accounting, S2 read classes and
organizations, S3 every read (sorted by class), S4 complete molecules, S5 circle test reads.

usage: build_supplementary_xlsx.py <03.native_structure dir> <out.xlsx>
"""
import csv, sys, collections
from openpyxl import Workbook
from openpyxl.utils import get_column_letter

base, outp = sys.argv[1], sys.argv[2]
U = 15029

R = list(csv.DictReader(open(f'{base}/02.results/native_structure_per_read.tsv'), delimiter='\t'))
CLASSES = [('A', 'config1 monomer (complete molecule)', 'the whole 19.2-kb config1 molecule in one read: native end at both read ends'),
           ('B', 'config1 + config2 concatemer (complete molecule)', 'config1 plus one or two config2 units (34.2 or 49.2 kb), native end at both read ends'),
           ('C', 'config1 + config2 concatemer (partial read)', 'config1 joined to at least one config2 unit; at least one read end is a break'),
           ('D', 'config1 only (partial read)', 'the config1 inversion with no neighbouring unit reached: monomer or concatemer'),
           ('D2', 'config1 + unresolved adjacent unit', 'config1 joined to a neighbouring unit whose type the read cannot tell'),
           ('E', 'config2 head-to-tail units', 'a config2 unit joined head-to-tail to the next unit; no config1 inversion in the read'),
           ('F', 'shared sequence only (not distinguishable)', 'only sequence present in both config1 and config2')]
CORDER = {c[0]: i for i, c in enumerate(CLASSES)}
NAME = {c[0]: c[1] for c in CLASSES}
STATUS = {'included': 'included',
          'excluded:duplicate_of_duplex_read': 'excluded: duplicate of a duplex read',
          'excluded:mostly_non_mito(aligned<0.9)': 'excluded: < 90% mitochondrial',
          'excluded:artifact_junction(foldback/hairpin)': 'excluded: fold-back read',
          'excluded:novel_or_noisy_junction': 'excluded: unexplained join'}
SORDER = {k: i for i, k in enumerate(STATUS)}
PLAT = {'HiFi': 'HiFi', 'ONT': 'Nanopore'}
RTYPE = {'HiFi': 'HiFi', 'ONT_simplex': 'simplex', 'ONT_duplex': 'duplex', 'ONT_simplex_parent_of_duplex': 'simplex (strand of a duplex read)'}
TORDER = {k: i for i, k in enumerate(RTYPE)}
SHOWN = {'as_read': 'as sequenced', 'reverse_complement': 'reverse complement'}
cls = lambda r: r['structure_class'].split('.')[0] if r['quant_status'] == 'included' else '-'
inc = [r for r in R if r['quant_status'] == 'included']
pct = lambda n, d: round(100 * n / d, 2)

# check: class counts are those of the pipeline summary (02.results/summary_by_class.tsv)
ref = {(r['platform'], r['category'].split('.')[0]): int(r['n_reads'])
       for r in csv.DictReader(open(f'{base}/02.results/summary_by_class.tsv'), delimiter='\t') if r['category'].split('.')[0] in CORDER}
got = collections.Counter((r['platform'], cls(r)) for r in inc)
assert got == collections.Counter(ref), 'class counts differ from 02.results'


def sheet(wb, name, header, rows, widths):
    ws = wb.create_sheet(name)
    ws.append(header)
    for row in rows: ws.append(row)
    for j, w in enumerate(widths, 1): ws.column_dimensions[get_column_letter(j)].width = w


# ---------------------------------------------------------------- S1 read accounting
tot = {p: sum(r['platform'] == p for r in R) for p in PLAT}
s1 = [['mitochondrial reads (all rows of S3)', tot['HiFi'], 100, tot['ONT'], 100]]
for code, lab in list(STATUS.items())[1:] + [('included', 'included')]:
    n = {p: sum(r['platform'] == p and r['quant_status'] == code for r in R) for p in PLAT}
    s1.append([lab, n['HiFi'], pct(n['HiFi'], tot['HiFi']), n['ONT'], pct(n['ONT'], tot['ONT'])])
for t in ('ONT_simplex', 'ONT_duplex'):
    n = sum(r['read_type'] == t for r in inc)
    s1.append([f'included: Nanopore {RTYPE[t]}', '-', '-', n, pct(n, tot['ONT'])])

# ---------------------------------------------------------------- S2 classes and organizations
SETS = [('HiFi', lambda r: r['platform'] == 'HiFi'), ('simplex', lambda r: r['read_type'] == 'ONT_simplex'),
        ('duplex', lambda r: r['read_type'] == 'ONT_duplex'), ('Nanopore', lambda r: r['platform'] == 'ONT')]
NSET = {s: sum(f(r) for r in inc) for s, f in SETS}
s2, ORG_ORDER = [], {}
for c, name, _ in CLASSES:
    X = [r for r in inc if cls(r) == c]
    n = {s: sum(f(r) for r in X) for s, f in SETS}
    s2.append([c, name, 'all', n['HiFi'], pct(n['HiFi'], NSET['HiFi']), n['simplex'], n['duplex'], n['Nanopore'], pct(n['Nanopore'], NSET['Nanopore'])])
    per = collections.defaultdict(collections.Counter)
    for r in X:
        for s, f in SETS:
            if f(r): per[r['organization_with_termini']][s] += 1
    for i, (o, k) in enumerate(sorted(per.items(), key=lambda x: (-x[1]['HiFi'] - x[1]['Nanopore'], x[0]))):
        ORG_ORDER[(c, o)] = i
        s2.append([c, name, o, k['HiFi'], pct(k['HiFi'], NSET['HiFi']), k['simplex'], k['duplex'], k['Nanopore'], pct(k['Nanopore'], NSET['Nanopore'])])
s2.append(['total', 'all included reads', 'all', NSET['HiFi'], 100, NSET['simplex'], NSET['duplex'], NSET['Nanopore'], 100])

# ---------------------------------------------------------------- S3 every read
def k3(r):
    c = cls(r)
    return (CORDER.get(c, 99), SORDER[r['quant_status']], TORDER[r['read_type']], ORG_ORDER.get((c, r['organization_with_termini']), 999),
            r['organization_with_termini'], -int(r['read_length']), r['read_id'])
s3 = [[cls(r), PLAT[r['platform']], RTYPE[r['read_type']], r['read_id'], int(r['read_length']), r['organization_with_termini'],
       r['organization_detail'], SHOWN[r['orientation_shown']], r['start_at_terminus'], r['end_at_terminus'], int(r['n_units']),
       int(r['n_full_units']), r['boundary_junctions'], float(r['aligned_frac']), STATUS[r['quant_status']]] for r in sorted(R, key=k3)]

# ---------------------------------------------------------------- S4 reads behind each structure
byid = {(r['platform'], r['read_id']): r for r in R}
row = lambda r: [PLAT[r['platform']], RTYPE[r['read_type']], r['read_id'], int(r['read_length']), cls(r), r['organization_with_termini'],
                 r['organization_detail'], SHOWN[r['orientation_shown']]]
n4 = collections.Counter()
EV = {1: 'config1 monomer (19.2 kb)', 2: 'config1 + one config2 unit (34.2 kb)', 3: 'config1 + two config2 units (49.2 kb)'}
s4 = []
for r in sorted(inc, key=lambda r: (int(r['n_units']), r['platform'] != 'HiFi', TORDER[r['read_type']], r['organization_with_termini'], -int(r['read_length']))):
    if cls(r) in ('A', 'B'):
        s4.append([EV[int(r['n_units'])]] + row(r)); n4[(EV[int(r['n_units'])], r['platform'])] += 1
# S5: start and end on the unit are given for the read as shown (the orientation of the Coordinates column)
s5 = []
circ = list(csv.DictReader(open(f'{base}/04.followup/circle_test_reads.tsv'), delimiter='\t'))
for grp, keep in (('one unit long', lambda d: -20 <= d < 20), ('comparison read', lambda d: -520 <= d < -20 or 20 <= d < 520)):
    for c in sorted(circ, key=lambda c: (c['platform'] != 'HiFi', int(c['span_in_unit_coords']), c['read_id'])):
        if c['n_wraps'] == '1' and keep(int(c['span_in_unit_coords']) - U):
            r = byid[(c['platform'], c['read_id'])]
            a, b = int(c['c2_start']), int(c['c2_end'])
            if r['orientation_shown'] == 'reverse_complement': a, b = b, a
            assert U + b - a + 1 == int(c['span_in_unit_coords'])
            s5.append([grp] + row(r) + [a, b, int(c['span_in_unit_coords'])]); n4[(grp, r['platform'])] += 1
# check: same numbers as scripts/circle_test.py (04.followup/circle_test_peak.tsv)
EXP = {}
for p in csv.DictReader(open(f'{base}/04.followup/circle_test_peak.tsv'), delimiter='\t'):
    if p['subset'] == 'all':
        assert n4[('one unit long', p['platform'])] == int(p['observed(span 15009-15048)'])
        assert abs(n4[('comparison read', p['platform'])] * 40 / 1000 - float(p['expected_from_flanks'])) < 0.06
        EXP[p['platform']] = p['expected_from_flanks']

# ---------------------------------------------------------------- README
wb = Workbook(); ws = wb.active; ws.title = 'Abbreviation'
n = lambda ev, p: f'{n4[(ev, p)]:,}'
lines = [
    ['Dataset S1. Every mitochondrial read of Chlamydomonas reinhardtii CC-5325 (PacBio HiFi and Oxford Nanopore) and its structure'],
    ['Code: [GitHub URL]. Reads: SRA [ACCESSION]. Assemblies: config1 [ACCESSION], config2 [ACCESSION].'],
    [],
    ['Table', 'Content'],
    ['S1_read_accounting', 'Reads included in and excluded from the classification. Excluded: Nanopore simplex reads that are one strand of a duplex read '
     '(the duplex read is kept); reads < 90% mitochondrial; fold-back reads (the read turns and copies the same molecule back: a library artifact); '
     'reads with an unexplained join (mostly Nanopore noise). % = share of the mitochondrial reads of each platform.'],
    ['S2_classes', 'Read classes A-F (Fig. 1A) and every organization inside each class. Rows "all" are class totals. % = share of the included reads of each platform.'],
    ['S3_per_read', 'One row per mitochondrial read, sorted by class (then excluded reads). To check a read: reverse-complement it if "shown as" is '
     '"reverse complement", then align it to config1 and config2 (e.g. blastn); each unit should align at the stated coordinates, in the stated order.'],
    ['S4_complete_molecules', f'Reads that contain a whole molecule, native end to native end (classes A and B; Fig. 1B): config1 monomers '
     f'({n(EV[1], "HiFi")} HiFi, {n(EV[1], "ONT")} Nanopore) and config1 + config2 concatemers ({n(EV[2], "ONT")} with one and '
     f'{n(EV[3], "ONT")} with two config2 units, all Nanopore).'],
    ['S5_circle_test', f'A 15,029-bp circle broken once gives a linear piece exactly one unit long that starts and ends at the same, random, position. '
     f'Reads used: one head-to-tail join, no inversion, no native end, both read ends aligned. "one unit long" = reads covering 15,029 +- 20 bp '
     f'of the unit ({n("one unit long", "HiFi")} HiFi, {n("one unit long", "ONT")} Nanopore); "comparison read" = reads covering 21-520 bp less '
     f'or more ({n("comparison read", "HiFi")} HiFi, {n("comparison read", "ONT")} Nanopore). Without circles, the 40-bp one-unit window would '
     f'hold comparison reads x 40 / 1,000 = {EXP["HiFi"]} HiFi and {EXP["ONT"]} Nanopore reads. Start and end on the unit are for the read as shown.'],
    [],
    ['Abbreviation', 'Meaning'],
    ['config1', '19,289-bp assembly: one 15,029-bp unit, the first 142 bp of the next unit, then the first 4,126 bp inverted (a linear molecule with 4.1-kb terminal inverted repeats)'],
    ['config2', 'a 15,029-bp unit joined head-to-tail to the next unit (no inversion)'],
    ['config1/2', 'a unit whose type the read cannot tell (the read stops before the point where config1 turns and config2 runs straight on)'],
    ['c1 x, c2 x', 'position x on config1, on config2'],
    ['TERMINUS', 'native end of the molecule (reads end at c2 43; c2 1-40 is the 40-nt 3\' overhang, removed by end repair during library preparation)'],
    ['(+), (-)', 'direction relative to config1 (reads are shown so that config1 points +)'],
    ['x2', 'two units in a row'],
    ['|full', 'the whole unit is in the read'],
    ['|weak', 'less than 300 bp of read on one side of the deciding join: counted as config1/2'],
    ['-[0 bp, head-to-tail c2:15029|1]-', 'join between two units; gap (extra read bases) or overlap (shared bases) in bp; joins within 2 bp are written 0 bp'],
    ['CIRC', 'head-to-tail join: the last base of a unit (c2 15,029) followed by the first base of the next (c2 1)'],
    ['INV1, CIRC_INV1', 'the config1 inversion (CIRC_INV1: the 142-bp piece before it was not aligned)'],
    ['TERM, FOLD, OTHER', 'fold-back at a native end, fold-back elsewhere, unexplained join (reads excluded)'],
] + [[f'class {c}', f'{name}: {d}'] for c, name, d in CLASSES] + [
    [],
    ['Column (S3-S5)', 'Meaning'],
    ['Class', 'read class A-F; "-" for excluded reads'],
    ['Organization', 'units in order along the molecule, with TERMINUS at a native end'],
    ['Coordinates', 'each unit with the part of config1 (c1) or config2 (c2) it covers (high-low for (-) units) and the joins between units'],
    ['Shown as', '"reverse complement" if the read was flipped so that config1 points +; organization, coordinates and native-end columns refer to the read as shown'],
    ['Native end at read start / end', 'yes if that end of the read (as shown) is a native end'],
    ['Units / whole units', 'units in the read / units covered from end to end'],
    ['Joins between units', 'join codes and their number, e.g. CIRC:2 (joins inside config1 are not listed)'],
    ['Aligned fraction', 'fraction of the read that aligns to the mitogenome'],
    ['Status', 'included, or the reason for exclusion (S1)'],
    ['Start / end on unit (c2)', 'S5: config2 position of the first and last aligned base of the read (as shown)'],
    ['Length on unit (bp)', 'S5: length of unit covered by the read: 15,029 (one full turn through the head-to-tail join) + end - start + 1'],
]
for l in lines: ws.append(l)
ws.column_dimensions['A'].width = 34; ws.column_dimensions['B'].width = 150

sheet(wb, 'S1_read_accounting', ['Reads', 'HiFi', 'HiFi (%)', 'Nanopore', 'Nanopore (%)'], s1, [60, 10, 10, 10, 13])
sheet(wb, 'S2_classes', ['Class', 'Class name', 'Organization', 'HiFi', 'HiFi (%)', 'Nanopore simplex', 'Nanopore duplex', 'Nanopore', 'Nanopore (%)'],
      s2, [7, 46, 52, 8, 9, 16, 16, 10, 13])
sheet(wb, 'S3_per_read', ['Class', 'Platform', 'Read type', 'Read ID', 'Read length (bp)', 'Organization', 'Coordinates', 'Shown as',
                          'Native end at read start', 'Native end at read end', 'Units', 'Whole units', 'Joins between units', 'Aligned fraction', 'Status'],
      s3, [7, 10, 16, 44, 16, 42, 90, 18, 22, 21, 7, 12, 19, 15, 34])
sheet(wb, 'S4_complete_molecules', ['Molecule', 'Platform', 'Read type', 'Read ID', 'Read length (bp)', 'Class', 'Organization', 'Coordinates', 'Shown as'],
      s4, [36, 10, 16, 44, 16, 7, 50, 90, 18])
sheet(wb, 'S5_circle_test', ['Group', 'Platform', 'Read type', 'Read ID', 'Read length (bp)', 'Class', 'Organization', 'Coordinates', 'Shown as',
                             'Start on unit (c2)', 'End on unit (c2)', 'Length on unit (bp)'],
      s5, [16, 10, 16, 44, 16, 7, 26, 90, 18, 17, 16, 18])
wb.save(outp)
print('wrote', outp, '| rows: S1', len(s1), 'S2', len(s2), 'S3', len(s3), 'S4', len(s4), 'S5', len(s5))
