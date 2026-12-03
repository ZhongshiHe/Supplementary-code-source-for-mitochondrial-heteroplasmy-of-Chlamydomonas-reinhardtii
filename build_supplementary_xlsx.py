#!/usr/bin/env python3
"""
build_supplementary_xlsx.py -- Dataset S1 as plain tables: README, S1 read accounting, S2 read classes and
organizations, S3 every read (sorted by class), S4 complete molecules, S5 circle test reads
(sheets Legends, Table S1-Table S5).

usage: build_supplementary_xlsx.py <03.native_structure dir> <out.xlsx>
"""
import csv, sys, collections
from openpyxl import Workbook
from openpyxl.utils import get_column_letter

base, outp = sys.argv[1], sys.argv[2]
U = 15029

R = list(csv.DictReader(open(f'{base}/02.results/native_structure_per_read.tsv'), delimiter='\t'))
CLASSES = [('A', 'config1 monomer (complete molecule)', 'Entire config1 molecule (19.2 kb) in one read, with a native end at both read ends'),
           ('B', 'config1 + config2 concatemer (complete molecule)', 'Config1 with one or two config2 units (34.2 or 49.2 kb) in one read, with a native end at both read ends'),
           ('C', 'config1 + config2 concatemer (partial read)', 'Config1 joined to at least one config2 unit; at least one read end is a break'),
           ('D', 'config1 only (partial read)', 'Config1 inversion without a neighbouring unit; monomer and concatemer are not distinguishable'),
           ('D2', 'config1 + unresolved adjacent unit', 'Config1 joined to a neighbouring unit of undetermined configuration'),
           ('E', 'config2 head-to-tail units', 'Config2 unit joined head-to-tail to the next unit, without a config1 inversion in the read'),
           ('F', 'shared sequence only (not distinguishable)', 'Only sequence shared by config1 and config2')]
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
s1 = [['mitochondrial reads (all rows of Table S3)', tot['HiFi'], 100, tot['ONT'], 100]]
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
wb = Workbook(); ws = wb.active; ws.title = 'Legends'
n = lambda ev, p: f'{n4[(ev, p)]:,}'
lines = [
    ['Dataset S1. Structure of individual mitochondrial reads of Chlamydomonas reinhardtii CC-5325 (PacBio HiFi and Oxford Nanopore).'],
    [],
    ['Table S1. Read accounting.', 'Mitochondrial reads included in and excluded from the classification. Percentages are of all mitochondrial reads of each platform.'],
    ['Table S2. Read classes and organizations.', 'Reads in each class (Fig. 1A) and in each organization within a class. Rows "all" give class totals. Percentages are of the included reads of each platform.'],
    ['Table S3. Organization of individual reads.', 'One row per mitochondrial read. Reads are shown in the orientation in which config1 is in the (+) direction ("Shown as").'],
    ['Table S4. Reads spanning complete molecules.', f'Reads spanning a complete molecule from native end to native end (classes A and B): config1 monomers ({n(EV[1], "HiFi")} HiFi, '
     f'{n(EV[1], "ONT")} Nanopore) and config1 + config2 concatemers with one ({n(EV[2], "ONT")}) or two ({n(EV[3], "ONT")}) config2 units.'],
    ['Table S5. Reads used in the circle test.', f'Reads with one head-to-tail junction, no inversion, no native end and both read ends aligned. '
     f'One-unit reads span 15,029 ± 20 bp of the unit ({n("one unit long", "HiFi")} HiFi, {n("one unit long", "ONT")} Nanopore); comparison reads span '
     f'21–520 bp less or more ({n("comparison read", "HiFi")} HiFi, {n("comparison read", "ONT")} Nanopore). Expected one-unit reads in the absence of '
     f'circles (comparison reads × 40/1,000): {EXP["HiFi"]} HiFi, {EXP["ONT"]} Nanopore.'],
    [],
    ['Abbreviation', 'Definition'],
    ['config1', '19,289-bp configuration: one 15,029-bp unit, the first 142 bp of the next unit and an inverted copy of the first 4,126 bp (terminal inverted repeats).'],
    ['config2', '15,029-bp unit joined head-to-tail to the next unit, without inversion.'],
    ['config1/2', 'Unit of undetermined configuration (read ends before c2 142 of the next unit).'],
    ['c1, c2', 'Position in config1 or config2.'],
    ['TERMINUS', 'Native molecule end (c2 43; c2 1–40 is the 40-nt 3\' overhang, removed by end repair).'],
    ['(+), (-)', 'Orientation relative to config1.'],
    ['x2', 'Two consecutive units.'],
    ['|full', 'Unit covered entirely.'],
    ['|weak', 'Unit with <300 bp on one side of the diagnostic junction; counted as config1/2.'],
    ['-[0 bp, head-to-tail c2:15029|1]-', 'Junction between units, with the gap (extra read bases) or overlap in bp; values within 2 bp are given as 0 bp.'],
    ['CIRC', 'Head-to-tail junction (c2 15,029 to c2 1).'],
    ['INV1, CIRC_INV1', 'Inversion junction of config1; CIRC_INV1, the same with the 142-bp segment unaligned.'],
    ['TERM, FOLD, OTHER', 'Fold-back junction at a native end or elsewhere, and unassigned junction (reads excluded).'],
] + [[f'Class {c}', f'{name[0].upper() + name[1:]}. {d}.'] for c, name, d in CLASSES] + [
    [],
    ['Column', 'Definition'],
    ['Class', 'Read class (A–F); "-", excluded read.'],
    ['Organization', 'Units in order along the read, with TERMINUS at a native end.'],
    ['Coordinates', 'Region of config1 (c1) or config2 (c2) covered by each unit, and the junctions between units.'],
    ['Shown as', 'Orientation used in Organization and Coordinates: as sequenced, or reverse complement.'],
    ['Native end at read start, at read end', 'Native end at the start or end of the read as shown.'],
    ['Units, whole units', 'Number of units in the read, and of units covered entirely.'],
    ['Joins between units', 'Junction types and their number.'],
    ['Aligned fraction', 'Fraction of the read aligned to the mitogenome.'],
    ['Status', 'Included, or reason for exclusion (Table S1).'],
    ['Start, end on unit (c2)', 'Table S5: config2 position of the first and last aligned base of the read as shown.'],
    ['Length on unit (bp)', 'Table S5: 15,029 + end - start + 1.'],
]
for l in lines: ws.append(l)
ws.column_dimensions['A'].width = 36; ws.column_dimensions['B'].width = 150

sheet(wb, 'Table S1', ['Reads', 'HiFi', 'HiFi (%)', 'Nanopore', 'Nanopore (%)'], s1, [60, 10, 10, 10, 13])
sheet(wb, 'Table S2', ['Class', 'Class name', 'Organization', 'HiFi', 'HiFi (%)', 'Nanopore simplex', 'Nanopore duplex', 'Nanopore', 'Nanopore (%)'],
      s2, [7, 46, 52, 8, 9, 16, 16, 10, 13])
sheet(wb, 'Table S3', ['Class', 'Platform', 'Read type', 'Read ID', 'Read length (bp)', 'Organization', 'Coordinates', 'Shown as',
                          'Native end at read start', 'Native end at read end', 'Units', 'Whole units', 'Joins between units', 'Aligned fraction', 'Status'],
      s3, [7, 10, 16, 44, 16, 42, 90, 18, 22, 21, 7, 12, 19, 15, 34])
sheet(wb, 'Table S4', ['Molecule', 'Platform', 'Read type', 'Read ID', 'Read length (bp)', 'Class', 'Organization', 'Coordinates', 'Shown as'],
      s4, [36, 10, 16, 44, 16, 7, 50, 90, 18])
sheet(wb, 'Table S5', ['Group', 'Platform', 'Read type', 'Read ID', 'Read length (bp)', 'Class', 'Organization', 'Coordinates', 'Shown as',
                             'Start on unit (c2)', 'End on unit (c2)', 'Length on unit (bp)'],
      s5, [16, 10, 16, 44, 16, 7, 26, 90, 18, 17, 16, 18])
wb.save(outp)
print('wrote', outp, '| rows: S1', len(s1), 'S2', len(s2), 'S3', len(s3), 'S4', len(s4), 'S5', len(s5))
