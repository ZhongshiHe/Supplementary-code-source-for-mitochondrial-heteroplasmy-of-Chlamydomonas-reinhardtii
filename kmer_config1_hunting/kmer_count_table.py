"""Every k-mer count of the census as one matrix (Excel), and the copies per unit of sets I-IX (tab-separated text).

Usage: python3 -I kmer_count_table.py DATASETS.tsv WORK_DIR OUT.xlsx OUT_copies_per_unit.tsv
  DATASETS.tsv  strain, reads (label), dataset; one line per dataset, in the order of the table columns. The first
                strain is the reference for the lowercase letters (CC-5325, whose assembled unit is c2).
  WORK_DIR      folder with one subfolder per dataset holding the outputs of junction_census.py
                (<dataset>_census_kmers.tsv, _census_sites.tsv), census_controls.py (<dataset>_census_controls_kmers.tsv,
                _census_controls_sites.tsv) and, for HiFi datasets, census_v2_set_IX.py (<dataset>_set_IX_kmers.tsv,
                _set_IX_sites.tsv)
Needs openpyxl.

Excel sheet. Columns: k-mer set, k-mer, the count in each dataset, then the k-mer sequence searched in each dataset
(each strain's k-mers are built from its own sequence; the first strain in capitals, in the others the bases that differ
from it in lowercase). Rows: sets I-VIII (one row per 31-mer, then the median), set IX (one 180-mer), the 31-mer
single-copy reference (11 sites x 16 k-mers, then the median of all 176) and the 180-mer single-copy reference
(11 180-mers, then their median). The rows with the numbers behind the copies per unit (the medians and the set IX count)
are filled with one light colour. A k-mer a strain does not use is marked '-'; a 180-mer in a dataset of short reads
'n.a.'.
Copies per unit = median count of the set's 31-mers / median count of the 176 single-copy 31-mers; set IX: count of the
180-mer / median count of the 11 single-copy 180-mers.

Checks (the script stops without writing if one fails): every median, k-mer number and reference equals the census
tables; a strain's k-mer n has the same length as the first strain's k-mer n and differs from it at no more than
20% of its bases (SNPs; a k-mer shifted along the sequence would differ at about 75%).
"""
import collections
import csv
import os
import statistics
import sys

from openpyxl import Workbook
from openpyxl.styles import PatternFill

DATASETS, WORK, OUT_XLSX, OUT_TSV = sys.argv[1:5]
FILL = PatternFill('solid', fgColor='FFF2CC')
SETS = [('I', 'J1_config1_turn'), ('II', 'J2_c2_86_to_piece'), ('III', 'present_piece_71_72'),
        ('IV', 'J3_piece_to_c2_532'), ('V', 'J4_end_to_start'), ('VI', 'present_c2_4126_4127'),
        ('VII', 'neg_1_c1copy142_to_rc532'), ('VIII', 'neg_2_c1copy86_to_rc4126')]
PLACES = [4500, 5500, 6500, 7500, 8500, 9500, 10500, 11500, 12500, 13500, 14500]
NA = 'n.a.'
NOT_USED = '–'
MAX_SNP_SHARE = 0.2


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def num(x):
    """Whole numbers as int, others as float (a median of an even number of counts can end in .5)."""
    return int(x) if float(x) == int(float(x)) else float(x)


DATA = [(r['strain'], r['reads'], r['dataset']) for r in rows(DATASETS)]
STRAINS = [d[0] for d in DATA]


def path(ds, suffix):
    return os.path.join(WORK, ds, ds + suffix)


# ---- per-k-mer counts and the census tables ----
kmers = collections.defaultdict(dict)       # site -> strain -> [(sequence, count), ...] in k-mer order
site_rows, ix_rows = {}, {}
for strain, _, ds in DATA:
    for f in ('_census_kmers.tsv', '_census_controls_kmers.tsv'):
        for r in rows(path(ds, f)):
            if f == '_census_controls_kmers.tsv' and r['site'].startswith('single_copy'):
                continue      # the same k-mers as in the main file
            kmers[r['site']].setdefault(strain, []).append((r['kmer'], int(r['count'])))
    for f in ('_census_sites.tsv', '_census_controls_sites.tsv'):
        for r in rows(path(ds, f)):
            site_rows.setdefault((ds, r['site']), r)
    if os.path.exists(path(ds, '_set_IX_kmers.tsv')):
        for r in rows(path(ds, '_set_IX_kmers.tsv')):
            kmers['180:' + r['site']][strain] = [(r['kmer'], int(r['count']))]
        for r in rows(path(ds, '_set_IX_sites.tsv')):
            ix_rows[(ds, r['site'])] = r
problems = []


def sequences(site, n):
    """K-mer n as searched in each dataset; bases that differ from the first strain's k-mer in lowercase."""
    seq = {s: kmers[site][s][n - 1][0] for s in STRAINS if len(kmers[site].get(s, [])) >= n}
    ref = seq.get(STRAINS[0])
    out = []
    for s in STRAINS:
        if s not in seq:
            out.append(NA if site.startswith('180:') else NOT_USED)
            continue
        if ref is not None:
            if len(seq[s]) != len(ref) or sum(a != b for a, b in zip(ref, seq[s])) > MAX_SNP_SHARE * len(ref):
                problems.append(f'{site} k-mer {n}: {s} differs from {STRAINS[0]} at more than 20% of its bases')
            out.append(''.join(b.lower() if b != a else b for a, b in zip(ref, seq[s])))
        else:
            out.append(seq[s])
    return out


def matrix_rows(set_name, site, label=None):
    n_max = max(len(v) for v in kmers[site].values())
    out = []
    for n in range(1, n_max + 1):
        counts = [kmers[site][s][n - 1][1] if len(kmers[site].get(s, [])) >= n else NOT_USED for s in STRAINS]
        out.append(([label or set_name, n] + counts + sequences(site, n), False))
    return out


table = []
medians31 = {}
for set_name, site in SETS:
    table += matrix_rows(set_name, site)
    meds = []
    for strain, _, ds in DATA:
        cs = [c for _, c in kmers[site][strain]]
        m = statistics.median(cs)
        t = site_rows[(ds, site)]
        if float(t['median_kmer_count']) != m or int(t['n_kmers']) != len(cs):
            problems.append(f'{strain} {set_name}: median or k-mer number differs from the census table')
        meds.append(num(m))
    medians31[set_name] = meds
    table.append(([set_name, 'Median'] + meds + [None] * len(STRAINS), True))

ix_site = '180:IX_config2_join'
ix = [kmers[ix_site][s][0][1] if s in kmers[ix_site] else NA for s in STRAINS]
table.append((['IX', '180-mer'] + ix + sequences(ix_site, 1), True))

ref31 = []
for p in PLACES:
    table += matrix_rows('Reference', f'single_copy_c2_{p}', label=f'Reference, site {p:,}')
for strain, _, ds in DATA:
    pooled = [c for p in PLACES for _, c in kmers[f'single_copy_c2_{p}'][strain]]
    m = statistics.median(pooled)
    if len(pooled) != 176 or float(site_rows[(ds, 'J1_config1_turn')]['single_copy_median_kmer_count']) != m:
        problems.append(f'{strain}: 31-mer reference differs from the census table')
    ref31.append(num(m))
table.append((['Reference', 'Median (176 k-mers)'] + ref31 + [None] * len(STRAINS), True))

ref180 = []
for p in PLACES:
    site = f'180:single_copy_{p}'
    counts = [kmers[site][s][0][1] if s in kmers[site] else NA for s in STRAINS]
    table.append(([f'Reference (180-mer), site {p:,}', '180-mer'] + counts + sequences(site, 1), False))
for strain, _, ds in DATA:
    if strain not in kmers[ix_site]:
        ref180.append(NA)
        continue
    m = statistics.median(kmers[f'180:single_copy_{p}'][strain][0][1] for p in PLACES)
    if float(ix_rows[(ds, 'IX_config2_join')]['single_copy_median_kmer_count']) != m:
        problems.append(f'{strain}: 180-mer reference differs from the set IX table')
    ref180.append(num(m))
table.append((['Reference (180-mer)', 'Median (11 180-mers)'] + ref180 + [None] * len(STRAINS), True))

if problems:
    sys.exit('Stopped; these differ:\n' + '\n'.join(problems))

# ---- copies per unit ----
with open(OUT_TSV, 'w') as out:
    out.write('strain\treads\tdataset\t' + '\t'.join(s for s, _ in SETS) + '\tIX\n')
    for i, (strain, reads, ds) in enumerate(DATA):
        vals = [f'{medians31[s][i] / ref31[i]:.4f}' for s, _ in SETS]
        vals.append(NA if ix[i] == NA else f'{ix[i] / ref180[i]:.4f}')
        out.write(f'{strain}\t{reads}\t{ds}\t' + '\t'.join(vals) + '\n')

# ---- one sheet ----
wb = Workbook()
ws = wb.active
ws.title = 'K-mer counts'
ws.append(['K-mer set', 'K-mer'] + STRAINS + [f'K-mer sequence, {s}' for s in STRAINS])
ws.append(['', 'Reads'] + [d[1] for d in DATA] * 2)
for values, used in table:
    ws.append(values)
    if used:
        for cell in ws[ws.max_row][:2 + len(STRAINS)]:
            cell.fill = FILL
ws.append([])
for note in [
    'Counts: exact copies of each k-mer in the strain\'s mitochondrial reads (whole reads, both strands). Sets I-VIII '
    'and the reference: 31-mers; set IX and the 180-mer reference: one 180-mer per row.',
    'Coloured rows: copies per unit = coloured set value / coloured reference median of the same k (31-mers for sets '
    'I-VIII, 180-mers for set IX).',
    'Reference: 11 single-copy sites in the core (4,500, 5,500 ... 14,500), present once per unit in every form; '
    '16 31-mers per site (176 in all) or one 180-mer per site (positions site - 19 to site + 160).',
    'K-mers: every 31-mer that crosses the site with at least 8 bases on each side; at a junction, bases that both '
    'sides share do not count towards these 8.',
    '–: k-mer not used in this strain. Its own sequence lengthens the bases shared by the two sides of the junction, '
    'so the k-mer has fewer than 8 junction-specific bases on one side.',
    'n.a.: a 180-mer, which is counted in long reads only.',
    'K-mer sequences: each strain was searched with k-mers built from its own sequence (at each reference position, '
    'the base carried by at least 60% of at least 10 of its reads; otherwise the reference base). Lowercase: bases '
    f'that differ from {STRAINS[0]}.',
]:
    ws.append([note])
ws.freeze_panes = 'C3'
ws.column_dimensions['A'].width = 28
ws.column_dimensions['B'].width = 20
wb.save(OUT_XLSX)
print(f'{OUT_XLSX}: {len(table)} rows; every median and reference matches the census tables. {OUT_TSV} written.')
