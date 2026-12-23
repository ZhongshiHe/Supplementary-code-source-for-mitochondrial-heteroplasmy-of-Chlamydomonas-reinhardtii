"""Write the sequences for the 180-mer count (set IX) of one strain (positions 1-based; config 1 1-15,029 =
config 2 1-15,029).

Usage: python build_core_end_sequences.py consensus_on_c2.fa c2_and_NCpiece.fa output_prefix [pos=SEQ ...]
  consensus_on_c2.fa  the strain's own consensus on the 15,029-bp unit (as for junction_census.py; N = no base called)
  c2_and_NCpiece.fa   the unit of CC-5325 (c2) and the 142-bp NC_001638.1 spacer (NCpiece)
  pos=SEQ             the strain's own form where its consensus has N (not needed for the four HiFi datasets)

Writes six files (census_v2_set_IX.py takes its 180-mers from them):
  <prefix>_c2.fa          the strain's unit (N filled from c2), for the 11 single-copy core sites
  <prefix>_config1.fa     1,000 bases before the core end + copy 1-142 + reverse complement of 4,118 -> 3,119
  <prefix>_NC.fa          1,000 bases before the core end + copy 1-86 + spacer 1-142 + reverse complement of 532 -> 1
  <prefix>_config2.fa     1,000 bases before the core end + 1-1,000 (the unit goes on: config 2, head to tail)
  <prefix>_artificial.fa  10 joins of two 1,000-base pieces of the unit that no form has (background); no piece
                          overlaps another, so no two of these sequences share bases
  <prefix>_single_copy.fa 11 180-mers of the strain: 20 bases up to unit position P, 160 after it (P = 4,500, 5,500 ... 14,500)
Insertions and deletions of the strain ('_X' or '+X' and '*' in the consensus) are kept: positions are those of the CC-5325 unit,
and every piece has the stated number of the strain's own bases.
In every core-end and artificial sequence the core end (or the artificial join) lies between bases 1,000 and 1,001.
The spacer is the strain's own consensus when it was called in full, otherwise the NC_001638.1 spacer.
"""
import sys


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.upper())
    return {k: ''.join(v) for k, v in seqs.items()}


def revcomp(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def per_position(seq):
    """One string per reference position: the strain's bases there ('' if deleted, 'N' if not called)."""
    out, i = [], 0
    while i < len(seq):
        if seq[i] in '+_':
            out[-1] += seq[i + 1]
            i += 2
            continue
        out.append('' if seq[i] == '*' else seq[i])
        i += 1
    return out


consensus = list(read_fasta(sys.argv[1]).items())
ref = read_fasta(sys.argv[2])
prefix = sys.argv[3]
c2 = ref['c2']
unit = [b if 'N' not in b else c2[i] for i, b in enumerate(per_position(consensus[0][1]))]
for item in sys.argv[4:]:
    pos, form = item.split('=')
    pos = int(pos)
    unit = unit[:pos - 1] + list(form) + unit[pos - 1 + len(form):]
assert len(unit) == 15029
own = ''.join(per_position(consensus[1][1])) if len(consensus) > 1 else ''
spacer = own if len(own) == 142 and 'N' not in own else ref['NCpiece']


def u(a, b):
    """Unit bases a..b."""
    return ''.join(unit[a - 1:b])


def upto(p, n):
    """The strain's n bases that end with position p."""
    return ''.join(unit[max(p - n - 50, 0):p])[-n:]


def onward(p, n):
    """The strain's n bases that start with position p."""
    return ''.join(unit[p - 1:p + n + 50])[:n]


assert len(u(1, 160)) == 160          # the offsets used in census_v2_set_IX.py need this
core_end = upto(15029, 1000)
pieces = [(5001, 6000), (6501, 7500), (8001, 9000), (9501, 10500), (11001, 12000), (12501, 13500)]
joins = [(0, 2), (1, 3), (2, 4), (3, 5), (0, 4), (1, 5), (2, 0), (3, 1), (4, 2), (5, 3)]
files = {
    'c2': {'c2': ''.join(unit)},
    'config1': {'config1': core_end + u(1, 142) + revcomp(u(3119, 4118))},
    'NC': {'NC': core_end + u(1, 86) + spacer + revcomp(u(1, 532))},
    'config2': {'config2': core_end + onward(1, 1000)},
    'artificial': {f'artificial{k}_{pieces[i][1]}_to_{pieces[j][0]}': upto(pieces[i][1], 1000) + onward(pieces[j][0], 1000)
                   for k, (i, j) in enumerate(joins, 1)},
    'single_copy': {f'single_copy_{p}': upto(p, 20) + onward(p + 1, 160) for p in range(4500, 15000, 1000)},
}
for group, seqs in files.items():
    with open(f'{prefix}_{group}.fa', 'w') as out:
        for name, seq in seqs.items():
            out.write(f'>{name}\n{seq}\n')
