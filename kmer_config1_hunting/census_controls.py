"""Two designed negative controls for the k-mer census, counted exactly as in junction_census.py.

The two fold-back junctions with their parts swapped; both parts of each exist in every strain, but no form joins them
(positions of the 15,029-bp unit, c2, the same in configuration 1):
  neg_1  c2 142 | reverse complement of c2 532   (configuration 1 left-end copy, c2 1-142, joined to the
                                                  NC_001638.1 inverted repeat, reverse complement of c2 532 -> 1)
  neg_2  c2 86 | reverse complement of c2 4,126  (NC_001638.1 left-end copy, c2 1-86, joined to the
                                                  configuration 1 inverted repeat, reverse complement of c2 4,126 -> 1)
The 11 single-copy core sites are counted again in the same run, as the denominator.
Usage: python3 -I census_controls.py REF.fa CONSENSUS.fa LABEL OUT_PREFIX READS [READS ...]   (as junction_census.py)
Writes OUT_PREFIX_census_controls_sites.tsv and OUT_PREFIX_census_controls_kmers.tsv.
"""
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import junction_census as jc

SITES = [
    ('neg_1_c1copy142_to_rc532', 'background', ('c2', 142, '+'), ('c2', 532, '-'),
     'c2 142 | reverse complement of c2 532 (no form)'),
    ('neg_2_c1copy86_to_rc4126', 'background', ('c2', 86, '+'), ('c2', 4126, '-'),
     'c2 86 | reverse complement of c2 4,126 (no form)'),
] + [(f'single_copy_c2_{p}', 'single_copy', ('c2', p, '+'), ('c2', p + 1, '+'), f'c2 {p:,} | {p + 1:,}')
     for p in range(4500, 14501, 1000)]


def main():
    ref_path, cons_path, label, prefix = sys.argv[1:5]
    read_paths = sys.argv[5:]
    ref = jc.read_fasta(ref_path)
    st = jc.Strain(ref, jc.read_fasta(cons_path))
    own_c2 = st.seg('c2', 1, len(ref['c2']), '+')
    own_piece = st.seg('NCpiece', 1, len(ref['NCpiece']), '+')
    refcat = own_c2 + '|' + own_piece
    forbid = set()
    for s in (ref['c2'], jc.rc(ref['c2']), ref['NCpiece'], jc.rc(ref['NCpiece']), own_c2, jc.rc(own_c2), own_piece,
              jc.rc(own_piece)):
        for i in range(len(s) - jc.K + 1):
            forbid.add(s[i:i + jc.K])
    sites, index = [], {}
    for name, kind, left, right, desc in SITES:
        st.fallback = 0
        kms, micro = jc.kmers_for_site(st, kind, left, right, forbid, refcat)
        sites.append({'name': name, 'kind': kind, 'desc': desc, 'kmers': kms, 'micro': micro, 'fallback': st.fallback,
                      'counts': [0] * len(kms), 'reads_any': 0})
        for ki, k in enumerate(kms):
            index.setdefault(k, []).append((len(sites) - 1, ki))
            index.setdefault(jc.rc(k), []).append((len(sites) - 1, ki))
    n_reads = 0
    get = index.get
    for seq in jc.reads(read_paths):
        n_reads += 1
        seen = set()
        for i in range(len(seq) - jc.K + 1):
            h = get(seq[i:i + jc.K])
            if h:
                for si, ki in h:
                    sites[si]['counts'][ki] += 1
                    seen.add(si)
        for si in seen:
            sites[si]['reads_any'] += 1
    sc_median = statistics.median([c for s in sites if s['kind'] == 'single_copy' for c in s['counts']])
    with open(prefix + '_census_controls_sites.tsv', 'w') as out:
        out.write('dataset\tsite\tsite_type\tdescription\treads_searched\tn_kmers\tmicrohomology_bp\tref_fallback_bases\t'
                  'median_kmer_count\tmax_kmer_count\treads_with_any_kmer\tsingle_copy_median_kmer_count\tper_unit_copy\n')
        for s in sites:
            c = s['counts']
            med = statistics.median(c) if c else 0
            out.write(f"{label}\t{s['name']}\t{s['kind']}\t{s['desc']}\t{n_reads}\t{len(c)}\t{s['micro']}\t{s['fallback']}\t"
                      f"{med:g}\t{max(c) if c else 0}\t{s['reads_any']}\t{sc_median:g}\t{med / sc_median:.4f}\n")
    with open(prefix + '_census_controls_kmers.tsv', 'w') as out:
        out.write('dataset\tsite\tkmer_number\tkmer\tcount\n')
        for s in sites:
            for ki, k in enumerate(s['kmers']):
                out.write(f"{label}\t{s['name']}\t{ki + 1}\t{k}\t{s['counts'][ki]}\n")


if __name__ == '__main__':
    main()
