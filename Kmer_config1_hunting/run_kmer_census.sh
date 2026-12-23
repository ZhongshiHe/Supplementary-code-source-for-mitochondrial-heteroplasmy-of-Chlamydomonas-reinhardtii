# K-mer census of mitochondrial genome structures in 16 Chlamydomonas reinhardtii strains (one dataset each).
# Guide to every step, from whole-genome reads to the k-mer counts and the copies per unit of k-mer sets I-IX.
# Run the commands from this folder, step by step or as a whole (bash run_kmer_census.sh). See README.md for the
# inputs (reads/, reference/) and the programs needed (fastp, minimap2, samtools, seqkit, Python 3 with openpyxl, Jellyfish).
# Thread numbers (-t) change the speed only, not the results.

mkdir -p work/CC-5325_HiFi work/CC-5816_HiFi work/UL-1690_HiFi work/CC-400_HiFi work/CC-4533_Illumina work/CC-4603_Illumina work/CC-4425_Illumina work/CC-4051_Illumina work/CC-124_Illumina work/CC-125_Illumina work/CC-4532_Illumina work/CC-1690_Illumina work/CC-1952_Illumina work/CC-2342_Illumina work/CC-2343_Illumina work/CC-2936_Illumina results

# ==== Step 0. Reference sequences
# c2 = the 15,029-bp unit of CC-5325 (configuration 1 positions 1-15,029); NCpiece = the 142-bp spacer of
# NC_001638.1 (positions 15,085-15,226), which configuration 1 does not have.
seqkit subseq -r 1:15029 reference/config1.fa | seqkit replace -p '.+' -r 'c2' > reference/c2_and_NCpiece.fa
seqkit subseq -r 15085:15226 reference/NC_001638.1.fasta | seqkit replace -p '.+' -r 'NCpiece' >> reference/c2_and_NCpiece.fa
# Selection reference: configuration 1 of CC-5325 and NC_001638.1
cat reference/config1.fa reference/NC_001638.1.fasta > reference/mito_selection_ref.fa

# ==== Trimming (before step 1). All 12 Illumina datasets with the same settings: fastp 1.3.3, default settings and
# adapter detection for paired-end reads. Input: the SRA reads in reads/raw/ under their run names; output: the step 1
# inputs in reads/.
# In the SRA files of CC-4603 (SRR1797971), CC-4051 (SRR1797967) and CC-4425 (SRR1797954), R1 and R2 hold different
# numbers of reads, and towards the end read n of R1 is not the mate of read n of R2. fastp pairs reads by position, so
# these reads are first paired by name (seqkit pair; a read without its mate is left out). The paired files are
# removed after trimming.
mkdir -p results/fastp
seqkit pair -j 2 -1 reads/raw/SRR1797971_1.fastq.gz -2 reads/raw/SRR1797971_2.fastq.gz -O reads/paired
seqkit pair -j 2 -1 reads/raw/SRR1797954_1.fastq.gz -2 reads/raw/SRR1797954_2.fastq.gz -O reads/paired
seqkit pair -j 2 -1 reads/raw/SRR1797967_1.fastq.gz -2 reads/raw/SRR1797967_2.fastq.gz -O reads/paired
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR7890533_1.fastq.gz -I reads/raw/SRR7890533_2.fastq.gz -o reads/CC-4533_R1.fastq.gz -O reads/CC-4533_R2.fastq.gz -h results/fastp/CC-4533.html -j results/fastp/CC-4533.json
fastp -w 4 --detect_adapter_for_pe -i reads/paired/SRR1797971_1.fastq.gz -I reads/paired/SRR1797971_2.fastq.gz -o reads/CC-4603_R1.fastq.gz -O reads/CC-4603_R2.fastq.gz -h results/fastp/CC-4603.html -j results/fastp/CC-4603.json
fastp -w 4 --detect_adapter_for_pe -i reads/paired/SRR1797954_1.fastq.gz -I reads/paired/SRR1797954_2.fastq.gz -o reads/CC-4425_R1.fastq.gz -O reads/CC-4425_R2.fastq.gz -h results/fastp/CC-4425.html -j results/fastp/CC-4425.json
fastp -w 4 --detect_adapter_for_pe -i reads/paired/SRR1797967_1.fastq.gz -I reads/paired/SRR1797967_2.fastq.gz -o reads/CC-4051_R1.fastq.gz -O reads/CC-4051_R2.fastq.gz -h results/fastp/CC-4051.html -j results/fastp/CC-4051.json
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR1797946_1.fastq.gz -I reads/raw/SRR1797946_2.fastq.gz -o reads/CC-124_R1.fastq.gz -O reads/CC-124_R2.fastq.gz -h results/fastp/CC-124.html -j results/fastp/CC-124.json
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR1793656_1.fastq.gz -I reads/raw/SRR1793656_2.fastq.gz -o reads/CC-125_R1.fastq.gz -O reads/CC-125_R2.fastq.gz -h results/fastp/CC-125.html -j results/fastp/CC-125.json
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR21976013_1.fastq.gz -I reads/raw/SRR21976013_2.fastq.gz -o reads/CC-4532_R1.fastq.gz -O reads/CC-4532_R2.fastq.gz -h results/fastp/CC-4532.html -j results/fastp/CC-4532.json
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR1797963_1.fastq.gz -I reads/raw/SRR1797963_2.fastq.gz -o reads/CC-1690_R1.fastq.gz -O reads/CC-1690_R2.fastq.gz -h results/fastp/CC-1690.html -j results/fastp/CC-1690.json
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR1734613_1.fastq.gz -I reads/raw/SRR1734613_2.fastq.gz -o reads/CC-1952_R1.fastq.gz -O reads/CC-1952_R2.fastq.gz -h results/fastp/CC-1952.html -j results/fastp/CC-1952.json
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR1734599_1.fastq.gz -I reads/raw/SRR1734599_2.fastq.gz -o reads/CC-2342_R1.fastq.gz -O reads/CC-2342_R2.fastq.gz -h results/fastp/CC-2342.html -j results/fastp/CC-2342.json
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR1734601_1.fastq.gz -I reads/raw/SRR1734601_2.fastq.gz -o reads/CC-2343_R1.fastq.gz -O reads/CC-2343_R2.fastq.gz -h results/fastp/CC-2343.html -j results/fastp/CC-2343.json
fastp -w 4 --detect_adapter_for_pe -i reads/raw/SRR1734604_1.fastq.gz -I reads/raw/SRR1734604_2.fastq.gz -o reads/CC-2936_R1.fastq.gz -O reads/CC-2936_R2.fastq.gz -h results/fastp/CC-2936.html -j results/fastp/CC-2936.json
rm -r reads/paired

# ==== Step 1. Mitochondrial reads out of the whole-genome reads
# CC-5325 HiFi: reads aligned to configuration 1 (any aligned part)
minimap2 -t 4 -ax map-hifi reference/config1.fa reads/CC-5325_HiFi.fastq.gz | samtools view -b -F 4 - | samtools sort -o work/CC-5325_HiFi/CC-5325_HiFi_mito.bam -
samtools fastq work/CC-5325_HiFi/CC-5325_HiFi_mito.bam > work/CC-5325_HiFi/CC-5325_HiFi_mito.fastq
# Other HiFi datasets: reads with at least 1,000 bases aligned to configuration 1 or NC_001638.1
minimap2 -t 4 -x map-hifi --secondary=no reference/mito_selection_ref.fa reads/CC-5816_HiFi.fastq.gz > work/CC-5816_HiFi/CC-5816_HiFi_vs_mito.paf
python3 -I scripts/mito_read_table.py work/CC-5816_HiFi/CC-5816_HiFi_vs_mito.paf | awk -F'\t' 'NR>1 && $3>=1000{print $1}' > work/CC-5816_HiFi/CC-5816_HiFi_mito_ids.txt
seqkit grep -f work/CC-5816_HiFi/CC-5816_HiFi_mito_ids.txt reads/CC-5816_HiFi.fastq.gz > work/CC-5816_HiFi/CC-5816_HiFi_mito.fastq
minimap2 -t 4 -x map-hifi --secondary=no reference/mito_selection_ref.fa reads/UL-1690_HiFi.fastq.gz > work/UL-1690_HiFi/UL-1690_HiFi_vs_mito.paf
python3 -I scripts/mito_read_table.py work/UL-1690_HiFi/UL-1690_HiFi_vs_mito.paf | awk -F'\t' 'NR>1 && $3>=1000{print $1}' > work/UL-1690_HiFi/UL-1690_HiFi_mito_ids.txt
seqkit grep -f work/UL-1690_HiFi/UL-1690_HiFi_mito_ids.txt reads/UL-1690_HiFi.fastq.gz > work/UL-1690_HiFi/UL-1690_HiFi_mito.fastq
minimap2 -t 4 -x map-hifi --secondary=no reference/mito_selection_ref.fa reads/CC-400_HiFi.fastq.gz > work/CC-400_HiFi/CC-400_HiFi_vs_mito.paf
python3 -I scripts/mito_read_table.py work/CC-400_HiFi/CC-400_HiFi_vs_mito.paf | awk -F'\t' 'NR>1 && $3>=1000{print $1}' > work/CC-400_HiFi/CC-400_HiFi_mito_ids.txt
seqkit grep -f work/CC-400_HiFi/CC-400_HiFi_mito_ids.txt reads/CC-400_HiFi.fastq.gz > work/CC-400_HiFi/CC-400_HiFi_mito.fastq
# Illumina read pairs (all datasets but CC-4532): both mates of every pair with at least one mate aligned
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-4533_R1.fastq.gz reads/CC-4533_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-4533_Illumina/CC-4533_Illumina_mito_R1.fastq.gz -2 work/CC-4533_Illumina/CC-4533_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-4603_R1.fastq.gz reads/CC-4603_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-4603_Illumina/CC-4603_Illumina_mito_R1.fastq.gz -2 work/CC-4603_Illumina/CC-4603_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-4425_R1.fastq.gz reads/CC-4425_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-4425_Illumina/CC-4425_Illumina_mito_R1.fastq.gz -2 work/CC-4425_Illumina/CC-4425_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-4051_R1.fastq.gz reads/CC-4051_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-4051_Illumina/CC-4051_Illumina_mito_R1.fastq.gz -2 work/CC-4051_Illumina/CC-4051_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-124_R1.fastq.gz reads/CC-124_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-124_Illumina/CC-124_Illumina_mito_R1.fastq.gz -2 work/CC-124_Illumina/CC-124_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-125_R1.fastq.gz reads/CC-125_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-125_Illumina/CC-125_Illumina_mito_R1.fastq.gz -2 work/CC-125_Illumina/CC-125_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-1690_R1.fastq.gz reads/CC-1690_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-1690_Illumina/CC-1690_Illumina_mito_R1.fastq.gz -2 work/CC-1690_Illumina/CC-1690_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-1952_R1.fastq.gz reads/CC-1952_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-1952_Illumina/CC-1952_Illumina_mito_R1.fastq.gz -2 work/CC-1952_Illumina/CC-1952_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-2342_R1.fastq.gz reads/CC-2342_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-2342_Illumina/CC-2342_Illumina_mito_R1.fastq.gz -2 work/CC-2342_Illumina/CC-2342_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-2343_R1.fastq.gz reads/CC-2343_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-2343_Illumina/CC-2343_Illumina_mito_R1.fastq.gz -2 work/CC-2343_Illumina/CC-2343_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
minimap2 -t 4 -ax sr reference/mito_selection_ref.fa reads/CC-2936_R1.fastq.gz reads/CC-2936_R2.fastq.gz | samtools view -u -G 12 - | samtools collate -u -O - | samtools fastq -n -1 work/CC-2936_Illumina/CC-2936_Illumina_mito_R1.fastq.gz -2 work/CC-2936_Illumina/CC-2936_Illumina_mito_R2.fastq.gz -0 /dev/null -s /dev/null -
# Illumina read pairs (CC-4532): the same selection, through the names of the aligned reads
minimap2 -t 4 -x sr --secondary=no reference/mito_selection_ref.fa reads/CC-4532_R1.fastq.gz reads/CC-4532_R2.fastq.gz | cut -f1 | sed 's|/[12]$||' | awk '!seen[$1]++' > work/CC-4532_Illumina/CC-4532_Illumina_mito_ids.txt
seqkit grep -f work/CC-4532_Illumina/CC-4532_Illumina_mito_ids.txt reads/CC-4532_R1.fastq.gz -o work/CC-4532_Illumina/CC-4532_Illumina_mito_R1.fastq.gz
seqkit grep -f work/CC-4532_Illumina/CC-4532_Illumina_mito_ids.txt reads/CC-4532_R2.fastq.gz -o work/CC-4532_Illumina/CC-4532_Illumina_mito_R2.fastq.gz

# ==== Step 2. Each strain's own sequence on the reference (consensus of its mitochondrial reads)
# HiFi: the first 3,000 reads; Illumina: all reads. A base is called when at least 60% of at least 10 reads agree,
# otherwise N (the census then uses the reference base). -a: every position; deletions as '*', inserted bases after '_',
# so every reference position can be found again.
seqkit head -n 3000 work/CC-5325_HiFi/CC-5325_HiFi_mito.fastq | minimap2 -t 4 -ax map-hifi reference/c2_and_NCpiece.fa - 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-5325_HiFi/CC-5325_HiFi_consensus_on_c2.fa -
seqkit head -n 3000 work/CC-5816_HiFi/CC-5816_HiFi_mito.fastq | minimap2 -t 4 -ax map-hifi reference/c2_and_NCpiece.fa - 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-5816_HiFi/CC-5816_HiFi_consensus_on_c2.fa -
seqkit head -n 3000 work/UL-1690_HiFi/UL-1690_HiFi_mito.fastq | minimap2 -t 4 -ax map-hifi reference/c2_and_NCpiece.fa - 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/UL-1690_HiFi/UL-1690_HiFi_consensus_on_c2.fa -
seqkit head -n 3000 work/CC-400_HiFi/CC-400_HiFi_mito.fastq | minimap2 -t 4 -ax map-hifi reference/c2_and_NCpiece.fa - 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-400_HiFi/CC-400_HiFi_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-4533_Illumina/CC-4533_Illumina_mito_R1.fastq.gz work/CC-4533_Illumina/CC-4533_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-4533_Illumina/CC-4533_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-4603_Illumina/CC-4603_Illumina_mito_R1.fastq.gz work/CC-4603_Illumina/CC-4603_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-4603_Illumina/CC-4603_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-4425_Illumina/CC-4425_Illumina_mito_R1.fastq.gz work/CC-4425_Illumina/CC-4425_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-4425_Illumina/CC-4425_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-4051_Illumina/CC-4051_Illumina_mito_R1.fastq.gz work/CC-4051_Illumina/CC-4051_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-4051_Illumina/CC-4051_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-124_Illumina/CC-124_Illumina_mito_R1.fastq.gz work/CC-124_Illumina/CC-124_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-124_Illumina/CC-124_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-125_Illumina/CC-125_Illumina_mito_R1.fastq.gz work/CC-125_Illumina/CC-125_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-125_Illumina/CC-125_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-4532_Illumina/CC-4532_Illumina_mito_R1.fastq.gz work/CC-4532_Illumina/CC-4532_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-4532_Illumina/CC-4532_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-1690_Illumina/CC-1690_Illumina_mito_R1.fastq.gz work/CC-1690_Illumina/CC-1690_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-1690_Illumina/CC-1690_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-1952_Illumina/CC-1952_Illumina_mito_R1.fastq.gz work/CC-1952_Illumina/CC-1952_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-1952_Illumina/CC-1952_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-2342_Illumina/CC-2342_Illumina_mito_R1.fastq.gz work/CC-2342_Illumina/CC-2342_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-2342_Illumina/CC-2342_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-2343_Illumina/CC-2343_Illumina_mito_R1.fastq.gz work/CC-2343_Illumina/CC-2343_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-2343_Illumina/CC-2343_Illumina_consensus_on_c2.fa -
minimap2 -t 4 -ax sr reference/c2_and_NCpiece.fa work/CC-2936_Illumina/CC-2936_Illumina_mito_R1.fastq.gz work/CC-2936_Illumina/CC-2936_Illumina_mito_R2.fastq.gz 2> /dev/null | samtools sort -@ 1 -o - | samtools consensus -a --show-del yes --show-ins yes --mark-ins -m simple -c 0.6 -d 10 -l 0 -f fasta -o work/CC-2936_Illumina/CC-2936_Illumina_consensus_on_c2.fa -

# ==== Step 3. K-mer census, sets I-VI, the single-copy reference and 24 background joins (junction_census.py)
# Every 31-mer across each site, built from the strain's own sequence, counted exactly in every read (both strands).
# One process per dataset, four at a time ('wait' ends each group).
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-5325_HiFi/CC-5325_HiFi_consensus_on_c2.fa CC-5325_HiFi work/CC-5325_HiFi/CC-5325_HiFi work/CC-5325_HiFi/CC-5325_HiFi_mito.fastq &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-5816_HiFi/CC-5816_HiFi_consensus_on_c2.fa CC-5816_HiFi work/CC-5816_HiFi/CC-5816_HiFi work/CC-5816_HiFi/CC-5816_HiFi_mito.fastq &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/UL-1690_HiFi/UL-1690_HiFi_consensus_on_c2.fa UL-1690_HiFi work/UL-1690_HiFi/UL-1690_HiFi work/UL-1690_HiFi/UL-1690_HiFi_mito.fastq &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-400_HiFi/CC-400_HiFi_consensus_on_c2.fa CC-400_HiFi work/CC-400_HiFi/CC-400_HiFi work/CC-400_HiFi/CC-400_HiFi_mito.fastq &
wait
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-4533_Illumina/CC-4533_Illumina_consensus_on_c2.fa CC-4533_Illumina work/CC-4533_Illumina/CC-4533_Illumina work/CC-4533_Illumina/CC-4533_Illumina_mito_R1.fastq.gz work/CC-4533_Illumina/CC-4533_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-4603_Illumina/CC-4603_Illumina_consensus_on_c2.fa CC-4603_Illumina work/CC-4603_Illumina/CC-4603_Illumina work/CC-4603_Illumina/CC-4603_Illumina_mito_R1.fastq.gz work/CC-4603_Illumina/CC-4603_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-4425_Illumina/CC-4425_Illumina_consensus_on_c2.fa CC-4425_Illumina work/CC-4425_Illumina/CC-4425_Illumina work/CC-4425_Illumina/CC-4425_Illumina_mito_R1.fastq.gz work/CC-4425_Illumina/CC-4425_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-4051_Illumina/CC-4051_Illumina_consensus_on_c2.fa CC-4051_Illumina work/CC-4051_Illumina/CC-4051_Illumina work/CC-4051_Illumina/CC-4051_Illumina_mito_R1.fastq.gz work/CC-4051_Illumina/CC-4051_Illumina_mito_R2.fastq.gz &
wait
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-124_Illumina/CC-124_Illumina_consensus_on_c2.fa CC-124_Illumina work/CC-124_Illumina/CC-124_Illumina work/CC-124_Illumina/CC-124_Illumina_mito_R1.fastq.gz work/CC-124_Illumina/CC-124_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-125_Illumina/CC-125_Illumina_consensus_on_c2.fa CC-125_Illumina work/CC-125_Illumina/CC-125_Illumina work/CC-125_Illumina/CC-125_Illumina_mito_R1.fastq.gz work/CC-125_Illumina/CC-125_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-4532_Illumina/CC-4532_Illumina_consensus_on_c2.fa CC-4532_Illumina work/CC-4532_Illumina/CC-4532_Illumina work/CC-4532_Illumina/CC-4532_Illumina_mito_R1.fastq.gz work/CC-4532_Illumina/CC-4532_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-1690_Illumina/CC-1690_Illumina_consensus_on_c2.fa CC-1690_Illumina work/CC-1690_Illumina/CC-1690_Illumina work/CC-1690_Illumina/CC-1690_Illumina_mito_R1.fastq.gz work/CC-1690_Illumina/CC-1690_Illumina_mito_R2.fastq.gz &
wait
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-1952_Illumina/CC-1952_Illumina_consensus_on_c2.fa CC-1952_Illumina work/CC-1952_Illumina/CC-1952_Illumina work/CC-1952_Illumina/CC-1952_Illumina_mito_R1.fastq.gz work/CC-1952_Illumina/CC-1952_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-2342_Illumina/CC-2342_Illumina_consensus_on_c2.fa CC-2342_Illumina work/CC-2342_Illumina/CC-2342_Illumina work/CC-2342_Illumina/CC-2342_Illumina_mito_R1.fastq.gz work/CC-2342_Illumina/CC-2342_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-2343_Illumina/CC-2343_Illumina_consensus_on_c2.fa CC-2343_Illumina work/CC-2343_Illumina/CC-2343_Illumina work/CC-2343_Illumina/CC-2343_Illumina_mito_R1.fastq.gz work/CC-2343_Illumina/CC-2343_Illumina_mito_R2.fastq.gz &
python3 -I scripts/junction_census.py reference/c2_and_NCpiece.fa work/CC-2936_Illumina/CC-2936_Illumina_consensus_on_c2.fa CC-2936_Illumina work/CC-2936_Illumina/CC-2936_Illumina work/CC-2936_Illumina/CC-2936_Illumina_mito_R1.fastq.gz work/CC-2936_Illumina/CC-2936_Illumina_mito_R2.fastq.gz &
wait

# ==== Step 4. Negative controls, sets VII and VIII (census_controls.py; same k-mer rules, same reads)
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-5325_HiFi/CC-5325_HiFi_consensus_on_c2.fa CC-5325_HiFi work/CC-5325_HiFi/CC-5325_HiFi work/CC-5325_HiFi/CC-5325_HiFi_mito.fastq &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-5816_HiFi/CC-5816_HiFi_consensus_on_c2.fa CC-5816_HiFi work/CC-5816_HiFi/CC-5816_HiFi work/CC-5816_HiFi/CC-5816_HiFi_mito.fastq &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/UL-1690_HiFi/UL-1690_HiFi_consensus_on_c2.fa UL-1690_HiFi work/UL-1690_HiFi/UL-1690_HiFi work/UL-1690_HiFi/UL-1690_HiFi_mito.fastq &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-400_HiFi/CC-400_HiFi_consensus_on_c2.fa CC-400_HiFi work/CC-400_HiFi/CC-400_HiFi work/CC-400_HiFi/CC-400_HiFi_mito.fastq &
wait
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-4533_Illumina/CC-4533_Illumina_consensus_on_c2.fa CC-4533_Illumina work/CC-4533_Illumina/CC-4533_Illumina work/CC-4533_Illumina/CC-4533_Illumina_mito_R1.fastq.gz work/CC-4533_Illumina/CC-4533_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-4603_Illumina/CC-4603_Illumina_consensus_on_c2.fa CC-4603_Illumina work/CC-4603_Illumina/CC-4603_Illumina work/CC-4603_Illumina/CC-4603_Illumina_mito_R1.fastq.gz work/CC-4603_Illumina/CC-4603_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-4425_Illumina/CC-4425_Illumina_consensus_on_c2.fa CC-4425_Illumina work/CC-4425_Illumina/CC-4425_Illumina work/CC-4425_Illumina/CC-4425_Illumina_mito_R1.fastq.gz work/CC-4425_Illumina/CC-4425_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-4051_Illumina/CC-4051_Illumina_consensus_on_c2.fa CC-4051_Illumina work/CC-4051_Illumina/CC-4051_Illumina work/CC-4051_Illumina/CC-4051_Illumina_mito_R1.fastq.gz work/CC-4051_Illumina/CC-4051_Illumina_mito_R2.fastq.gz &
wait
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-124_Illumina/CC-124_Illumina_consensus_on_c2.fa CC-124_Illumina work/CC-124_Illumina/CC-124_Illumina work/CC-124_Illumina/CC-124_Illumina_mito_R1.fastq.gz work/CC-124_Illumina/CC-124_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-125_Illumina/CC-125_Illumina_consensus_on_c2.fa CC-125_Illumina work/CC-125_Illumina/CC-125_Illumina work/CC-125_Illumina/CC-125_Illumina_mito_R1.fastq.gz work/CC-125_Illumina/CC-125_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-4532_Illumina/CC-4532_Illumina_consensus_on_c2.fa CC-4532_Illumina work/CC-4532_Illumina/CC-4532_Illumina work/CC-4532_Illumina/CC-4532_Illumina_mito_R1.fastq.gz work/CC-4532_Illumina/CC-4532_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-1690_Illumina/CC-1690_Illumina_consensus_on_c2.fa CC-1690_Illumina work/CC-1690_Illumina/CC-1690_Illumina work/CC-1690_Illumina/CC-1690_Illumina_mito_R1.fastq.gz work/CC-1690_Illumina/CC-1690_Illumina_mito_R2.fastq.gz &
wait
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-1952_Illumina/CC-1952_Illumina_consensus_on_c2.fa CC-1952_Illumina work/CC-1952_Illumina/CC-1952_Illumina work/CC-1952_Illumina/CC-1952_Illumina_mito_R1.fastq.gz work/CC-1952_Illumina/CC-1952_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-2342_Illumina/CC-2342_Illumina_consensus_on_c2.fa CC-2342_Illumina work/CC-2342_Illumina/CC-2342_Illumina work/CC-2342_Illumina/CC-2342_Illumina_mito_R1.fastq.gz work/CC-2342_Illumina/CC-2342_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-2343_Illumina/CC-2343_Illumina_consensus_on_c2.fa CC-2343_Illumina work/CC-2343_Illumina/CC-2343_Illumina work/CC-2343_Illumina/CC-2343_Illumina_mito_R1.fastq.gz work/CC-2343_Illumina/CC-2343_Illumina_mito_R2.fastq.gz &
python3 -I scripts/census_controls.py reference/c2_and_NCpiece.fa work/CC-2936_Illumina/CC-2936_Illumina_consensus_on_c2.fa CC-2936_Illumina work/CC-2936_Illumina/CC-2936_Illumina work/CC-2936_Illumina/CC-2936_Illumina_mito_R1.fastq.gz work/CC-2936_Illumina/CC-2936_Illumina_mito_R2.fastq.gz &
wait

# ==== Step 5. Set IX: one 180-mer across the configuration 2 join, HiFi datasets only (Illumina reads are shorter)
# 5a. The strain's 180-mers, from its own sequence (build_core_end_sequences.py)
python3 -I scripts/build_core_end_sequences.py work/CC-5325_HiFi/CC-5325_HiFi_consensus_on_c2.fa reference/c2_and_NCpiece.fa work/CC-5325_HiFi/CC-5325_HiFi_core_end
python3 -I scripts/build_core_end_sequences.py work/CC-5816_HiFi/CC-5816_HiFi_consensus_on_c2.fa reference/c2_and_NCpiece.fa work/CC-5816_HiFi/CC-5816_HiFi_core_end
python3 -I scripts/build_core_end_sequences.py work/UL-1690_HiFi/UL-1690_HiFi_consensus_on_c2.fa reference/c2_and_NCpiece.fa work/UL-1690_HiFi/UL-1690_HiFi_core_end
python3 -I scripts/build_core_end_sequences.py work/CC-400_HiFi/CC-400_HiFi_consensus_on_c2.fa reference/c2_and_NCpiece.fa work/CC-400_HiFi/CC-400_HiFi_core_end
# 5b. Exact counts of the 180-mers in the reads (census_v2_set_IX.py)
python3 -I scripts/census_v2_set_IX.py work/CC-5325_HiFi/CC-5325_HiFi_core_end CC-5325_HiFi work/CC-5325_HiFi/CC-5325_HiFi_set_IX work/CC-5325_HiFi/CC-5325_HiFi_mito.fastq &
python3 -I scripts/census_v2_set_IX.py work/CC-5816_HiFi/CC-5816_HiFi_core_end CC-5816_HiFi work/CC-5816_HiFi/CC-5816_HiFi_set_IX work/CC-5816_HiFi/CC-5816_HiFi_mito.fastq &
python3 -I scripts/census_v2_set_IX.py work/UL-1690_HiFi/UL-1690_HiFi_core_end UL-1690_HiFi work/UL-1690_HiFi/UL-1690_HiFi_set_IX work/UL-1690_HiFi/UL-1690_HiFi_mito.fastq &
python3 -I scripts/census_v2_set_IX.py work/CC-400_HiFi/CC-400_HiFi_core_end CC-400_HiFi work/CC-400_HiFi/CC-400_HiFi_set_IX work/CC-400_HiFi/CC-400_HiFi_mito.fastq &
wait

# ==== Step 6. One table per kind of site, all datasets
cat work/CC-5325_HiFi/CC-5325_HiFi_census_sites.tsv > results/census_sites.tsv
tail -n +2 work/CC-4533_Illumina/CC-4533_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-4603_Illumina/CC-4603_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-4425_Illumina/CC-4425_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-4051_Illumina/CC-4051_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-124_Illumina/CC-124_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-125_Illumina/CC-125_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-4532_Illumina/CC-4532_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-1690_Illumina/CC-1690_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-5816_HiFi/CC-5816_HiFi_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/UL-1690_HiFi/UL-1690_HiFi_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-400_HiFi/CC-400_HiFi_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-1952_Illumina/CC-1952_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-2342_Illumina/CC-2342_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-2343_Illumina/CC-2343_Illumina_census_sites.tsv >> results/census_sites.tsv
tail -n +2 work/CC-2936_Illumina/CC-2936_Illumina_census_sites.tsv >> results/census_sites.tsv
cat work/CC-5325_HiFi/CC-5325_HiFi_census_controls_sites.tsv > results/census_controls_sites.tsv
tail -n +2 work/CC-4533_Illumina/CC-4533_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-4603_Illumina/CC-4603_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-4425_Illumina/CC-4425_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-4051_Illumina/CC-4051_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-124_Illumina/CC-124_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-125_Illumina/CC-125_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-4532_Illumina/CC-4532_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-1690_Illumina/CC-1690_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-5816_HiFi/CC-5816_HiFi_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/UL-1690_HiFi/UL-1690_HiFi_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-400_HiFi/CC-400_HiFi_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-1952_Illumina/CC-1952_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-2342_Illumina/CC-2342_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-2343_Illumina/CC-2343_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
tail -n +2 work/CC-2936_Illumina/CC-2936_Illumina_census_controls_sites.tsv >> results/census_controls_sites.tsv
cat work/CC-5325_HiFi/CC-5325_HiFi_set_IX_sites.tsv > results/set_IX_sites.tsv
tail -n +2 work/CC-5816_HiFi/CC-5816_HiFi_set_IX_sites.tsv >> results/set_IX_sites.tsv
tail -n +2 work/UL-1690_HiFi/UL-1690_HiFi_set_IX_sites.tsv >> results/set_IX_sites.tsv
tail -n +2 work/CC-400_HiFi/CC-400_HiFi_set_IX_sites.tsv >> results/set_IX_sites.tsv

# ==== Step 7. Every k-mer count in one matrix, the copies per unit of sets I-IX, and the counts of the random junctions (kmer_count_table.py)
python3 -I scripts/kmer_count_table.py datasets.tsv work results/kmer_counts.xlsx results/copies_per_unit.tsv results/random_junction_kmer_counts.xlsx

# ==== Step 8 (check). The 31-mers counted again with Jellyfish, strand by strand (jellyfish_check.py)
# 8a. Each census and control k-mer and its reverse complement
python3 -I scripts/jellyfish_check.py fasta work/CC-5325_HiFi/CC-5325_HiFi_kmers_both_strands.fa work/CC-5325_HiFi/CC-5325_HiFi_census_kmers.tsv work/CC-5325_HiFi/CC-5325_HiFi_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-5816_HiFi/CC-5816_HiFi_kmers_both_strands.fa work/CC-5816_HiFi/CC-5816_HiFi_census_kmers.tsv work/CC-5816_HiFi/CC-5816_HiFi_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/UL-1690_HiFi/UL-1690_HiFi_kmers_both_strands.fa work/UL-1690_HiFi/UL-1690_HiFi_census_kmers.tsv work/UL-1690_HiFi/UL-1690_HiFi_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-400_HiFi/CC-400_HiFi_kmers_both_strands.fa work/CC-400_HiFi/CC-400_HiFi_census_kmers.tsv work/CC-400_HiFi/CC-400_HiFi_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-4533_Illumina/CC-4533_Illumina_kmers_both_strands.fa work/CC-4533_Illumina/CC-4533_Illumina_census_kmers.tsv work/CC-4533_Illumina/CC-4533_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-4603_Illumina/CC-4603_Illumina_kmers_both_strands.fa work/CC-4603_Illumina/CC-4603_Illumina_census_kmers.tsv work/CC-4603_Illumina/CC-4603_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-4425_Illumina/CC-4425_Illumina_kmers_both_strands.fa work/CC-4425_Illumina/CC-4425_Illumina_census_kmers.tsv work/CC-4425_Illumina/CC-4425_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-4051_Illumina/CC-4051_Illumina_kmers_both_strands.fa work/CC-4051_Illumina/CC-4051_Illumina_census_kmers.tsv work/CC-4051_Illumina/CC-4051_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-124_Illumina/CC-124_Illumina_kmers_both_strands.fa work/CC-124_Illumina/CC-124_Illumina_census_kmers.tsv work/CC-124_Illumina/CC-124_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-125_Illumina/CC-125_Illumina_kmers_both_strands.fa work/CC-125_Illumina/CC-125_Illumina_census_kmers.tsv work/CC-125_Illumina/CC-125_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-4532_Illumina/CC-4532_Illumina_kmers_both_strands.fa work/CC-4532_Illumina/CC-4532_Illumina_census_kmers.tsv work/CC-4532_Illumina/CC-4532_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-1690_Illumina/CC-1690_Illumina_kmers_both_strands.fa work/CC-1690_Illumina/CC-1690_Illumina_census_kmers.tsv work/CC-1690_Illumina/CC-1690_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-1952_Illumina/CC-1952_Illumina_kmers_both_strands.fa work/CC-1952_Illumina/CC-1952_Illumina_census_kmers.tsv work/CC-1952_Illumina/CC-1952_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-2342_Illumina/CC-2342_Illumina_kmers_both_strands.fa work/CC-2342_Illumina/CC-2342_Illumina_census_kmers.tsv work/CC-2342_Illumina/CC-2342_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-2343_Illumina/CC-2343_Illumina_kmers_both_strands.fa work/CC-2343_Illumina/CC-2343_Illumina_census_kmers.tsv work/CC-2343_Illumina/CC-2343_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py fasta work/CC-2936_Illumina/CC-2936_Illumina_kmers_both_strands.fa work/CC-2936_Illumina/CC-2936_Illumina_census_kmers.tsv work/CC-2936_Illumina/CC-2936_Illumina_census_controls_kmers.tsv
# 8b. Jellyfish counts of these k-mers only (--if), without -C so that the two strands are counted apart
jellyfish count -m 31 -s 100k -t 1 --if work/CC-5325_HiFi/CC-5325_HiFi_kmers_both_strands.fa -o work/CC-5325_HiFi/CC-5325_HiFi.jf work/CC-5325_HiFi/CC-5325_HiFi_mito.fastq
jellyfish count -m 31 -s 100k -t 1 --if work/CC-5816_HiFi/CC-5816_HiFi_kmers_both_strands.fa -o work/CC-5816_HiFi/CC-5816_HiFi.jf work/CC-5816_HiFi/CC-5816_HiFi_mito.fastq
jellyfish count -m 31 -s 100k -t 1 --if work/UL-1690_HiFi/UL-1690_HiFi_kmers_both_strands.fa -o work/UL-1690_HiFi/UL-1690_HiFi.jf work/UL-1690_HiFi/UL-1690_HiFi_mito.fastq
jellyfish count -m 31 -s 100k -t 1 --if work/CC-400_HiFi/CC-400_HiFi_kmers_both_strands.fa -o work/CC-400_HiFi/CC-400_HiFi.jf work/CC-400_HiFi/CC-400_HiFi_mito.fastq
jellyfish count -m 31 -s 100k -t 1 --if work/CC-4533_Illumina/CC-4533_Illumina_kmers_both_strands.fa -o work/CC-4533_Illumina/CC-4533_Illumina.jf <(zcat work/CC-4533_Illumina/CC-4533_Illumina_mito_R1.fastq.gz) <(zcat work/CC-4533_Illumina/CC-4533_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-4603_Illumina/CC-4603_Illumina_kmers_both_strands.fa -o work/CC-4603_Illumina/CC-4603_Illumina.jf <(zcat work/CC-4603_Illumina/CC-4603_Illumina_mito_R1.fastq.gz) <(zcat work/CC-4603_Illumina/CC-4603_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-4425_Illumina/CC-4425_Illumina_kmers_both_strands.fa -o work/CC-4425_Illumina/CC-4425_Illumina.jf <(zcat work/CC-4425_Illumina/CC-4425_Illumina_mito_R1.fastq.gz) <(zcat work/CC-4425_Illumina/CC-4425_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-4051_Illumina/CC-4051_Illumina_kmers_both_strands.fa -o work/CC-4051_Illumina/CC-4051_Illumina.jf <(zcat work/CC-4051_Illumina/CC-4051_Illumina_mito_R1.fastq.gz) <(zcat work/CC-4051_Illumina/CC-4051_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-124_Illumina/CC-124_Illumina_kmers_both_strands.fa -o work/CC-124_Illumina/CC-124_Illumina.jf <(zcat work/CC-124_Illumina/CC-124_Illumina_mito_R1.fastq.gz) <(zcat work/CC-124_Illumina/CC-124_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-125_Illumina/CC-125_Illumina_kmers_both_strands.fa -o work/CC-125_Illumina/CC-125_Illumina.jf <(zcat work/CC-125_Illumina/CC-125_Illumina_mito_R1.fastq.gz) <(zcat work/CC-125_Illumina/CC-125_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-4532_Illumina/CC-4532_Illumina_kmers_both_strands.fa -o work/CC-4532_Illumina/CC-4532_Illumina.jf <(zcat work/CC-4532_Illumina/CC-4532_Illumina_mito_R1.fastq.gz) <(zcat work/CC-4532_Illumina/CC-4532_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-1690_Illumina/CC-1690_Illumina_kmers_both_strands.fa -o work/CC-1690_Illumina/CC-1690_Illumina.jf <(zcat work/CC-1690_Illumina/CC-1690_Illumina_mito_R1.fastq.gz) <(zcat work/CC-1690_Illumina/CC-1690_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-1952_Illumina/CC-1952_Illumina_kmers_both_strands.fa -o work/CC-1952_Illumina/CC-1952_Illumina.jf <(zcat work/CC-1952_Illumina/CC-1952_Illumina_mito_R1.fastq.gz) <(zcat work/CC-1952_Illumina/CC-1952_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-2342_Illumina/CC-2342_Illumina_kmers_both_strands.fa -o work/CC-2342_Illumina/CC-2342_Illumina.jf <(zcat work/CC-2342_Illumina/CC-2342_Illumina_mito_R1.fastq.gz) <(zcat work/CC-2342_Illumina/CC-2342_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-2343_Illumina/CC-2343_Illumina_kmers_both_strands.fa -o work/CC-2343_Illumina/CC-2343_Illumina.jf <(zcat work/CC-2343_Illumina/CC-2343_Illumina_mito_R1.fastq.gz) <(zcat work/CC-2343_Illumina/CC-2343_Illumina_mito_R2.fastq.gz)
jellyfish count -m 31 -s 100k -t 1 --if work/CC-2936_Illumina/CC-2936_Illumina_kmers_both_strands.fa -o work/CC-2936_Illumina/CC-2936_Illumina.jf <(zcat work/CC-2936_Illumina/CC-2936_Illumina_mito_R1.fastq.gz) <(zcat work/CC-2936_Illumina/CC-2936_Illumina_mito_R2.fastq.gz)
# 8c. Counts as text
jellyfish dump -c -t work/CC-5325_HiFi/CC-5325_HiFi.jf > work/CC-5325_HiFi/CC-5325_HiFi_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-5816_HiFi/CC-5816_HiFi.jf > work/CC-5816_HiFi/CC-5816_HiFi_jellyfish_dump.tsv
jellyfish dump -c -t work/UL-1690_HiFi/UL-1690_HiFi.jf > work/UL-1690_HiFi/UL-1690_HiFi_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-400_HiFi/CC-400_HiFi.jf > work/CC-400_HiFi/CC-400_HiFi_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-4533_Illumina/CC-4533_Illumina.jf > work/CC-4533_Illumina/CC-4533_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-4603_Illumina/CC-4603_Illumina.jf > work/CC-4603_Illumina/CC-4603_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-4425_Illumina/CC-4425_Illumina.jf > work/CC-4425_Illumina/CC-4425_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-4051_Illumina/CC-4051_Illumina.jf > work/CC-4051_Illumina/CC-4051_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-124_Illumina/CC-124_Illumina.jf > work/CC-124_Illumina/CC-124_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-125_Illumina/CC-125_Illumina.jf > work/CC-125_Illumina/CC-125_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-4532_Illumina/CC-4532_Illumina.jf > work/CC-4532_Illumina/CC-4532_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-1690_Illumina/CC-1690_Illumina.jf > work/CC-1690_Illumina/CC-1690_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-1952_Illumina/CC-1952_Illumina.jf > work/CC-1952_Illumina/CC-1952_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-2342_Illumina/CC-2342_Illumina.jf > work/CC-2342_Illumina/CC-2342_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-2343_Illumina/CC-2343_Illumina.jf > work/CC-2343_Illumina/CC-2343_Illumina_jellyfish_dump.tsv
jellyfish dump -c -t work/CC-2936_Illumina/CC-2936_Illumina.jf > work/CC-2936_Illumina/CC-2936_Illumina_jellyfish_dump.tsv
# 8d. Census count against Jellyfish count, per k-mer (column same_count) and per site
python3 -I scripts/jellyfish_check.py compare work/CC-5325_HiFi/CC-5325_HiFi_jellyfish_dump.tsv work/CC-5325_HiFi/CC-5325_HiFi_jellyfish_kmers.tsv work/CC-5325_HiFi/CC-5325_HiFi_jellyfish_sites.tsv work/CC-5325_HiFi/CC-5325_HiFi_census_kmers.tsv work/CC-5325_HiFi/CC-5325_HiFi_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-5816_HiFi/CC-5816_HiFi_jellyfish_dump.tsv work/CC-5816_HiFi/CC-5816_HiFi_jellyfish_kmers.tsv work/CC-5816_HiFi/CC-5816_HiFi_jellyfish_sites.tsv work/CC-5816_HiFi/CC-5816_HiFi_census_kmers.tsv work/CC-5816_HiFi/CC-5816_HiFi_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/UL-1690_HiFi/UL-1690_HiFi_jellyfish_dump.tsv work/UL-1690_HiFi/UL-1690_HiFi_jellyfish_kmers.tsv work/UL-1690_HiFi/UL-1690_HiFi_jellyfish_sites.tsv work/UL-1690_HiFi/UL-1690_HiFi_census_kmers.tsv work/UL-1690_HiFi/UL-1690_HiFi_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-400_HiFi/CC-400_HiFi_jellyfish_dump.tsv work/CC-400_HiFi/CC-400_HiFi_jellyfish_kmers.tsv work/CC-400_HiFi/CC-400_HiFi_jellyfish_sites.tsv work/CC-400_HiFi/CC-400_HiFi_census_kmers.tsv work/CC-400_HiFi/CC-400_HiFi_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-4533_Illumina/CC-4533_Illumina_jellyfish_dump.tsv work/CC-4533_Illumina/CC-4533_Illumina_jellyfish_kmers.tsv work/CC-4533_Illumina/CC-4533_Illumina_jellyfish_sites.tsv work/CC-4533_Illumina/CC-4533_Illumina_census_kmers.tsv work/CC-4533_Illumina/CC-4533_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-4603_Illumina/CC-4603_Illumina_jellyfish_dump.tsv work/CC-4603_Illumina/CC-4603_Illumina_jellyfish_kmers.tsv work/CC-4603_Illumina/CC-4603_Illumina_jellyfish_sites.tsv work/CC-4603_Illumina/CC-4603_Illumina_census_kmers.tsv work/CC-4603_Illumina/CC-4603_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-4425_Illumina/CC-4425_Illumina_jellyfish_dump.tsv work/CC-4425_Illumina/CC-4425_Illumina_jellyfish_kmers.tsv work/CC-4425_Illumina/CC-4425_Illumina_jellyfish_sites.tsv work/CC-4425_Illumina/CC-4425_Illumina_census_kmers.tsv work/CC-4425_Illumina/CC-4425_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-4051_Illumina/CC-4051_Illumina_jellyfish_dump.tsv work/CC-4051_Illumina/CC-4051_Illumina_jellyfish_kmers.tsv work/CC-4051_Illumina/CC-4051_Illumina_jellyfish_sites.tsv work/CC-4051_Illumina/CC-4051_Illumina_census_kmers.tsv work/CC-4051_Illumina/CC-4051_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-124_Illumina/CC-124_Illumina_jellyfish_dump.tsv work/CC-124_Illumina/CC-124_Illumina_jellyfish_kmers.tsv work/CC-124_Illumina/CC-124_Illumina_jellyfish_sites.tsv work/CC-124_Illumina/CC-124_Illumina_census_kmers.tsv work/CC-124_Illumina/CC-124_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-125_Illumina/CC-125_Illumina_jellyfish_dump.tsv work/CC-125_Illumina/CC-125_Illumina_jellyfish_kmers.tsv work/CC-125_Illumina/CC-125_Illumina_jellyfish_sites.tsv work/CC-125_Illumina/CC-125_Illumina_census_kmers.tsv work/CC-125_Illumina/CC-125_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-4532_Illumina/CC-4532_Illumina_jellyfish_dump.tsv work/CC-4532_Illumina/CC-4532_Illumina_jellyfish_kmers.tsv work/CC-4532_Illumina/CC-4532_Illumina_jellyfish_sites.tsv work/CC-4532_Illumina/CC-4532_Illumina_census_kmers.tsv work/CC-4532_Illumina/CC-4532_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-1690_Illumina/CC-1690_Illumina_jellyfish_dump.tsv work/CC-1690_Illumina/CC-1690_Illumina_jellyfish_kmers.tsv work/CC-1690_Illumina/CC-1690_Illumina_jellyfish_sites.tsv work/CC-1690_Illumina/CC-1690_Illumina_census_kmers.tsv work/CC-1690_Illumina/CC-1690_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-1952_Illumina/CC-1952_Illumina_jellyfish_dump.tsv work/CC-1952_Illumina/CC-1952_Illumina_jellyfish_kmers.tsv work/CC-1952_Illumina/CC-1952_Illumina_jellyfish_sites.tsv work/CC-1952_Illumina/CC-1952_Illumina_census_kmers.tsv work/CC-1952_Illumina/CC-1952_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-2342_Illumina/CC-2342_Illumina_jellyfish_dump.tsv work/CC-2342_Illumina/CC-2342_Illumina_jellyfish_kmers.tsv work/CC-2342_Illumina/CC-2342_Illumina_jellyfish_sites.tsv work/CC-2342_Illumina/CC-2342_Illumina_census_kmers.tsv work/CC-2342_Illumina/CC-2342_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-2343_Illumina/CC-2343_Illumina_jellyfish_dump.tsv work/CC-2343_Illumina/CC-2343_Illumina_jellyfish_kmers.tsv work/CC-2343_Illumina/CC-2343_Illumina_jellyfish_sites.tsv work/CC-2343_Illumina/CC-2343_Illumina_census_kmers.tsv work/CC-2343_Illumina/CC-2343_Illumina_census_controls_kmers.tsv
python3 -I scripts/jellyfish_check.py compare work/CC-2936_Illumina/CC-2936_Illumina_jellyfish_dump.tsv work/CC-2936_Illumina/CC-2936_Illumina_jellyfish_kmers.tsv work/CC-2936_Illumina/CC-2936_Illumina_jellyfish_sites.tsv work/CC-2936_Illumina/CC-2936_Illumina_census_kmers.tsv work/CC-2936_Illumina/CC-2936_Illumina_census_controls_kmers.tsv
# Number of k-mers whose two counts differ, all datasets (0 expected)
cat work/*/*_jellyfish_kmers.tsv | awk -F'\t' '$10 == "no"' | wc -l
