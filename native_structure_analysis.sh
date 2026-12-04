#Native structure of the Chlamydomonas reinhardtii CC-5325 mitogenome on single long reads
#Put the Python scripts, the two assemblies (config1.fasta, config2.fasta) and the reads in one folder and run the commands there, step by step
mkdir -p reads 00.ref_check 01.projection 02.results 03.validation 04.followup
cp config1.fasta 00.ref_check/c1.fa
cp config2.fasta 00.ref_check/c2.fa

#01. Extract the mitochondrial reads: map all reads to config1 and keep the mapped reads
minimap2 -ax map-hifi -t 24 config1.fasta CC5325.hifi.fastq | samtools view -b -F 4 - | samtools sort -o reads/hifi_mito.bam -
samtools fastq reads/hifi_mito.bam > reads/hifi_mito_reads.fastq
minimap2 -ax map-ont -t 24 config1.fasta CC5325.ont.porechop.fasta | samtools view -b -F 4 - | samtools sort -o reads/ont_mito.bam -
samtools fasta reads/ont_mito.bam > reads/ont_mito_reads.fa
samtools faidx reads/ont_mito_reads.fa

#02. Map the mitochondrial reads to the config2 unit and parse each read into units, joins and native ends
minimap2 -c -x map-hifi --secondary=no -t 24 config2.fasta reads/hifi_mito_reads.fastq > 01.projection/hifi_vs_c2.paf
minimap2 -c -x map-ont --secondary=no -t 24 config2.fasta reads/ont_mito_reads.fa > 01.projection/ont_vs_c2.paf
python3 parse_structures.py --paf 01.projection/hifi_vs_c2.paf --reads reads/hifi_mito_reads.fastq --c2 config2.fasta --platform hifi --out 01.projection/hifi
python3 parse_structures.py --paf 01.projection/ont_vs_c2.paf --reads reads/ont_mito_reads.fa --c2 config2.fasta --platform ont --out 01.projection/ont

#03. Classify every read by its organization (read classes A-F)
python3 build_final_table.py 01.projection 02.results

#04. Validate a random sample of reads with blastn
HIFI_READS=reads/hifi_mito_reads.fastq ONT_READS=reads/ont_mito_reads.fa python3 validate_blastn.py . 03.validation 20 1 24
python3 validation_class_summary.py 03.validation

#05. Check the fold-back reads
python3 foldback_test.py 01.projection reads/ont_mito_reads.fa 04.followup

#06. Test the forms of config2: circle test, read ends along the unit, reads from the native ends, head-to-tail joins
python3 circle_test.py 02.results/native_structure_per_read.tsv 01.projection 04.followup
python3 read_end_pileup.py . 04.followup
python3 native_end_walks.py 02.results/native_structure_per_read.tsv 01.projection 04.followup
python3 join_sequence_check.py . reads/hifi_mito_reads.fastq reads/ont_mito_reads.fa 04.followup

#07. Make the supplementary tables
python3 build_supplementary_xlsx.py . Supplementary_Tables_native_structure.xlsx ##Optional step, the final table in supplementary file has been processed manually.
