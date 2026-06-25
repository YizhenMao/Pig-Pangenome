#!/bin/bash

### Assembly
# without HiC
hifiasm -o TC.asm -t16 $HIFI
# with HiC
hifiasm -o TC.asm -t16 --h1 $HIC1 --h2 $HIC2 $HIFI

### Quality control and assembly polishing
# remove contaminated contigs using NT database
python splitLongContig.py ${SAMPLE}-0.fa ${SAMPLE}-0.split.fa
blastn -db nt/nt -query ${SAMPLE}-0.split.fa -out ${SAMPLE}-0_NT.txt -num_threads 30 \
-outfmt '6 qseqid qlen sseqid slen pident qcovs evalue bitscore staxid' -max_target_seqs 1 -max_hsps 1 2> ${SAMPLE}-0_NT.log
python NT_add_topLevel.py ${SAMPLE}-0_NT.txt ${SAMPLE}-0_NT_TopLevel.txt
python RMcontaminationContigs.py ${SAMPLE}-0_NT_TopLevel.txt ${SAMPLE}-0.fa ${SAMPLE}-0.qc.fa ${SAMPLE}-0.contamination
# soft-mask repetitive sequences before Inspector polishing
# Repbase release 20181026 was used in the local RepeatMasker configuration.
RepeatMasker -xsmall -species "Sus scrofa" -pa 40 -poly -html -gff -dir ${SAMPLE}-0 ${SAMPLE}-0.qc.fa
# assembly polishing with Inspector
inspector.py -c ${SAMPLE}-0.qc.fa.masked -r ${SAMPLE}_hifi.fastq.gz -o ${SAMPLE}-0.asm/ --datatype hifi -t 64
inspector-correct.py -i ${SAMPLE}-0.asm/ --datatype pacbio-hifi -o ${SAMPLE}-0.asm.corrected/ --skip_structural -t 64
inspector.py -c ${SAMPLE}-0.asm.corrected/contig_corrected.fa -r ${SAMPLE}_hifi.fastq.gz -o ${SAMPLE}-0.cor.asm/ --datatype hifi -t 64

### Assembly stats
# stats
seqkit stats -a ${SAMPLE}-0.asm.corrected/contig_corrected.fa
# BUSCO
busco -i ${SAMPLE}-0.asm.corrected/contig_corrected.fa -c 30 -o ${SAMPLE}-0.new -m geno -l ${BUSCO_DIR}/mammalia_odb10




### Diploid assembly scaffolding and completeness assessment
SAMPLES=(AQLB BH CLH DH EHL JH JL JXH LWU MZ PDB PI SB SGD SL SWT TC WZS XJH Y)

# RagTag scaffolding against susScr11
for sample in "${SAMPLES[@]}"; do
  sample_dir=${WORKDIR}/${sample}
  fasta_file=$(find ${sample_dir} -maxdepth 1 -name "*.fa" | head -n 1)
  ragtag.py scaffold -u ${REF_GENOME} ${fasta_file} -o ${sample_dir}/ragtag_output -t 10 > ${sample_dir}/ragtag.log
done

# Telomere
for sample in "${SAMPLES[@]}"; do
  sample_dir=${WORKDIR}/${sample}
  scaffold_fasta=${sample_dir}/ragtag_output/ragtag.scaffold.fasta
  seqtk telo ${scaffold_fasta} > ${sample_dir}/telo.bed 2> ${sample_dir}/telo.count
done

# Centromere
for sample in "${SAMPLES[@]}"; do
  sample_dir=${WORKDIR}/${sample}
  scaffold_fasta=${sample_dir}/ragtag_output/ragtag.scaffold.fasta
  hifi_file=$(find ${sample_dir} -maxdepth 1 -name "*.gz" | head -n 1)
  centromics \
    -l ${hifi_file} \
    -g ${scaffold_fasta} \
    -pre hifi \
    -ncpu 40 \
    -outdir ${sample_dir}/cent_output \
    -tmpdir ${sample_dir}/tmp \
    &> ${sample_dir}/centromics.log
done

# BUSCO 
for sample in "${SAMPLES[@]}"; do
  sample_dir=${WORKDIR}/${sample}
  fasta_file=$(find ${sample_dir} -maxdepth 1 -name "*.fa" | head -n 1)
  assembly=$(basename ${fasta_file} .fa)

  conda activate busco
  busco -i ${fasta_file} -c 40 -o ${assembly}.BUSCO -m geno -l ${BUSCO_LINEAGE} --offline

  conda activate seqkit
  seqkit stats -a ${fasta_file} > ${assembly}.stat
done
