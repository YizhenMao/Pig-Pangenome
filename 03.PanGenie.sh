### SV panel generation
# 01. only auto-chromosome.
bcftools view --min-ac 1 -r 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18 -o filter.1.vcf.gz -Oz Sus-pan.vcf.gz
tabix filter.1.vcf.gz
# 02. remove alternative alleles that are not covered by any haplotype
bcftools view --trim-alt-alleles filter.1.vcf.gz > filter.2.vcf
# 03. Bubbles with more than 20% missing allele across haplotypes were discarded
bcftools filter --exclude 'F_MISSING > 0.2' filter.2.vcf -o filter.3.vcf
# 04. Only bubbles containing at least one SV with a length greater than 50 bp were kept
python /PanGenome/PanCode/extract_sv_variants.py -i filter.3.vcf -o filtered.vcf
# 05. multi-allelic VCF to bi-allelic VCF
python3 annotate_vcf.py -vcf filtered.vcf -gfa Sus-pan.gfa.gz -o anno &> anno.log
cat anno.vcf | awk '$1 ~ /^#/ {{print $0;next}} {{print $0 | "sort -k1,1 -k2,2n"}}' > SVanno.used.vcf
cat anno_biallelic.vcf | awk '$1 ~ /^#/ {{print $0;next}} {{print $0 | "sort -k1,1 -k2,2n"}}' > SVanno_biallelic.used.vcf
rm anno.vcf anno_biallelic.vcf

### SV hotspot analysis
# extract SV
python3 extract_sv_variants.py -i SVanno_biallelic.used.vcf -o SV_biallelic.vcf
# vcf2bed
python3{
with open("SV_biallelic.vcf") as f, open("SV_biallelic.bed", "w") as fo:
	for line in f:
		if line.startswith("#"):
			continue
		else:
			cols = line.split("\t")
			CHR = cols[0]
			START = int(cols[1])
			reflen = len(cols[3])
			END = START + reflen - 1
			fo.write("\t".join([str(i) for i in [CHR, START, END]]) + "\n")
}
# hotspot
R{
library(primatR)
library(rtracklayer)
bed_file = "SV_biallelic.bed"
bed_granges <- import(bed_file, format="bed")
hotspotter(bed_granges, bw=20000, pval = 1e-08, num.trial = 100)
}


### RepeatMasker annotation of insertion sequences
bi_panel=SVanno_biallelic.used.vcf
python3 extrac_SV_ins.py ${bi_panel} SVins.fa
# https://www.dfam.org/releases/Dfam_3.9/families/FamDB/dfam39_full.7.h5.gz
RepeatMasker -xsmall -species "Sus scrofa" -pa 40 -poly -html -gff -dir SVins SVins.fa


### SV simulation and PanGenie/Truvari evaluation
# install softwar
conda install -c bioconda art
### 模拟携带SV的reads
rawVCF=SV.raw.vcf.gz
bcftools view --drop-genotypes -Ov -o output.vcf ${rawVCF}
# 去除位置一致的SV
python3 rmDupVCF.py output.vcf > SVpanel1.vcf
# 去除overlap SV
bcftools +remove-overlaps SVpanel1.vcf -o SVpanel.vcf
# 开始模拟
python3 sampleVCF.py SVpanel.vcf 10000 11 > sv_10000.vcf
bgzip sv_10000.vcf
tabix sv_10000.vcf.gz
perl simuG-master/simuG.pl \
     -refseq reference_1-18.fa \
     -indel_vcf sv_10000.vcf.gz \
     -prefix sv_10000

# simulation
sample=sv_10000
art_illumina \
    -ss HS25 \
    -i ${sample}.simseq.genome.fa \
    -p \
    -l 150 \
    -f 8 \
    -m 300 \
    -s 10 \
	-na \
    -o ${sample}

mv ${sample}1.fq ${sample}_R1.fq
mv ${sample}2.fq ${sample}_R2.fq
# genotype accuracy
REF=Sus11/Sus_scrofa.Sscrofa11.1.dna.toplevel.fa
vcf=SVanno.used.vcf
bi_panel=SVanno_biallelic.used.vcf
PanGenie -i <(cat ${sample}_R1.fq ${sample}_R2.fq) -r ${REF} -v ${vcf} -o ${sample} -j 30 -t 19 2> ${sample}.log
cat ${sample}_genotyping.vcf | python3 /disk191/miaoj/SusPanCode/convert-to-biallelic.py ${bi_panel} | python3 /disk191/miaoj/SusPanCode/extractSVs.py | bgzip > ${sample}_biallelic.vcf.gz

python3 ../02SVsimulation/add_gt_11.py ${sample}.refseq2simseq.INDEL.vcf ${sample}gt.vcf
bgzip ${sample}gt.vcf
bcftools reheader -h header.txt ${sample}gt.vcf.gz -o ${sample}gt.withlen.vcf.gz
tabix ${sample}_biallelic.vcf.gz
python3 ../02SVsimulation/extract_non_ref.py ${sample}_biallelic.vcf.gz Call_${sample}.vcf.gz

conda activate truvari
tabix Call_${sample}.vcf.gz
tabix ${sample}gt.withlen.vcf.gz
truvari bench -b ${sample}gt.withlen.vcf.gz -c Call_${sample}.vcf.gz -f /disk191/miaoj/Sus11/Sus_scrofa.Sscrofa11.1.dna.toplevel.fa -o Tru_${sample}/ -r 2000 -C 2000 --dup-to-ins -t --passonly


