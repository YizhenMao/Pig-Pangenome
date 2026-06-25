import pandas as pd
import os
import argparse
import csv
import pybedtools
import subprocess
import torch
import tensorqtl
import pysam
import glob
import gzip
import time
from tensorqtl import genotypeio, cis, trans, post
from tqdm import tqdm
from datetime import datetime
from multiprocessing import Pool

os.environ["CUDA_VISIBLE_DEVICES"] = "0,1"
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"torch: {torch.__version__} (CUDA {torch.version.cuda}), device: {device}", flush=True)
print(f"pandas {pd.__version__}", flush=True)

def parse_args():
    parser = argparse.ArgumentParser(
        description='cis-sQTL mapping from BAM files',
        formatter_class=argparse.RawTextHelpFormatter
    )
    
    required = parser.add_argument_group('required arguments')
    required.add_argument('--bam_dir', required=True, help='Directory containing BAM files') 
    required.add_argument('--sample_participant_map', required=True, help='Two-column sample-to-participant mapping file')
    required.add_argument('--bfile', required=True, help='PLINK file prefix')
    required.add_argument('--prefix', required=True, help='Output prefix')
    required.add_argument('--out_dir', required=True, help='Output directory')

    optional = parser.add_argument_group('optional arguments')
    optional.add_argument('--gene_exon', required=False, type=str, default='/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/Sus_scrofa.Sscrofa11.1.112.gene.exon.txt.gz', help='Gene exon file')
    optional.add_argument('--genes_gtf', required=False, type=str, default='/disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/Sus_scrofa.Sscrofa11.1.112.genes.gtf', help='Gene annotation GTF file')
    optional.add_argument('--min_clu_reads', required=False, type=str, default=30, help='Minimum number of reads supporting each cluster, default: 30')
    optional.add_argument('--min_clu_ratio', required=False, type=str, default=0.001, help='Minimum fraction of reads in a cluster that support a junction, default: 0.001')
    optional.add_argument('--max_intron_len', required=False, type=str, default=500000, help='Maximum intron length, default: 500,000')
    optional.add_argument('--num_pcs', required=False, type=str, default=15, help='Number of principal components to calculate, default: 15')
    optional.add_argument('--leafcutter_dir', required=False, type=str, default='/disk211/hanhe/13_software/leafcutter', help='leafcutter directory, containing "clustering" directory, default: /disk211/hanhe/13_software/leafcutter')
    return parser.parse_args()

# 获取命令行参数
args = parse_args()

# 提取参数
bam_dir = args.bam_dir
sample_participant_map = args.sample_participant_map
bfile = args.bfile
prefix = args.prefix
out_dir = args.out_dir
gene_exon = args.gene_exon
genes_gtf = args.genes_gtf
min_clu_reads = args.min_clu_reads
min_clu_ratio = args.min_clu_ratio
max_intron_len = args.max_intron_len
num_pcs = args.num_pcs
leafcutter_dir = args.leafcutter_dir
plink = '/disk191/zz/software/plink/plink'

# 检查必要参数是否提供并有效 
if not os.path.isdir(bam_dir):
    raise ValueError(f"Directory does not exist: {bam_dir}")
if not os.path.isfile(sample_participant_map):
    raise ValueError(f"File does not exist: {sample_participant_map}")
if not os.path.isfile(gene_exon):
    raise ValueError(f"File does not exist: {gene_exon}")
if not os.path.isfile(genes_gtf):
    raise ValueError(f"File does not exist: {genes_gtf}")

# 检查 bfile 对应的 .bed, .fam, .bim 文件是否存在
bfile_bed = f"{bfile}.bed"
bfile_fam = f"{bfile}.fam"
bfile_bim = f"{bfile}.bim"

if not os.path.isfile(bfile_bed):
    raise ValueError(f"PLINK file does not exist: {bfile_bed}")
if not os.path.isfile(bfile_fam):
    raise ValueError(f"PLINK file does not exist: {bfile_fam}")
if not os.path.isfile(bfile_bim):
    raise ValueError(f"PLINK file does not exist: {bfile_bim}")

# 创建输出
mol_phe_dir = os.path.join(out_dir, 'mol_phe')
peer_pca_dir = os.path.join(out_dir, 'peer_pca')
cis_sQTL_dir = os.path.join(out_dir, 'cis_sQTL')
leafcutter_bed = os.path.join(mol_phe_dir, f'{prefix}.leafcutter.bed.gz')
leafcutter_peer_bed = os.path.join(peer_pca_dir, f'{prefix}.leafcutter.peer.bed.gz')
phenotype_groups = os.path.join(mol_phe_dir, f'{prefix}.leafcutter.phenotype_groups.txt')
covariates = os.path.join(peer_pca_dir, f'{prefix}.covariates.txt')
plink_prefix_path = os.path.join(peer_pca_dir, f'{prefix}_geno_filtered')
phenotype_groups_sorted = os.path.join(mol_phe_dir, f'{prefix}.leafcutter.phenotype_groups_sorted.txt')
phenotype_groups_sorted_filtered = os.path.join(mol_phe_dir, f'{prefix}.leafcutter.phenotype_groups_sorted_filtered.txt')
leafcutter_peer_bed_filtered = os.path.join(peer_pca_dir, f'{prefix}.leafcutter.peer.filtered.bed')
permutation_dir = os.path.join(cis_sQTL_dir, f'tensorQTL_perm')
nominal_dir = os.path.join(cis_sQTL_dir, f'tensorQTL_nomi')
independent_dir = os.path.join(cis_sQTL_dir, f'tensorQTL_indep')
cis_qtl = os.path.join(permutation_dir, f'{prefix}.cis_qtl.txt.gz')
sGene = os.path.join(permutation_dir, f'{prefix}_sgene.txt')
result_dir = os.path.join(cis_sQTL_dir, f'result')

def bam_to_AS():
    if os.path.exists(mol_phe_dir):
        pass
    else:
        os.makedirs(mol_phe_dir)

    command = f'python3 /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/bam_to_alternative_splicing.py --bam_dir {bam_dir} --gene_exon {gene_exon} --genes_gtf {genes_gtf} --sample_participant_map {sample_participant_map} --prefix {prefix} --out_dir {mol_phe_dir}'

    result = subprocess.run(command, shell=True, capture_output=True, text=True)

    if result.returncode == 0:
        print(result.stdout)
    else:
        print(result.stderr)

def peer_pca():
    
    if os.path.exists(peer_pca_dir):
        pass
    else:
        os.makedirs(peer_pca_dir)
    
    peer_source_and_command = f"""
    source /disk211/public/anaconda3/bin/activate /disk211/public/anaconda3/envs/peer && \
    Rscript /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/peer_sQTL.r \
    --leafcutter_bed {leafcutter_bed} \
    --sample_participant_map {sample_participant_map} \
    --bfile {bfile} \
    --prefix {prefix} \
    --output_dir {peer_pca_dir}
    """

    print(peer_source_and_command, flush=True)

    result = subprocess.run(peer_source_and_command, shell=True, capture_output=True, text=True, executable='/bin/bash')

    if result.returncode == 0:
        print(result.stdout)

        labBase_source_and_commands = f"""
        source /disk211/public/anaconda3/bin/activate /disk211/public/anaconda3/envs/labBase && \
        bgzip {peer_pca_dir}/{prefix}.leafcutter.peer.bed && \
        tabix -p bed {leafcutter_peer_bed}
        """

        print(labBase_source_and_commands, flush=True)

        result_labBase = subprocess.run(labBase_source_and_commands, shell=True, capture_output=True, text=True, executable='/bin/bash')

        if result_labBase.returncode == 0:
            print(result_labBase.stdout)
        else:
            print(result_labBase.stderr)
    else:
        print(result.stderr)
   
def sort_and_write_group_file():
    df = pd.read_csv(phenotype_groups, sep='\t', header=None)
    exp = pd.read_csv(leafcutter_peer_bed, compression='gzip', sep='\t')
    
    df_sorted = df.set_index(0).loc[exp.iloc[:, 3]].reset_index()
    
    df_sorted.to_csv(phenotype_groups_sorted, sep='\t', index=False, header=False)

def filter_phenotype_files():
    phenotype_df, phenotype_pos_df = tensorqtl.read_phenotype_bed(leafcutter_peer_bed)
    exp = pd.read_csv(leafcutter_peer_bed, compression='gzip', sep='\t')
    group_s = pd.read_csv(phenotype_groups_sorted, sep='\t', index_col=0, header=None).squeeze('columns')
    
    # verify sort order
    group_dict = group_s.to_dict()
    previous_group = ''
    parsed_groups = 0
    for i in phenotype_df.index:
        if group_dict[i] != previous_group:
            parsed_groups += 1
            previous_group = group_dict[i]
    
    actual_unique_groups = len(group_s.unique())

    if parsed_groups == actual_unique_groups:
        return
    else:
        pass
    
    previous_group = ''
    parsed_groups = 0
    parsed_group_list = []
    repeated_groups = []
    
    for i in phenotype_df.index:
        current_group = group_dict[i]
        
        if current_group != previous_group:
            parsed_groups += 1
            
            if current_group in parsed_group_list:
                repeated_groups.append(current_group)
            
            parsed_group_list.append(current_group)
            previous_group = current_group

    unique_repeated_groups = set(repeated_groups)

    group_s_filtered = group_s[~group_s.isin(unique_repeated_groups)]

    genes_to_remove = [gene for gene in phenotype_df.index if group_dict[gene] in unique_repeated_groups]

    exp_filtered_df = pd.DataFrame(exp[~exp.iloc[:, 3].isin(genes_to_remove)])
    

    # verify sort order after filtering
    group_dict_filtered = group_s_filtered.to_dict()
    previous_group = ''
    parsed_groups = 0

    for i in phenotype_df.index:
        if i in group_dict_filtered:
            if group_dict_filtered[i] != previous_group:
                parsed_groups += 1
                previous_group = group_dict_filtered[i]
        else:
            pass


    group_s_filtered.to_csv(phenotype_groups_sorted_filtered, sep='\t', header=False)

    exp_filtered_df.to_csv(leafcutter_peer_bed_filtered, sep='\t', index=False)
    subprocess.run(['bgzip', leafcutter_peer_bed_filtered])

    try:
        subprocess.run(['tabix', '-p', 'bed', f'{leafcutter_peer_bed_filtered}.gz'], check=True)
    except subprocess.CalledProcessError as e:
        pass

def run_tensorqtl_perm():

    if os.path.exists(permutation_dir):
        pass
    else:
        os.makedirs(permutation_dir)

    perm_prefix = os.path.join(permutation_dir, prefix)

    exp = pd.read_csv(f'{leafcutter_peer_bed}', compression='gzip', sep='\t')
    covariates_df = pd.read_csv(covariates, sep='\t', index_col=0)
    covariates_df[exp.columns[4:]].to_csv(covariates, sep='\t')

    if os.path.exists(phenotype_groups_sorted_filtered) and os.path.exists(f'{leafcutter_peer_bed_filtered}.gz'):
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed_filtered}.gz {perm_prefix} \
            --covariates {covariates} \
            --phenotype_groups {phenotype_groups_sorted_filtered} \
            --mode cis'
    else:
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed} {perm_prefix} \
            --covariates {covariates} \
            --phenotype_groups {phenotype_groups_sorted} \
            --mode cis'

    result = subprocess.run(command, shell=True, capture_output=True, text=True)

    if result.returncode == 0:
        print(result.stdout)
    else:
        print(result.stderr)

def run_tensorqtl_nomi():

    if os.path.exists(nominal_dir):
        pass
    else:
        os.makedirs(nominal_dir)

    nomi_prefix = os.path.join(nominal_dir, prefix)
    
    if os.path.exists(phenotype_groups_sorted_filtered) and os.path.exists(f'{leafcutter_peer_bed_filtered}.gz'):
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed_filtered}.gz {nomi_prefix} \
            --covariates {covariates} \
            --phenotype_groups {phenotype_groups_sorted_filtered} \
            --mode cis_nominal'
    else:
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed} {nomi_prefix} \
        --covariates {covariates} \
        --phenotype_groups {phenotype_groups_sorted} \
        --mode cis_nominal'

    result = subprocess.run(command, shell=True, capture_output=True, text=True)

    if result.returncode == 0:
        print(result.stdout)
    else:
        print(result.stderr)

def run_tensorqtl_indep():

    if os.path.exists(independent_dir):
        pass
    else:
        os.makedirs(independent_dir)

    indep_prefix = os.path.join(independent_dir, prefix)
    
    if os.path.exists(phenotype_groups_sorted_filtered) and os.path.exists(f'{leafcutter_peer_bed_filtered}.gz'):
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed_filtered}.gz {indep_prefix} \
        --covariates {covariates} \
        --phenotype_groups {phenotype_groups_sorted_filtered} \
        --cis_output {cis_qtl} \
        --mode cis_independent'
    else:
        command = f'python3 -m tensorqtl {plink_prefix_path} {leafcutter_peer_bed} {indep_prefix} \
        --covariates {covariates} \
        --phenotype_groups {phenotype_groups_sorted} \
        --cis_output {cis_qtl} \
        --mode cis_independent'

    result = subprocess.run(command, shell=True, capture_output=True, text=True)

    if result.returncode == 0:
        print(result.stdout)
    else:
        print(result.stderr)

def process_chromosome(CHR, sGene, nominal_dir, prefix):
    
    file_path = f"{nominal_dir}/{prefix}.cis_qtl_pairs.{CHR}.parquet"
    if not os.path.exists(file_path):
        return pd.DataFrame()

    pval_threshold = pd.read_csv(sGene, sep='\t')
    eqtls_lr = pd.read_parquet(file_path)

    eqtls_lr = eqtls_lr[eqtls_lr['phenotype_id'].isin(pval_threshold['phenotype_id'])]
    eqtls_lr = eqtls_lr[~eqtls_lr['pval_nominal'].isnull()]

    genes = eqtls_lr['phenotype_id'].unique()
    
    dataSig_tmp = pd.DataFrame(columns=['phenotype_id', 'variant_id', 'start_distance', 'af', 'ma_samples', 'ma_count', 'pval_nominal', 'slope', 'slope_se'])

    for gene in tqdm(genes, desc=f"Processing genes for chromosome {CHR}"):
        eqtls_gene = eqtls_lr[eqtls_lr['phenotype_id'] == gene]
        infogene = pval_threshold[pval_threshold['phenotype_id'] == gene]
        
        if infogene['is_sGene'].values[0] == True:
            p_cutoff = infogene['pval_nominal_threshold'].values[0]
            idx_eSNP = eqtls_gene['pval_nominal'] < p_cutoff
            if idx_eSNP.sum() > 0:
                dataSig_tmp = pd.concat([dataSig_tmp, eqtls_gene[idx_eSNP]])

    return dataSig_tmp

def gogogo():
    
    if os.path.exists(result_dir):
        pass
    else:
        os.makedirs(result_dir)

    # Prepare arguments for multiprocessing
    args_list = [(CHR, sGene, nominal_dir, prefix) for CHR in range(1, 19)]

    # Use multiprocessing to process chromosomes in parallel using starmap
    with Pool(processes=18) as pool:
        results = pool.starmap(process_chromosome, args_list)
        
    results = [res for res in results if not res.empty]

    # Combine results from all chromosomes
    if results:
        dataSig = pd.concat(results)
    
        # Save the combined results to a file
        output_file = f"{result_dir}/{prefix}.cis_qtl_pairs.significant.txt"
        dataSig.to_csv(output_file, sep='\t', index=False)

        # Compress the output file
        with open(output_file, 'rb') as f_in:
            with gzip.open(f"{output_file}.gz", 'wb') as f_out:
                f_out.writelines(f_in)
    else:
        pass

def delete_files_with_prefix():
    file_patterns = [
        f'{peer_pca_dir}/{prefix}_geno*',
        f'{peer_pca_dir}/{prefix}_geno_filtered*',
        f'{peer_pca_dir}/keep_ID.txt'
    ]
    
    for pattern in file_patterns:
        files = glob.glob(pattern)
        for file in files:
            if f'{prefix}_geno_filtered' in pattern and file.endswith('.gds'):
                continue

            if os.path.exists(file):
                os.remove(file)
            else:
                pass


##############################bam to alternative splicing###################################

start_time = datetime.now()

bam_to_AS()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)

##################################peer and pca###############################################

start_time = datetime.now()

peer_pca()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)


start_time = datetime.now()

sort_and_write_group_file()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)


start_time = datetime.now()

filter_phenotype_files()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)

###################################TensorQTL permutation####################################

start_time = datetime.now()

run_tensorqtl_perm()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)

####################################TensorQTL nominal#######################################

start_time = datetime.now()

run_tensorqtl_nomi()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)

##################################TensorQTL independent#####################################

start_time = datetime.now()

run_tensorqtl_indep()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)

#####################################sGene_detection########################################

start_time = datetime.now()

command = f'Rscript /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/2_Code/sGene_detection.R  --file_perm {cis_qtl} --file_output  {sGene} --fdr_thresholds 0.05'

result = subprocess.run(command, shell=True, capture_output=True, text=True)

if result.returncode == 0:
    print(result.stdout)
else:
    print(result.stderr)

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)

######################################extract###############################################

start_time = datetime.now()

gogogo()

end_time = datetime.now()
duration = end_time - start_time
hours, remainder = divmod(duration.total_seconds(), 3600)
minutes, seconds = divmod(remainder, 60)




