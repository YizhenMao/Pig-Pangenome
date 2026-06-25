
import numpy as np
import pandas as pd
from collections import defaultdict
import sys
import os
import time
import tensorqtl
from tensorqtl import genotypeio, cis, trans, post
from genotypeio import PlinkReader
from susie import map_loci
# -------------------------------

# -------------------------------
tissues = [
    "D"
]
base_dir = "eQTL/NEW"
output_dir = os.path.join(base_dir, "Susier/results")
os.makedirs(output_dir, exist_ok=True)

# -------------------------------
# -------------------------------
for tissue in tissues:
    print(f"\nProcessing brain tissue: {tissue}")
    
    # -------------------------------
    eqtl_file = os.path.join(base_dir, "3_maf0.05_result/independent_result",
                             f"{tissue}.cis_independent_qtl.txt")
    eqtl_df = pd.read_csv(eqtl_file, sep="\t")
    

    tmp = eqtl_df['variant_id'].str.split("_", expand=True)
    eqtl_df['chr'] = tmp[0]
    eqtl_df['pos'] = tmp[1].astype(int)
    
    # locus_df
    locus_df = eqtl_df[['phenotype_id', 'chr', 'pos']].copy()
    
    # -------------------------------
    # -------------------------------
    plink_prefix = os.path.join(base_dir, "1_raw_results", tissue, tissue)
    pr = PlinkReader(plink_prefix)
    genotype_df = pr.load_genotypes()
    variant_df = pr.bim.set_index('snp')[['chrom', 'pos']]
    
    # -------------------------------
    # -------------------------------
    expr_file = os.path.join(base_dir, "1_raw_results", tissue, "cov/bed",
                             f"{tissue}.expr_tmm_inv.bed.gz")
    expr_df = pd.read_csv(expr_file, sep="\t")
    phenotype_df = expr_df.iloc[:, 4:]
    phenotype_df.index = expr_df['gene_id']
    
    # -------------------------------
    # -------------------------------
    cov_file = os.path.join(base_dir, "1_raw_results", tissue, "cov/covar",
                            f"{tissue}.covariates.txt")
    cov_df = pd.read_csv(cov_file, sep="\t", index_col=0)
    covariates_df = cov_df.T
    
    # -------------------------------
    # -------------------------------
    samples = list(set(genotype_df.columns) & set(phenotype_df.columns) & set(covariates_df.index))
    samples = sorted(samples)
    
    genotype_df = genotype_df[samples]
    phenotype_df = phenotype_df[samples]
    covariates_df = covariates_df.loc[samples]
    
    # -------------------------------
    # SuSiE fine-mapping
    # -------------------------------
    summary, res = map_loci(
        locus_df,
        genotype_df,
        variant_df,
        phenotype_df,
        covariates_df,
        window=1000000,   # ±1Mb
        L=10,
        coverage=0.95,
        min_abs_corr=0.5
    )
    
    summary_file = os.path.join(output_dir, f"{tissue}_susie_summary.csv")
    summary.to_csv(summary_file, index=False)
    
    high_pip = summary[summary['pip'] > 0.8]
    high_pip_file = os.path.join(output_dir, f"{tissue}_susie_summary_0.8PIP.csv")
    high_pip.to_csv(high_pip_file, index=False)
    
    print(f"Saved: {summary_file} and {high_pip_file}")
