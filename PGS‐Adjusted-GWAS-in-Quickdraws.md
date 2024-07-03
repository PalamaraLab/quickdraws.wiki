
# PGS-Adjusted GWAS Option in Quickdraws

## Overview
This documentation provides a step-by-step guide to perform PGS-adjusted GWAS using Quickdraws. The process involves calculating Polygenic Scores (PGS) and then incorporating these scores into the GWAS analysis. The Polygenic Scores (PGS) were generated using PRS-CS software (Ge et al., 2019).

## Requirements
1. **PLINK**: A whole genome association analysis toolset.
2. **Python 3**: For running the script to prepare covariates.
3. **Quickdraws**: The software tool for performing GWAS.
4. **Input Files**:
   - **Phenotype file**: The file containing phenotype data.
   - **PGS files**: Polygenic Risk Score files generated using PRS-CS.
   - **PGEN files**: Path to imputed genotype files.
   - **Covariates file**: File with covariates data.

## Steps to Perform PGS-Adjusted GWAS

### Step 1: Setup Environment
Ensure you have the necessary software and input files ready. You should have PLINK installed and the required Python script (`prep_pgs_covar.py`) for preparing covariates.

### Step 2: Calculate Target-PGS for Each Chromosome
This step involves calculating the PGS for each chromosome using the provided effect size estimates.

```bash
plink="<PATH_TO_PLINK2>"
pheno="<PHENOTYPE_FILE>"
prs="<PATH_TO_PRS_FILES>/${pheno}_pst_eff_a1_b0.5_phiauto_"
pgen_path="<PATH_TO_PGEN_FILES>"
covariates="<COVARIATES_FILE>"

output="<OUTPUT_PATH>/covar.$pheno"

echo "Will work on $pheno"

mkdir -p prs_calculated

# Calculate target-PGS for each chromosome
for C in {1..22}; do
    $plink --score ${prs}chr$C.txt 2 4 6 list-variants variance-standardize     --pfile $pgen_path/ukb_imp_chr${C}_v3     --out prs_calculated/$pheno.chr$C
done
```

### Step 3: Merge Covariates with LOCO-PGS
Run the Python script to merge the covariates with the Leave-One-Chromosome-Out (LOCO) PGS.

```bash
python3 prep_pgs_covar.py -c $covariates -p prs_calculated/$pheno -o $output
```

### Python Script for Merging Covariates with LOCO-PGS
Here's the Python script `prep_pgs_covar.py` used in the above step:

```python
import pandas as pd
import numpy as np
import argparse

print(f"Will generate files with LOCO PGS")

parser = argparse.ArgumentParser(description="Generate LOCO PGS, given chrom-ones, and create a new file with covariates.")
parser.add_argument("--covarFile", "-c", help="file with covariates; if not passed, no covariates are assumed; should be in "FID,IID,C1,C2,..." format and tsv", type=str)
parser.add_argument("--pgsPrefix", "-p", help="prefix for chrom-based PGS, suffix is assumed chrC.sscore")
parser.add_argument("--out", "-o", help="prefix for any files to save")
args = parser.parse_args()

# Read all PGS
df_all = pd.read_csv(f"{args.pgsPrefix}.chr22.sscore", sep='\s+')[['#FID','IID']]
for C in range(1, 23):
    num_vars = pd.read_csv(f"{args.pgsPrefix}.chr{C}.sscore.vars", header=None).shape[0]
    df = pd.read_csv(f"{args.pgsPrefix}.chr{C}.sscore", sep='\s+')
    df_all[C] = df.SCORE1_AVG * num_vars * 2

# Generate the genome-wide PRS
df_all['GW'] = df_all[range(1, 23)].sum(axis=1)

df_cov = pd.read_csv(args.covarFile, sep='	', index_col='FID')
comn = list(set(df_cov.IID).intersection(df_all.IID))
print('Samples available with PGS and covariates:', len(comn))
df_new = df_cov.loc[comn].copy()
df_all = df_all.set_index('#FID', drop=False).loc[comn]

print("Writing new covar files...")
for C in range(1, 23):
    df_new['PGS'] = np.nan
    df_new['PGS'] = (df_all.GW - df_all[C]).values
    df_new.to_csv(f'{args.out}.chr{C}.tab', sep='	', index_label='FID', na_rep='NA')
```

### Step 4: Run GWAS with Quickdraws
After preparing the covariate files with the LOCO-PGS, you can proceed to run GWAS using Quickdraws.

#### Step 1: Estimate Genetic Effects (PGS-Adjusted)
Use spike-and-slab Bayesian linear regression to estimate genetic effects, adjusting for PGS.

```bash
python src/quickdraws_step1.py --out ${output} --hdf5 master.hdf5 --bed ${bed} --phenoFile ${pheno} --covarFile ${output}.chr${chr}.tab --modelSnps maf001.snps --kinship kinship.txt
```

#### Step 2: Calculate and Calibrate Test Statistics
Generate summary statistics for genotype array data.

```bash
python src/quickdraws_step2.py --out ${output} --bed ${bed} --out_step1 ${output} --covarFile ${output}.chr${chr}.tab --unrel_sample_list unrelated_White_British.FID_IID.txt
```

### Summary
This guide provided a detailed process to perform PGS-adjusted GWAS using Quickdraws. Follow the steps to set up the environment, calculate PGS for each chromosome, merge covariates, and finally run the GWAS analysis.

Ensure you have the necessary input files and software tools ready before starting the analysis. This end-to-end documentation should help you perform the PGS-adjusted GWAS efficiently.

### References
- Ge, T., Chen, C.-Y., Ni, Y., Feng, Y.-C. A., & Smoller, J. W. (2019). Polygenic prediction via Bayesian regression and continuous shrinkage priors. Nature Communications, 10(1), 1776. [https://doi.org/10.1038/s41467-019-09718-5](https://doi.org/10.1038/s41467-019-09718-5)
