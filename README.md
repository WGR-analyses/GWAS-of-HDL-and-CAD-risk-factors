\# GWAS of HDL and CAD risk factors



A reproducible genome-wide association study (GWAS) workflow investigating the influence of single-nucleotide polymorphisms (SNPs) on high-density lipoprotein (HDL) levels, as a cardiometabolic risk factor linked to coronary artery disease (CAD). The pipeline performs genotype/phenotype QC, population structure control via PCA, association testing on typed and imputed SNPs, and post-GWAS diagnostics and visualization.





\## Highlights



\- Cohort: 1,401 genotyped individuals with HDL and covariates

\- Genotypes: 861,473 SNPs (PLINK bed/bim/fam), plus imputation on chromosome 16

\- Phenotype: HDL (rank-based inverse normal transformed)

\- Covariates: sex, age, and top 10 genetic PCs

\- QC: SNP-level MAF and call rate, sample-level call rate and inbreeding (F), HWE in CAD controls

\- Structure: LD pruning and PCA with SNPRelate; ancestry checks

\- Association: per-SNP GLM on typed SNPs and snp.rhs.tests for imputed SNPs

\- Diagnostics: Manhattan plot, QQ plots, genomic inflation factor (λ), LD heatmap

\- Notable candidates: CETP locus signals near rs1532625 and rs247617 (suggestive; below Bonferroni threshold)



\## Repository structure



\-  GWAS of HDL and CAD risk factors.pdf

&nbsp; - Final report describing data, methods, QC thresholds, diagnostics, and results.

\- GWAS\_project.Rmd

&nbsp; - Main R Markdown analysis that runs the entire pipeline, generates outputs, and saves results and figures.

\- R files code/

&nbsp; - GWAA.R — wrapper for parallel per-SNP GWAS on typed variants

&nbsp; - GWAS\_ManhattanFunction.R — Manhattan plot utility

&nbsp; - globals.R — shared parameters/utilities

&nbsp; - ztransform.R, rntransform.R — phenotype transformations (incl. rank-based inverse normal)

&nbsp; - estlambda.R — genomic inflation factor and QQ plotting utilities



\## Software requirements



R (≥ 4.1 recommended) with the following packages:

\- snpStats

\- SNPRelate

\- plyr

\- data.table

\- ggplot2

\- tidyverse (for tidyr/purrr/dplyr functionality used in reshaping)

\- jpeg, grDevices



Optional/utility scripts (loaded by source()):

\- R files code/GWAA.R

\- R files code/GWAS\_ManhattanFunction.R

\- R files code/globals.R

\- R files code/ztransform.R

\- R files code/rntransform.R

\- R files code/estlambda.R



\## Analysis flow (what the Rmd does)



\- Load genotype and clinical data

\- SNP QC: remove SNPs with MAF <= 0.01 and call rate < 0.95

\- Sample QC: remove samples with call rate < 0.95 or |F| > 0.1 (observed vs expected heterozygosity)

\- Relatedness: LD-prune and estimate kinship (IBD); optionally remove relateds (threshold 0.1; none removed here)

\- Ancestry/PCA: LD-prune, compute PCs (first 10 used as covariates)

\- HWE: filter SNPs with extreme deviation in CAD controls (p < 1e-6 two-sided z; 1,296 SNPs removed)

\- Phenotype: rank-based inverse normal transform of HDL

\- Typed GWAS: GLM with phenotype ~ SNP + sex + age + PC1–PC10

\- Imputation (chr16 only): 1000G CEU reference; build rules, filter by r2 ≥ 0.7 and MAF ≥ 0.01; association with snp.rhs.tests

\- Post-GWAS:

&nbsp; - Combine typed and imputed results; compute -log10(p)

&nbsp; - Diagnostics: QQ and λ (adjusted vs unadjusted), Manhattan

&nbsp; - LD: compute R^2 matrix and plot heatmap for CETP region

\- Multiple testing: Bonferroni threshold at 5e-8; no SNPs surpass; suggestive signals near CETP



\## Results summary



\- No genome-wide significant associations at α = 5e-8 (Bonferroni across the tested SNPs)

\- Suggestive CETP SNPs (e.g., rs1532625, rs247617) show elevated -log10(p), warranting follow-up

\- QQ plots indicate improved calibration with covariate-adjusted model

\- Genomic inflation factor: λ ~ 1.00 after adjustment, indicating minimal residual stratification

\- LD in CETP region shows expected decay with distance; no artifacts observed



Caveats:

\- Imputation restricted to chromosome 16 due to resource constraints

\- Additive SNP effects modeled independently; potential gene–gene interactions not tested





