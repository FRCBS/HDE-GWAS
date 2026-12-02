
# title: "Untitled"
# author: "Jonna Clancy"
# date: "2023-11-06"
# output: html_document

# HLA association analysis for BloodDonor end point
# same covariates as in GWAS


#######################
library(tidyverse)
library(glue)
library(vcfR)
library(data.table)

#######################

#--------------------
# prepare data
#--------------------

# make a phenolist file
pheno_cov <- read_tsv("~/path.gz")
phenolist2 <- pheno_cov %>%
  select(FID,IID,BloodDonor)

write_tsv(phenolist2, "~/path.tsv", col_names = TRUE)

# remove the BloodDonor column from pheno_cov file as the phenotype is in the phenolist2 file
pheno_cov <- pheno_cov %>%
  select(-BloodDonor)


dir <- "/path/data"

## -----------------------------------------------
## 
## plink2 cleaning step for regenie null model
## PLINK v2.00a4LM 64-bit Intel (3 Mar 2023) www.cog-genomics.org/plink/2.0/
## (C) 2005-2023 Shaun Purcell, Christopher Chang GNU General Public Licence v3
## -----------------------------------------------

# with hapmap3 data
cmd <- glue("plink2 --bfile /path/hm3 ",
              "--thin-count 500000 ",
              "--maf 0.1 --mac 100 --geno 0.1 --hwe 1e-15 --mind 0.1 ", 
              "--write-snplist --write-samples --no-id-header ",
              "--out {dir}/Conditional_analysis/qc_pass")
print(cmd)
system(cmd)


## -----------------------------------------------
## regenie step 1: null models
## v3.0.1
## -----------------------------------------------

# with hapmap data
cmd <- glue("regenie3 --step 1 --bed /path/hm3 ",
              "--extract {dir}/Conditional_analysis/qc_pass.snplist --keep {dir}/Conditional_analysis/qc_pass.id ",
              "--phenoFile {dir}/GWAS/phenolist2.tsv --covarFile {dir}/path.gz ",
              "--bt --bsize 1000 --lowmem --lowmem-prefix /tmp/regenie_tmp_preds ",
              "--out {dir}/Conditional_analysis/hm3_step1_basic")
print(cmd)
system(cmd)


## -----------------------------------------------
## regenie step 2: association
## v3.0.1
## -----------------------------------------------

# with hapmap data
cmd <- glue("regenie3 --step 2 --bgen /path/HLA.bgen ",
              "--sample /path/HLA.bgen.sample ",
              "--ref-first --firth --approx --pThresh 0.0001 ",
              "--pred {dir}/Conditional_analysis/hm3_step1_basic_pred.list ",
              "--phenoFile {dir}/phenolist2.tsv --covarFile {dir}/pheno_cov_Regenie.tsv.gz ",
              "--bt --bsize 400 --lowmem --lowmem-prefix tmp/regenie_tmp_step2 ",
              "--out {dir}/Conditional_analysis/HLA_step2_basic")
print(cmd)
system(cmd)

##-----------------------------------------
## Conditioning
##-----------------------------------------

# condition with top snp from additive GWAS
# 6_32636375_A_G

# add the the snp in the covar file in dosage form
rfold <- "~/proj/path/SNPs/"
system(command=paste0("tabix -h  /path/chr6.vcf.gz chr6:32636375-32636375 > ",rfold, "vcf6_32636375"))

vcf6_32636375 <- read.vcfR("~/path/vcf6_32636375")
# edit vcf file
gt1 <- extract_gt_tidy(
  vcf6_32636375,
  format_fields = NULL,
  format_types = TRUE,
  dot_is_NA = TRUE,
  alleles = TRUE,
  allele.sep = "/",
  gt_column_prepend = "gt_",
  verbose = TRUE
)

# 
chr6_32636375_A_G <- gt1 %>%
  select(Indiv, gt_GT) %>%
  mutate(GT = case_when(
            gt_GT == "0|0" ~ "0",
            gt_GT == "0|1" ~ "1",
            gt_GT == "1|0" ~ "1",
            gt_GT == "1|1" ~ "2", 
            TRUE~NA)
         )

colnames(chr6_32636375_A_G)[1] <- "IID"
colnames(chr6_32636375_A_G)[3] <- "chr6_32636375_A_G"
chr6_32636375_A_G <- chr6_32636375_A_G %>%
  select(-gt_GT)

# add FID column as regenie needs it
chr6_32636375_A_G$FID <- chr6_32636375_A_G$IID
# change column order
chr6_32636375_A_G <- chr6_32636375_A_G[,c(3,1,2)]
all(chr6_32636375_A_G$FID == chr6_32636375_A_G$IID)

# combine into pheno_cov file
pheno_cov <- read_tsv("~/path.tsv.gz")
pheno_cov <- left_join(pheno_cov, chr6_32636375_A_G, by = "IID")
write_tsv(pheno_cov, "~/path/pheno_cov_Regenie_chr6_32636375_A_G.tsv.gz", col_names = TRUE)

###################################

# make conditioning list
# write('chr6_32636375_A_G', '~/path/condition.list', ncolumns=1)

# condition analysis step1
cmd <- glue("regenie3 --step 1 --bed /path/hm3 ",
            "--extract {dir}/Conditional_analysis/qc_pass.snplist --keep {dir}/Conditional_analysis/qc_pass.id ",
            "--phenoFile {dir}/path/phenolist2.tsv --covarFile {dir}/path/pheno_cov_Regenie_chr6_32636375_A_G.tsv.gz ",
            "--bt --bsize 1000 --lowmem --lowmem-prefix /tmp/regenie_tmp_preds ",
            "--out {dir}/Conditional_analysis/hm3_step1_6_32636375_A_G")
#print(cmd)
#system(cmd)

### ### ### ### ### ###
# condition

cmd <- glue("regenie3 --step 2 --bgen /path/HLA.bgen ",
            "--sample /path/HLA.bgen.sample ",
            "--ref-first --firth --approx --pThresh 0.0001 ",
            "--pred {dir}/Conditional_analysis/hm3_step1_6_32636375_A_G_pred.list ",
            "--phenoFile {dir}/path/phenolist2.tsv --covarFile {dir}/path/pheno_cov_Regenie_chr6_32636375_A_G.tsv.gz ",
            "--bt --bsize 400 --lowmem --lowmem-prefix tmp/regenie_tmp_step2 ",
            "--out {dir}/Conditional_analysis/HLA_step2_6_32636375_A_G")
print(cmd)                      
system(cmd)

##########################################################################
# condition with DRB1*04:01

# read in HLA results and filter HLA-DRB1 columns
R12_HLA <- read_tsv("/path/HLA_dosages.tsv.gz")
# select DRB1*04:01 dosage values
DRB1_0401 <- R12_HLA %>%
  select("IID", "DRB1*04:01")

# combine into pheno_cov file
pheno_cov <- read_tsv("~/path/pheno_cov_Regenie.tsv.gz")
pheno_cov <- left_join(pheno_cov, DRB1_0401, by = "IID")

# condition analysis step1
cmd <- glue("regenie3 --step 1 --bed /path/hm3 ",
            "--extract {dir}/Conditional_analysis/qc_pass.snplist --keep {dir}/Conditional_analysis/qc_pass.id ",
            "--phenoFile {dir}/path/phenolist2.tsv --covarFile {dir}/path/pheno_cov_Regenie_DRB1_0401.tsv.gz ",
            "--bt --bsize 1000 --lowmem --lowmem-prefix /tmp/regenie_tmp_preds ",
            "--out {dir}/Conditional_analysis/hm3_step1_DRB1_0401")
#print(cmd)
#system(cmd)
### ### ### ### ### ###
# condition

cmd <- glue("regenie3 --step 2 --bgen /path/HLA.bgen ",
            "--sample /path/HLA.bgen.sample ",
            "--ref-first --firth --approx --pThresh 0.0001 ",
            "--pred {dir}/Conditional_analysis/hm3_step1_DRB1_0401_pred.list ",
            "--phenoFile {dir}/path/phenolist2.tsv --covarFile {dir}/path/pheno_cov_Regenie_DRB1_0401.tsv.gz ",
            "--bt --bsize 400 --lowmem --lowmem-prefix tmp/regenie_tmp_step2 ",
            "--out {dir}/Conditional_analysis/HLA_step2_DRB1_0401")
print(cmd)                      
system(cmd)

