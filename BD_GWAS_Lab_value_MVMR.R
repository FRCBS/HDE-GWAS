
## --------------------------------------------------------------------
## MultiVariable Mendelian Randomization for 
## Kanta lab value exposures with blood donor GWAS as outcome
## --------------------------------------------------------------------

library(MVMR)
library(tidyverse)
library(data.table)

# Harvest SNPs that are genome-wide signif. for atleast one Kanta
# Limit to Kanta that are well-predicted with F-statistic > 5
# From genome-wide signif. SNPs retain those that have F-stat > 5

# Evaluate whether thse SNPs can conditionally predict the kanta exposures
# Compute conditional F-stat, Fts. If small, risk of weak instr. bias
# Best Fts with a model that takes one from each group 
# If best Fts are moderate, use robust weak instr. estimator


## --------------------------------------------------------------------
## Step 1
## Select Kanta data and SNPs, compute covar matrix
## --------------------------------------------------------------------

## select Kanta endpoints for MVMR targets
kanta.res <- fread2('results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled_annot_v2.tsv') %>% 
  filter(Signif == 'Significant')
kanta.targets <- kanta.res$Group %>% unique %>% map_dfr(function(x) {
  tmp <- kanta.res %>% filter(Group == x) %>% arrange(1/PropMed) %>% 
    head(1) %>% .[, c('Name', 'Variable', 'Group')]
})
kanta.desc <- fread2('/finngen/library-green/lab_values/gwas_release_2025_3_10/analysis_documentation/Kanta_labs_GWAS_results_v2_summary.txt')
# kanta.desc[grepl('thyroxine', kanta.desc$phenostring, ignore.case = T), ]
omopids <- c('3013707', '3027945', '3004410', '3018677', '3001308', '3026910', '3019550', '3008486')
kanta.targets$OMOPID <- omopids

## Select genome-wide signif, Fstat>5 predictor SNPs from selected Kanta GWAS
ls.kanta <- list.files('/finngen/library-green/lab_values/gwas_release_2025_3_10/finemap/summary',
                       'USIE.cred.summary.tsv$', full.names = T)
ls.kanta.id <- str_split_fixed(ls.kanta, '/', 8) %>% .[, 8] %>% 
  gsub('.SUSIE.cred.summary.tsv', '', .)
ls.kanta <- ls.kanta[match(kanta.targets$OMOPID, ls.kanta.id)]
kanta.desc <- kanta.desc[match(kanta.targets$OMOPID, kanta.desc$OMOPID), ]

# read and filter sum stat files
kanta.sumstats <- map_dfr(1:length(ls.kanta), function(i) {
  tmp <- fread2(ls.kanta[i]) %>% filter(p < 5e-8) %>% 
    mutate(sebeta = sd / sqrt(kanta.desc$N_total[i])) %>% 
    mutate(Fstat = (beta^2)/(sebeta^2)) %>% filter(Fstat > 5) %>% 
    rename(ID = rsid) %>% 
    arrange(p)
  data.frame(kanta.targets[i, ], tmp)
}) 
kanta.sumstats$Name %>% table
kanta.sumstats %>% group_by(Name) %>% summarise(n = n()) %>% 
  fwrite('results/BD_GWAS/kanta.mvmr_numinstruments.tsv', sep = '\t', quote = F)

# extract all instrument SNPs from each exposure
all.instruments <- kanta.sumstats$ID %>% unique

ls.kanta <- list.files('/finngen/library-green/lab_values/gwas_release_2025_3_10/summary_stats', 
                       '.gz$', full.names = T)
ls.kanta.id <- str_split_fixed(ls.kanta, '/', 7) %>% .[, 7] %>% 
  gsub('.gz', '', .)
ls.kanta <- ls.kanta[match(kanta.targets$OMOPID, ls.kanta.id)]

kanta.sumstats2 <- map_dfr(1:length(ls.kanta), function(i) {
  tmp <- fread2(ls.kanta[i]) %>%
    rename('chrom' = '#chrom') %>% 
    mutate(ID = paste0('chr', chrom, '_', pos, '_', ref, '_', alt)) %>% 
    filter(ID %in% all.instruments)
  data.frame(kanta.targets[i, ], tmp)
}) 
kanta.sumstats2$Name %>% table
kanta.sumstats2$Expo <- kanta.sumstats2$Variable %>% gsub('_GeomMean', '', .) %>% 
  gsub('_', '', .) # short exposure name


## --------------------------------------------------------------------
## Step 2
## SNP-outcome and SNP-Exposure assoc data  
## --------------------------------------------------------------------

# Outcome GWAS data 
bd <- fread('/finngen/red/clancjo/Finemapping/BloodDonor.gz', 
            data.table = F) %>% 
  mutate(ID = paste0('chr', rsids)) %>% 
  filter(ID %in% kanta.sumstats$ID)
bd %>% dim

# collect beta and se for SNP-exposure and SNP-outcome GWAS
summary.dat <- kanta.sumstats2$Expo %>% unique() %>% map(function(x) {
  tmp <- filter(kanta.sumstats2, Expo ==x) %>% 
    dplyr::select(c(beta, sebeta, ID))
  colnames(tmp) <- c(paste(x, '_beta'), paste(x, '_se'), 'SNP')
  tmp
}) %>% Reduce(inner_join, .)
# add BD outcome GWAS
summary.dat <- bd %>% dplyr::select(c(beta, sebeta, ID)) %>% 
  rename(BD_beta = beta, BD_se = sebeta, SNP = ID) %>% 
  inner_join(summary.dat, .)
summary.dat %>% head
summary.dat <- summary.dat[, c(1,2, 4:ncol(summary.dat), 3)]
summary.dat %>% head
summary.dat %>% dim # 1730

fwrite(summary.dat, 'data/BD_GWAS/mvmr_summary_data.tsv', sep = '\t', quote = F)


## --------------------------------------------------------------------
## Step 3 
## Compute covariance matrices for 
## SNP-Kanta exposures and SNP-outcome BD from indiv. data
## --------------------------------------------------------------------

?snpcov_mvmr()

# extract instrument SNP allele dosage data
summary.dat$SNP %>% unique %>% length
write(summary.dat$SNP, 'tmp/snp.list', ncolumns = 1)
system(paste0('plink2 --bfile /finngen/library-red/finngen_R12/genotype_plink_3.0/data/finngen_R12 ',
              '--extract tmp/snp.list --recode A --out data/genotypes/BD_GWAS_instruments'))
inst.dos <- fread2('data/genotypes/BD_GWAS_instruments.raw')[, -c(1,3:6)]
summary.dat <- summary.dat %>% filter(SNP %in% (colnames(inst.dos)[-1] %>% gsub('_[A-Z]+$', '', .)))
# update summary data matrix
fwrite(summary.dat, 'data/BD_GWAS/mvmr_summary_data.tsv', sep = '\t', quote = F)
summary.dat %>% dim
#
colnames(inst.dos)[-1] <- colnames(inst.dos)[-1] %>% gsub('_[A-Z]+$', '', .)
match(summary.dat$SNP, colnames(inst.dos)[-1])

# exposure data
kanta <- fread2('data/BD_GWAS/Kanta_cleaned.tsv')
kanta <- kanta %>% dplyr::select(c(IID, kanta.targets$Variable))
match(kanta.targets$Variable, colnames(kanta)[-1])
tmp <- inner_join(kanta, inst.dos)
tmp %>% dim
tmp <- tmp %>% na.omit
# SNP cov mat
snpcov <- snpcov_mvmr(tmp[, 10:ncol(tmp)], tmp[, 2:9])
# expo covar mat
?phenocov_mvmr
phenocov <- phenocov_mvmr(tmp[, 2:9] %>% cor, summary.dat[, c(2,4,6,8,10,12,14,16)])


## --------------------------------------------------------------------
## Step 4 
## Format summary data
## --------------------------------------------------------------------

?format_mvmr
summary.dat.f <- format_mvmr(summary.dat[, seq(1, 15, by = 2)],
                             summary.dat[, 17],
                             summary.dat[, seq(2, 16, by = 2)],
                             summary.dat[, 18],
                             summary.dat[, 19])

## --------------------------------------------------------------------
## Step 5 
## Tests
## --------------------------------------------------------------------

# Test for weak instruments
?strength_mvmr
strength <- strength_mvmr(summary.dat.f, phenocov)
# F-stat threshold is 10
# Exposure 2 and 4 are weak

# Test for horizontal pleiotropy
?pleiotropy_mvmr()
pleiotropy_mvmr(summary.dat.f, phenocov)
# 4504.413 on 1669 DF , p-value: 1.068313e-258


# Estimate causal effects
# estimates the direct effect of each exposure on the outcome
?ivw_mvmr
ivw <- ivw_mvmr(summary.dat.f, phenocov)
fwrite(ivw, 'results/BD_GWAS/MVMR_IVW.tsv', sep = '\t', quote = F)

# Estimates adjusting for weak instruments
?qhet_mvmr()
# running with CI = T takes very long, >24h?
qhet <- qhet_mvmr(summary.dat.f, tmp[, 2:9] %>% cor, CI = T)
# result:
#               Effect Estimates
# Exposure 1     -0.290002234
# Exposure 2     -0.114145633
# Exposure 3     -0.241777806
# Exposure 4      0.047935802
# Exposure 5      0.026932938
# Exposure 6     -0.090734952
# Exposure 7      0.003549324
# Exposure 8     -0.153397635

qhet <- c(-0.290002234,
          -0.114145633,
          -0.241777806,
          0.047935802,
          0.026932938,
          -0.090734952,
          0.003549324,
          -0.153397635)

# write results table
data.frame(kanta.targets, Fstat=t(strength)[, 1], qhet, ivw) %>% 
  rename('beta' = 'Estimate', 'se' = 'Std..Error', 
         'p.value' = 'Pr...t..') %>% 
  mutate(Variable = gsub('_GeomMean', '', Variable)) %>% 
  fwrite('results/BD_GWAS/MVMR_Kanta_results.tsv', sep = '\t', quote = F)
