

## --------------------------------------------------------------------
## bGWAS analysis of BD GWAS using genetically correlated 
## FinnGen endpoints as priors
## --------------------------------------------------------------------

library(devtools)
library(TwoSampleMR)
library(bGWAS)
library(MVMR)
library(readxl)
library(tidyverse)
library(data.table)

# install.packages('/home/ivm/Documents/tmp/R_libs/bGWAS-master', 
#                  repos = NULL, type = 'source')

# Z matrix can be gzipped
# rs,chrm,pos,alt,ref,name1,name2

# read a sumstat for template
sumstat <- fread('/finngen/library-green/finngen_R12/finngen_R12_analysis_data/summary_stats/release/G6_HERATAXIA.gz',
                 data.table = F)
sumstat.basic <- sumstat[, c('rsids', '#chrom', 'pos', 'alt', 'ref')]
rm(sumstat);gc()
colnames(sumstat.basic) <- c('rs', 'chrm', 'pos', 'alt', 'ref')
sumstat.basic <- sumstat.basic[!(sumstat.basic$pos %>% duplicated), ]
sumstat.basic <- sumstat.basic[sumstat.basic$rs != '', ] # remove entries w/o rsID
sumstat.basic$rs <- gsub(',', '_', sumstat.basic$rs, fixed = T)
sumstat.basic %>% dim


# # Z score check
# qnorm(0.01, lower.tail = F)
# zsco <- qnorm(sumstat$pval, lower.tail = F) * ifelse(sumstat$beta < 0, -1, 1)
# qnorm(1e-5, lower.tail = F) # 4.264891


# endpoints with signif. gen. correlation
bd.anno <- read_xlsx('data/BD_GWAS/BD_gcorr.xlsx')
bd.anno$Upper <- bd.anno$rg+1.96*bd.anno$se
bd.anno$Lower <- bd.anno$rg-1.96*bd.anno$se
bd.anno$FDR_BY <- p.adjust(bd.anno$p, method = 'BY')
target.endpoints <- data.frame(
  code = bd.anno %>% filter(FDR_BY < 0.05) %>% arrange(rg) %>% .$phenocode,
  categ = bd.anno %>% filter(FDR_BY < 0.05) %>% arrange(rg) %>% .$phenocode %>% 
    str_split_fixed(., '_', 2) %>% .[, 1]) #
target.endpoints <- target.endpoints %>% filter(!(grepl('INCLAVO', code)))

# extract first and second and third best from each endpoint category
target.endpoints.selected <- target.endpoints %>% filter(categ %in% 
                                                           filter(target.endpoints %>% group_by(categ) %>% 
                                                                    summarise(N=n()), N>4)$categ) %>% 
  .$categ %>% unique %>% map(function(x) {
    # x <- 'D3'
    tmp.code <- target.endpoints %>% filter(categ == x) %>% .$code
    bd.anno %>% filter(phenocode %in% tmp.code) %>% arrange(1/abs(rg)) %>% 
      .$phenocode %>% head %>% .[1] # this ranges from 1 to 3
  }) %>% unlist

# write(target.endpoints.selected, 'results/BD_GWAS/bGWAS_priorlist01', ncolumns = 1)
# write(target.endpoints.selected, 'results/BD_GWAS/bGWAS_priorlist02', ncolumns = 1)
# write(target.endpoints.selected, 'results/BD_GWAS/bGWAS_priorlist03', ncolumns = 1)

# list sum stat files
ls.sum <- list.files('/finngen/library-green/finngen_R12/finngen_R12_analysis_data/summary_stats/release/',
                     'gz$')
# select target phenos only
ls.sum <- ls.sum[(ls.sum %>% gsub('.gz$', '', .)) %in% target.endpoints.selected]

# collect sumstats of target endpoints, compute Z score and join to basic data frame
map(ls.sum, function(x) {
  # x <- ls.sum[1]
  print(x)
  sumstat <- fread(paste0('/finngen/library-green/finngen_R12/finngen_R12_analysis_data/summary_stats/release/', 
                          x), data.table = F)
  sumstat$zsco <- qnorm(sumstat$pval, lower.tail = F) * ifelse(sumstat$beta < 0, -1, 1)
  colnames(sumstat)[14] <- gsub('.gz$', '', x)
  sumstat <- sumstat[!(sumstat$pos %>% duplicated), ]
  sumstat <- sumstat[sumstat$rsids != '', ] # remove entries w/o rsID
  sumstat$rsids <- gsub(',', '_', sumstat$rsids, fixed = T)
  sumstat.basic <<- inner_join(sumstat.basic, sumstat[, c(5, 14)], by = c('rs'='rsids'))
})
fwrite(sumstat.basic, 'data/BD_GWAS/bGWAS/ZMatrix_Full.csv.gz', sep = ',', quote = F)

# MR Z matrix
top.var.ind <- map(6:25, function(x) {
  which(abs(sumstat.basic[, x]) > 4.264891)
}) %>% unlist %>% unique
sumstat.basic.mr <- sumstat.basic[top.var.ind, ]
sumstat.basic.mr %>% dim
fwrite(sumstat.basic.mr, 'data/BD_GWAS/bGWAS/ZMatrix_MR.csv.gz', sep = ',', quote = F)

# avail studies
# studies <- fread('/home/ivm/Documents/tmp/R_libs/bGWAS-master/inst/Data/Z_Matrices/AvailableStudies.tsv', data.table = F)

data.frame(File = sumstat.basic.mr %>% colnames() %>% .[6:25],
           Name = sumstat.basic.mr %>% colnames() %>% .[6:25],
           ID = 1:length(sumstat.basic.mr %>% colnames() %>% .[6:25]),
           Trait = sumstat.basic.mr %>% colnames() %>% .[6:25],
           Consortium = NA,
           Reference = NA,
           Download = NA,
           Remarks = NA,
           N_SNPs = NA,
           N_Instruments = NA) %>% 
  fwrite(., 'data/BD_GWAS/bGWAS/AvailableStudies.tsv', sep = '\t', quote = F, na = 'NA')


# prepare BD sumstat
# A1 = alt
sumstat.basic %>% head
sumstat.basic$ID <- paste0('chr', sumstat.basic$chrm, '_', sumstat.basic$pos, '_',
                           sumstat.basic$ref, '_', sumstat.basic$alt)
sumstat.basic %>% head

# # blood donor gwas
bd <- fread('/finngen/red/clancjo/Finemapping/BloodDonor.gz',
            data.table = F) %>% rename(ID = rsids)
bd$ID <- paste0('chr', bd$ID)
bd <- inner_join(bd, sumstat.basic[, c('ID', 'rs')])
bd$zsco <- qnorm(bd$pval, lower.tail = F) * ifelse(bd$beta < 0, -1, 1)

bd <- bd[, c('rs', 'alt', 'ref', 'zsco', 'beta', 'sebeta')]
colnames(bd) <- c('rs', 'alt', 'ref', 'z', 'beta', 'se')
bd %>% head
intersect(sumstat.basic$rs, bd$rs) %>% length # 19078728

# run bGWAS
bgwas <- bGWAS(name = 'BDrun03', GWAS = bd, Z_matrices = 'data/BD_GWAS/bGWAS')
saveRDS(bgwas, 'results/BD_GWAS/bGWAS_result03.rds')
fwrite(extract_results_bGWAS(bgwas, SNPs = 'significant', results = 'direct'),
       'results/BD_GWAS/bGWAS_result03_SNP_signif_direct.tsv', sep = '\t')

# check results
bgwas <- readRDS('results/BD_GWAS/bGWAS_result01.rds')
extract_results_bGWAS(bgwas, results = 'BF')
extract_results_bGWAS(bgwas, SNPs = 'significant', results = 'direct')
extract_MRcoeffs_bGWAS(bgwas)
coefficients_plot_bGWAS(bgwas)
heatmap_bGWAS(bgwas)

# collect results
# CRR: beta_direct/beta
res.direct <- list(
  fread('results/BD_GWAS/bGWAS_result01_SNP_signif_direct.tsv', data.table = F),
  fread('results/BD_GWAS/bGWAS_result02_SNP_signif_direct.tsv', data.table = F),
  fread('results/BD_GWAS/bGWAS_result03_SNP_signif_direct.tsv', data.table = F)
) %>% Reduce(function(x, y) inner_join(x, y, by = 'rsid') ,.) %>% 
  rename(chr = chrm_UK10K.x, pos = pos_UK10K.x) %>% 
  dplyr::select(-contains('UK10K')) %>% 
  dplyr::select(-c(ref.y, alt.y)) %>% 
  mutate(ID = paste0('chr', chr, '_', pos, '_', ref.x, '_', alt.x))

res.direct %>% tail(10)
res.direct[-c(26:31), ] # remove infinite estimates

# write output without infinites
fwrite(res.direct[-c(26:31), ], 'results/BD_GWAS/bGWAS_results_direct.tsv', sep = '\t', quote = F)

