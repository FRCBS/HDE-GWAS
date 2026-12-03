
library(tidyverse)
library(data.table)


## Extract pQTL data for blood donor GWAS lead SNPs

## requires folders data/ results/pQTL/ and tmp/ in the working dir

## -----------------------------------------------
## SNPs
## -----------------------------------------------

# read in data
#Susie99 <- read_tsv("~/path/Susie_FM_summary99.tsv")
#SNPsforpQTL <- read_tsv("~/path/SNPsforpQTL.tsv")

# select snps with p-value less than 5e-08
#SNPsforpQTL <- filter(Susie99, p<5e-08)
# check secondary hits in regions and erase the secondary hit in a region if bf log10 is less than 2

# take SNP information column from Susie99 result file
#SNPsforpQTL <- SNPsforpQTL %>%
#select(rsid)

# chr6 for pQTL analysis
#summary_chr6_additive_T1D <- read_tsv("~/proj/GWAS_blooddonor_vs_FinnGen/results/GWAS/SummaryStatistics/R12/regenie_chr6_T1D.tsv")

# take the lead SNP from each GWAS peak (summary_chr6_additive_T1D)
# function for finding lead snps
#find_lead_snips_2 <- function(tmp, radius=1e6, plimit=5e-8) {
  
#  find_lead_snips_best <- function(x) {
#    # x <- filter(dat, chr==3, p<plimit)
#    map_dfr(seq(1, x$bp[nrow(x)], by=radius), function(i) {
#      res <- filter(x, bp < i+radius, bp > i-radius)
#      res[which.min(res$p), ] 
#    }) %>% distinct %>% return()
#  }
  
  # tmp <- dat; plimit <- 1e-2
#  tmp %>% .$chr %>% unique %>% map_dfr(function(z) {
#    res <- filter(tmp, chr==z, p<plimit) 
#    if(nrow(res)>0) find_lead_snips_best(res)
#  }) %>% return()
  
#}

# chr6 leads
#chr6_leads <- find_lead_snips_2(summary_chr6_additive_T1D, 1e6, 5e-8) %>% rename(gene = gene_most_severe)

# combine the two data frames
#SNPsforpQTL <- bind_rows(SNPsforpQTL, chr6pQTL)

# add HLA lead snp from additive GWAS chr6_32636375_A_G
#HLAleadSNP <- as.data.frame("chr6_32636375_A_G")
#colnames(HLAleadSNP)[1] <- "rsid"
#SNPsforpQTL <- bind_rows(SNPsforpQTL, HLAleadSNP)

### ### ###
# read and format target snps
#snps <- fread('/path/SNPsforeQTL.tsv', data.table=F)
snps <- data.frame(SNPsforpQTL, str_split_fixed(SNPsforpQTL$rsid, '_', 4))
snps$X1 <- gsub('chr', '', snps$X1) 
snps <- mutate(snps, across(X1:X2, as.numeric)) %>% arrange(X1, X2)

# write tabix regions file
fwrite(snps[, c('X1', 'X2', 'X2')], "~/path/BD_GWAS_regions", sep='\t', col.names=F)


## --------------------------------------------------------------------
## Olink data
## --------------------------------------------------------------------

# probe map
olink.pmap <- fread('/path/Olink.txt', 
                    data.table=F)
# list olink pQTL files
ls.olink <- list.files('/path/Olink/pQTL', 'gz$', full.names=T)
ls.olink.names <- list.files('/path/Olink/pQTL', 'gz$') %>% 
  gsub('.txt.gz', '', .)

# extract pQTL data from the SNPs to tmp/
map(1:length(ls.olink), function(i) {
  system(paste0("tabix -R path/BD_GWAS_regions ", ls.olink[i], " > tmp/", ls.olink.names[i], "_BD.txt"))
}) %>% invisible()

# collect results from tmp/
ls.olink.res <- list.files('tmp', 'Olink', full.names=T)
ls.olink.res.gene <- list.files('tmp', 'Olink') %>% str_split_fixed(., '_', 4) %>% .[, 2]
olink.res <- map2(ls.olink.res, ls.olink.res.gene, function(x, y) {
  out <- fread(x, data.table=F, header=F)
  colnames(out) <- c('CHR', 'POS', 'ID', 'REF',	'ALT', 'ALT_FREQ', 'BETA', 'SE', 'T_STAT', 'P',	'LOG10_P', 'N')
  out$GENE <- y
  out %>% return
}) %>% do.call(rbind, .)
olink.res$FDR_BY <- p.adjust(olink.res$P, method='BY')
fwrite(olink.res, '~/path/Olink_BD.tsv', sep='\t')


## --------------------------------------------------------------------
## Somascan data
## --------------------------------------------------------------------

# probe map from 0808
somasc.pmap <- fread('/path/Somascan/probe_map.tsv',
                     data.table=F)

# list somascan pQTL files
ls.somasc <- list.files('/path/Somascan/pQTL', 'gz$', 
                        full.names=T)
ls.somasc.names <- list.files('/path/Somascan/pQTL', 'gz$') %>% 
  gsub('.txt.gz', '', .) %>% paste0('Soma_', .)

# extract pQTL data from the SNPs to tmp/
map(1:length(ls.somasc), function(i) {
  system(paste0("tabix -R path/BD_GWAS_regions ", ls.somasc[i], " > tmp/", ls.somasc.names[i], "_BD.txt"))
}) %>% invisible()

# collect results from tmp/
ls.somasc.res <- list.files('tmp', 'Soma', full.names=T)
ls.somasc.res.gene <- list.files('tmp', 'Soma') %>% str_split_fixed(., '_', 4) %>% .[, 2]
somasc.res <- map2(ls.somasc.res, ls.somasc.res.gene, function(x, y) {
  out <- fread(x, data.table=F, header=F)
  colnames(out) <- c('CHR', 'POS', 'ID', 'REF',	'ALT', 'ALT_FREQ', 'BETA', 'SE', 'T_STAT', 'P', 'LOG10_P', 'N')
  out$GENE <- y
  out %>% return
}) %>% do.call(rbind, .)
somasc.res <- left_join(somasc.res, somasc.pmap[, c('geneName', 'AptName')], by=c('GENE'='AptName'))
somasc.res$FDR_BY <- p.adjust(somasc.res$P, method='BY')

