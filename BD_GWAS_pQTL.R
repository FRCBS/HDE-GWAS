
library(tidyverse)
library(data.table)


## Extract pQTL data for blood donor GWAS lead SNPs

## requires folders data/ results/pQTL/ and tmp/ in the working dir

#data <- "~/proj/GWAS_blooddonor_vs_FinnGen/data/pQTL/" #not working, hence used the whole path instead
tmp <- "~/proj/GWAS_blooddonor_vs_FinnGen/tmp/"

## -----------------------------------------------
## SNPs
## -----------------------------------------------

# take all the snps from Susie 99 result file, n=46 snps
# additionally take lead snps from T1D adjusted chr6 association analysis
# also take additive GWAS chr6 lead snp 6:32636375 as this is rather interesting snp (according 
# to HLA analyses and eQTL database, it seems to tag several autoimmune HLA haplotypes)

# read in data
#Susie99 <- read_tsv("~/proj/GWAS_blooddonor_vs_FinnGen/results/Finemapping/Susie_FM_summary99.tsv")
#SNPsforpQTL <- read_tsv("~/proj/GWAS_blooddonor_vs_FinnGen/data/pQTL/SNPsforpQTL.tsv")

# select snps with p-value less tha 5e-08
#SNPsforpQTL <- filter(Susie99, p<5e-08)
# check secondary hits in regions
#dim(SNPsforpQTL[duplicated(SNPsforpQTL$region),])[1] # 2
#table(SNPsforpQTL$region)
# hence, we know that chr1:23735176-28587829 and chr3:17217009-20217009 have more than one hit
# erase the secondary hit in a region if bf log10 is less than 2
#secondary <- filter(SNPsforpQTL, region=="chr1:23735176-28587829" | region=="chr3:17217009-20217009")
# chr3_18706950_A_AC log10 bf 1.04, erase this from the SNPsforpQTL
#SNPsforpQTL <- SNPsforpQTL %>%
#  filter(rsid != "chr3_18706950_A_AC")


# take SNP information column from Susie99 result file
#SNPsforpQTL <- SNPsforpQTL %>%
#select(rsid)

# chr6 for pQTL analysis
#summary_chr6_additive_T1D <- read_tsv("~/proj/GWAS_blooddonor_vs_FinnGen/results/GWAS/SummaryStatistics/R12/regenie_bd_vs_FG_chr6_additive_noBATCH_T1D_R12.tsv")

# change column names in order the function below to function
#colnames(summary_chr6_additive_T1D)[1] <- "chr"
#colnames(summary_chr6_additive_T1D)[2] <- "bp"
#colnames(summary_chr6_additive_T1D)[5] <- "p"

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

#chr6pQTL <- as.data.frame(paste(chr6_leads$chr, chr6_leads$bp, chr6_leads$ref, chr6_leads$alt, sep="_"))
#colnames(chr6pQTL)[1] <- "rsid"
#chr6pQTL$rsid <- sub("^","chr",chr6pQTL$rsid)
#chr6pQTL <- chr6pQTL[-c(1,6),,drop=FALSE] # as the data frame only has one column, you need to add drop=FALSE

# combine the two data frames
#SNPsforpQTL <- bind_rows(SNPsforpQTL, chr6pQTL)

# add HLA lead snp from additive GWAS chr6_32636375_A_G
#HLAleadSNP <- as.data.frame("chr6_32636375_A_G")
#colnames(HLAleadSNP)[1] <- "rsid"
#SNPsforpQTL <- bind_rows(SNPsforpQTL, HLAleadSNP)

# save file
#write_tsv(SNPsforpQTL, "~/proj/GWAS_blooddonor_vs_FinnGen/data/pQTL/SNPsforpQTL.tsv")

# SNPsforpQTL.tsv uploaded to red /finngen/red/SNPsforpQTL.tsv

### ### ###
# read and format target snps
#snps <- fread('/finngen/red/SNPsforeQTL.tsv', data.table=F)
snps <- data.frame(SNPsforpQTL, str_split_fixed(SNPsforpQTL$rsid, '_', 4))
snps$X1 <- gsub('chr', '', snps$X1) 
snps <- mutate(snps, across(X1:X2, as.numeric)) %>% arrange(X1, X2)

# write tabix regions file
fwrite(snps[, c('X1', 'X2', 'X2')], "~/proj/GWAS_blooddonor_vs_FinnGen/data/pQTL/BD_GWAS_regions", sep='\t', col.names=F)


## --------------------------------------------------------------------
## Olink data
## --------------------------------------------------------------------

# probe map
olink.pmap <- fread('/finngen/library-green/omics/proteomics/release_2023_10_11/data/Olink/all_gene_info.txt', 
                    data.table=F)
# list olink pQTL files
ls.olink <- list.files('/finngen/library-green/omics/proteomics/release_2023_08_08/data/Olink/pQTL', 'gz$', full.names=T)
ls.olink.names <- list.files('/finngen/library-green/omics/proteomics/release_2023_08_08/data/Olink/pQTL', 'gz$') %>% 
  gsub('.txt.gz', '', .)

# extract pQTL data from the SNPs to tmp/
map(1:length(ls.olink), function(i) {
  system(paste0("tabix -R data/pQTL/BD_GWAS_regions ", ls.olink[i], " > tmp/", ls.olink.names[i], "_BD.txt"))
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
fwrite(olink.res, '~/proj/GWAS_blooddonor_vs_FinnGen/results/pQTL/Olink_BD.tsv', sep='\t')


## --------------------------------------------------------------------
## Somascan data
## --------------------------------------------------------------------

# probe map from 0808
somasc.pmap <- fread('/finngen/library-green/omics/proteomics/release_2023_08_08/data/Somascan/probe_map.tsv',
                     data.table=F)

# list somascan pQTL files
ls.somasc <- list.files('/finngen/library-green/omics/proteomics/release_2023_10_11/data/Somascan/pQTL', 'gz$', 
                        full.names=T)
ls.somasc.names <- list.files('/finngen/library-green/omics/proteomics/release_2023_10_11/data/Somascan/pQTL', 'gz$') %>% 
  gsub('.txt.gz', '', .) %>% paste0('Soma_', .)

# extract pQTL data from the SNPs to tmp/
map(1:length(ls.somasc), function(i) {
  system(paste0("tabix -R data/pQTL/BD_GWAS_regions ", ls.somasc[i], " > tmp/", ls.somasc.names[i], "_BD.txt"))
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
fwrite(somasc.res, '~/proj/GWAS_blooddonor_vs_FinnGen/results/pQTL/SomaScan_BD.tsv', sep='\t')



