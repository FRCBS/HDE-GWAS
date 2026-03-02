
library(tidyverse)
library(data.table)
library(patchwork)
library(ggh4x)
library(ggplotify)
library(ggpubr)
library(readxl)

## Extract pQTL data for blood donor GWAS lead SNPs

## requires folders data/ results/pQTL/ and tmp/ in the working dir


## --------------------------------------------------------------------
## Functions
## --------------------------------------------------------------------

fread2 <- function(x) fread(x, data.table = F)

# qunatile normalization
stdnorm <- function(x) {
  res2 <- rep(NA, length(x))
  not.nas <- !(is.na(x))
  x <- x %>% na.omit
  res <- rank(x, ties.method = "random")
  res <- qnorm(res / (length(x) + 1))
  res2[not.nas] <- res
  res2 %>% return()
}

## --------------------------------------------------------------------
## SNPs
## --------------------------------------------------------------------

# read and format target snps
snps <- fread2('/finngen/red/SNPsforpQTL.tsv')
snps <- data.frame(snps, str_split_fixed(snps$pos, '_', 4))
snps$X1 <- gsub('chr', '', snps$X1)
snps <- mutate(snps, across(X1:X2, as.numeric)) %>% arrange(X1, X2)

# write tabix regions file
fwrite(snps[, c('X1', 'X2', 'X2')], 'data/BD_GWAS_regions', sep='\t', col.names=F)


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
  system(paste0("tabix -R data/BD_GWAS_regions ", ls.olink[i], " > tmp/", ls.olink.names[i], "_BD.txt"))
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
fwrite(olink.res, 'results/pQTL/Olink_BD.tsv', sep='\t')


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
  system(paste0("tabix -R data/BD_GWAS_regions ", ls.somasc[i], " > tmp/", ls.somasc.names[i], "_BD.txt"))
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
fwrite(somasc.res, 'results/pQTL/SomaScan_BD.tsv', sep='\t')



## --------------------------------------------------------------------
## Kanta data
## --------------------------------------------------------------------

## Kanta lab values
k1 <- fread2('data/kanta_filtered_cleaned_geommean.txt.gz')
k2 <- fread2('data/kanta_filtered_cleaned_trended.txt.gz')
colnames(k2)[-1] <- paste0(colnames(k2)[-1], '_trend')
kanta <- full_join(k1, k2, by = 'FINNGENID')
kanta <- data.frame(FID = kanta$FINNGENID,
                    IID = kanta$FINNGENID,
                    kanta %>% dplyr::select(-FINNGENID))
rem <- which(kanta[, -c(1:2)] %>% apply(., 2, sd, na.rm = T)==0) # non-varying
kanta[, -(rem+2)] %>% colnames
kanta <- kanta[, -(rem+2)]
fwrite(kanta, 'data/BD_GWAS/Kanta_cleaned.tsv', sep = '\t', na = 'NA', quote = F)

# write a file for tacome analysis
kanta.tacoma <- fread2('data/BD_GWAS/Kanta_cleaned.tsv') %>% 
  dplyr::select(c(IID, e_mchc_GeomMean, e_mcv_GeomMean,
                  b_hb_GeomMean, b_hkr_GeomMean, b_eryt_GeomMean,
                  s_ferrit_GeomMean, e_retik_GeomMean, e_rdw_GeomMean,
                  ab_hb_met_GeomMean))
kanta.tacoma %>% fwrite('data/BD_GWAS/Kanta_Tacoma.tsv.gz', sep = '\t', quote = F, na = 'NA')

# distribution shapee_mch_GeomMean
kanta %>% dplyr::select(contains('GeomMean')) %>% apply(., 2, hist)
kanta %>% dplyr::select(contains('GeomMean')) %>% apply(., 2, function(x) x %>% log %>% hist)
# quant norm the kanta values
kanta.norm <- kanta %>% dplyr::select(contains('GeomMean')) %>% apply(., 2, stdnorm)
kanta[, grepl('GeomMean', colnames(kanta))] <- kanta.norm
fwrite(kanta, 'data/BD_GWAS/Kanta_cleaned_norm.tsv', sep = '\t', na = 'NA', quote = F)

# extract lead SNP genotypes
# snps <- fread('/finngen/red/SNPsforpQTL.tsv', data.table=F)
system(paste0("plink2 --bfile /finngen/library-red/finngen_R12/genotype_plink_3.0/data/finngen_R12 ",
              "--extract /finngen/red/SNPsforpQTL.tsv ",
              "--make-bed --out data/BD_GWAS/lead_SNPs"))

# plink assoc
system(paste0("plink2 --bfile data/BD_GWAS/lead_SNPs ", 
              "--glm hide-covar --ci 0.95 --mac 500 --covar-variance-standardize ",
              "--remove data/R12_kin.tsv ",
              "--covar data/phenotypes/LP.covars ",
              "--covar-name AGE_AT_DEATH_OR_END_OF_FOLLOWUP, SEXmale, BL_YEAR, PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 ",
              "--pheno data/BD_GWAS/Kanta_cleaned.tsv ", 
              "--out results/BD_GWAS/kanta/kanta_QTL"))

system(paste0("plink2 --bfile data/BD_GWAS/lead_SNPs ", 
              "--glm hide-covar --ci 0.95 --mac 500 --covar-variance-standardize ",
              "--remove data/R12_kin.tsv ",
              "--covar data/phenotypes/LP.covars ",
              "--covar-name AGE_AT_DEATH_OR_END_OF_FOLLOWUP, SEXmale, BL_YEAR, PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 ",
              "--pheno data/BD_GWAS/Kanta_cleaned_norm.tsv ", 
              "--out results/BD_GWAS/kanta/kanta_norm_QTL"))

res <- list.files('results/BD_GWAS/kanta/', 'kanta_norm.*glm', full.names = T, all.files = T) %>% 
  map(function(x) {
    res <- fread(x, data.table = F)
    gene <- gsub('results/BD_GWAS/kanta/kanta_norm_QTL.|.glm.linear', '', x) %>% 
      gsub('.', '-', ., fixed = T) 
    data.frame(res, Molecule = gene, Source = 'Lab') %>% return
  }) %>% do.call(rbind, .)

res %>% filter(P<1e-8)
res %>% filter(P<1e-7, Molecule=='b_hb_GeomMean', BETA>0)

## test
map_dfr(1:100, function(i) {
  dd <- data.frame(Y=rpois(1000, 2)+1) %>% arrange(Y)
  dd$logY <- log2(dd$Y)
  dd$normY <- stdnorm(dd$Y)
  dd$X <- sapply(seq(1, 1.7, length.out=10), function(x) rnorm(100, x)) %>% as.vector
  
  mm1 <- lm(Y ~ X, data= dd) %>% summary %>% coef
  mm1 <- mm1[2, 1]/mm1[2, 2]
  
  mm2 <- lm(logY ~ X, data= dd) %>% summary %>% coef
  mm2 <- mm2[2, 1]/mm2[2, 2]
  
  mm3 <- lm(normY ~ X, data= dd) %>% summary %>% coef
  mm3 <- mm3[2, 1]/mm3[2, 2]
  
  data.frame(Poisson=mm1, Log=mm2, Norm=mm3)
  
}) %>% boxplot


## --------------------------------------------------------------------
## NMR data
## --------------------------------------------------------------------

# plink assoc
system(paste0("plink2 --bfile data/BD_GWAS/lead_SNPs ", 
              "--glm hide-covar --ci 0.95 --mac 500 --covar-variance-standardize ",
              "--remove data/R12_kin.tsv ",
              "--covar data/phenotypes/LP.covars ",
              "--covar-name AGE_AT_DEATH_OR_END_OF_FOLLOWUP, SEXmale, BL_YEAR, PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 ",
              "--pheno data/BG_phewas/NMR_cleaned.tsv ", 
              "--out results/BD_GWAS/NMR/NMR_QTL"))


## --------------------------------------------------------------------
## Somascan & Olink data
## --------------------------------------------------------------------

system(paste0("plink2 --bfile data/BD_GWAS/lead_SNPs ", 
              "--glm hide-covar --ci 0.95 --mac 500 --covar-variance-standardize ",
              "--remove data/R12_kin.tsv ",
              "--covar data/phenotypes/LP.covars ",
              "--covar-name AGE_AT_DEATH_OR_END_OF_FOLLOWUP, SEXmale, BL_YEAR, PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 ",
              "--pheno data/BG_phewas/Soma_cleaned.tsv ", 
              "--out results/BD_GWAS/soma/soma_QTL"))

system(paste0("plink2 --bfile data/BD_GWAS/lead_SNPs ", 
              "--glm hide-covar --ci 0.95 --mac 500 --covar-variance-standardize ",
              "--remove data/R12_kin.tsv ",
              "--covar data/phenotypes/LP.covars ",
              "--covar-name AGE_AT_DEATH_OR_END_OF_FOLLOWUP, SEXmale, BL_YEAR, PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10 ",
              "--pheno data/BG_phewas/Olink_cleaned.tsv ", 
              "--out results/BD_GWAS/olink/olink_QTL"))



## --------------------------------------------------------------------
## Collect QTL results
## --------------------------------------------------------------------


res <- rbind(
  
  list.files('results/BD_GWAS/kanta', 'kanta_norm_QTL.*.glm.linear', full.names = T, all.files = T) %>% 
    map(function(x) {
      res <- fread(x, data.table = F) %>% filter(ERRCODE == '.')
      gene <- gsub('results/BD_GWAS/kanta/kanta_norm_QTL.|.glm.linear', '', x) %>% 
        gsub('.', '-', ., fixed = T) 
      data.frame(res, Molecule = gene, Source = 'Lab') %>% return
    }) %>% do.call(rbind, .),
  
  list.files('results/BD_GWAS/NMR/', 'glm', full.names = T, all.files = T) %>% 
    map(function(x) {
      res <- fread(x, data.table = F) %>% filter(ERRCODE == '.')
      gene <- gsub('results/BD_GWAS/NMR/NMR_QTL.|.glm.linear', '', x) %>% 
        gsub('.', '-', ., fixed = T) 
      data.frame(res, Molecule = gene, Source = 'NMR') %>% return
    }) %>% do.call(rbind, .),
  
  list.files('results/BD_GWAS/soma/', 'glm', full.names = T, all.files = T) %>% 
    map(function(x) {
      res <- fread(x, data.table = F) %>% filter(ERRCODE == '.')
      gene <- gsub('results/BD_GWAS/soma/soma_QTL.|.glm.linear', '', x) %>% 
        gsub('.', '-', ., fixed = T) 
      data.frame(res, Molecule = gene, Source = 'SomaScan') %>% return
    }) %>% do.call(rbind, .),
  
  list.files('results/BD_GWAS/olink/', 'glm', full.names = T, all.files = T) %>% 
    map(function(x) {
      res <- fread(x, data.table = F) %>% filter(ERRCODE == '.')
      gene <- gsub('results/BD_GWAS/olink/olink_QTL.|.glm.linear', '', x) %>% 
        gsub('.', '-', ., fixed = T) 
      data.frame(res, Molecule = gene, Source = 'Olink') %>% return
    }) %>% do.call(rbind, .)
  
)

# clean
remov <- res %>% filter(Source == 'SomaScan') %>% .$Molecule %>% unique %>% .[1:41]
res <- res %>% filter(!(Molecule %in% remov))
res$P <- res$P %>% as.numeric
res$FDR_BY <- p.adjust(res$P, method = 'BY')
colnames(res)[1] <- 'CHR'

# write collected QTL results
fwrite(res, 'results/BD_GWAS/BD_GWAS_SNPs_QTL_2.tsv', sep = '\t')

# check
res <- fread2('results/BD_GWAS/BD_GWAS_SNPs_QTL_2.tsv')
res %>% filter(FDR_BY < 0.05, Molecule=='b_hb_GeomMean', BETA>0)
res %>% filter(FDR_BY < 0.05, ID == 'chr6_26071867_A_C')
res %>% filter(FDR_BY < 0.05, Source == 'Olink')
res %>% filter(FDR_BY < 0.05, Source == 'SomaScan')
res %>% filter(FDR_BY < 0.05, Source == 'Lab')


## --------------------------------------------------------------------
## Plot QTL results
## --------------------------------------------------------------------

# read BD GWAS lead variant results
gwas <- read_xlsx('data/BD_GWAS/Kopio_Tulokset - Blood donor GWAS results.xlsx', sheet = 5, skip = 1)
gwas[, c('rsid', 'in_bd')] %>% head
# pQTL data
qtl <- fread2('results/BD_GWAS/BD_GWAS_SNPs_QTL_2.tsv')
qtl$Molecule <- gsub('results/BD_GWAS/soma//soma_QTL-|results/BD_GWAS/olink//olink_QTL-', '', qtl$Molecule)
# AHSP: less A in BDs, A upregulates AHSP which stabilizes alphaHb
qtl %>% filter(FDR_BY<0.05, Molecule == 'AHSP')
# change QTL direction according to ALT allele
qtl$BETA[qtl$A1 != qtl$ALT] <- qtl$BETA[qtl$A1 != qtl$ALT]*(-1)
# change QTL direction according to enrichment in BD
qtl <- left_join(qtl, gwas[, c('rsid', 'in_bd')], by = c('ID'='rsid'))
qtl$BETA[qtl$in_bd=='less'] <- qtl$BETA[qtl$in_bd=='less']*(-1)
qtl$A1new <- qtl$ALT
qtl$A1new[qtl$in_bd=='less'] <- qtl$REF[qtl$in_bd=='less']
# numbers
filter(qtl, FDR_BY<0.05, Source %in% c('Olink', 'SomaScan'))$Molecule %>% unique %>% length
filter(qtl, FDR_BY<0.05, Source %in% c('Olink', 'SomaScan'))$ID %>% unique %>% length
# STRING GO/pathway data
# pth.all <- readxl::read_xlsx('data/BD_GWAS/Supplementary3_pQTL.xlsx', sheet = 2)
# pth.abo <- readxl::read_xlsx('data/BD_GWAS/Supplementary3_pQTL.xlsx', sheet = 3)
pth.all <- readxl::read_xlsx('data/BD_GWAS/Supplementary_File3.xlsx', sheet = 2)
pth.abo <- readxl::read_xlsx('data/BD_GWAS/Supplementary_File3.xlsx', sheet = 3)

# variant info
tbl2 <- readxl::read_xlsx('data/BD_GWAS/Table2.xlsx', skip = 1)[, 1:2]

# keep olink, somascan
tmp <- filter(qtl, FDR_BY<0.05) %>% dplyr::select(c(ID, ALT, A1new, BETA, Molecule, Source))
tmp <- left_join(tmp, tbl2, by = c('ID'='chr_pos_ref_alt'))
colnames(tmp)[7] <- 'rsID'
tmp$rsID <- paste(tmp$rsID, tmp$A1new, sep = '-')
tmp$ID %>% unique %>% length
tmp$Source %>% unique
tmp <- filter(tmp, Source %in% c('Olink', 'SomaScan'))
tmp$Direction <- ifelse(tmp$BETA>0, 'Increasing', 'Decreasing')
# merge same proteins from somascan
tmp$Molecule <- gsub('-1|2$', '', tmp$Molecule)
# tmp$Molecule <- tmp$Molecule %>% str_split_fixed('-', 2) %>% .[, 2]
tmp <- tmp %>% group_by(Molecule, ID) %>% mutate(beta = max(BETA)) %>% 
  dplyr::select(-c(BETA, Source)) %>% distinct
tmp %>% dim
tmp$Molecule %>% unique %>% length
# divide into 3 parts
tmp$Div <- rep(1:3, length.out = nrow(tmp)) %>% sort
# order by beta
tmp$Molecule <- factor(tmp$Molecule, 
                       tmp %>% group_by(Molecule) %>% summarise(M = sum(beta)) %>% 
                         arrange(M) %>% .$Molecule)
tmp$rsID <- factor(tmp$rsID, 
                 tmp %>% group_by(rsID) %>% summarise(M = n()) %>% arrange(M) %>% .$rsID)

# loop over 2 KESS catagories
pth.all.df <- map_dfr(1:2, function(i) {
  data.frame(tmp %>% filter(Molecule %in%
                              ((pth.all %>% filter(`#category` == 'KEGG') %>%
                                 .[i, 10] %>% str_split(., ',')) %>% .[[1]])
                            ),
             pth.all %>% filter(`#category` == 'KEGG') %>% .[i, 1:3])
})
pth.all.p <- pth.all.df %>% ggplot(aes(rsID, Molecule, fill=beta, color = Direction)) +
  geom_tile(linewidth = 0.2) +
  xlab('') + ylab('') +
  scale_color_manual(values = c('firebrick4', 'darkgreen'), guide = 'none') +
  scale_fill_gradient2(low = 'orangered', mid = 'white', high = 'forestgreen') +
  facet_wrap(term.description~., scales = 'free_y', nrow = 2) +
  force_panelsizes(rows = pth.all.df %>% group_by(term.description) %>% summarise(N=n()) %>% .$N) +
  theme_minimal() +
  theme(panel.grid.major = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = 0.3),
        strip.text = element_text(size = 10, color = 'black'),
        strip.clip = 'off',
        axis.text.x = element_text(angle = 35, size = 7, hjust = 1),
        axis.text.y = element_text(size = 8),
        legend.position = 'top',
        legend.direction = 'horizontal',
        panel.spacing = unit(2.5, 'lines'))
pth.all.p

pth.abo.df <- map_dfr(1:6, function(i) {
  data.frame(tmp %>% filter(Molecule %in% 
                              ((pth.abo %>% filter(`#category` == 'GO Function') %>% 
                                 .[i, 10] %>% str_split(., ',')) %>% .[[1]])
                            )
             ,
             pth.abo %>% filter(`#category` == 'GO Function') %>% .[i, 1:3])
}) %>% filter(term.description != 'Signaling receptor activity') 
pth.abo.df$term.description[
  pth.abo.df$term.description == 'Transmembrane receptor protein tyrosine kinase activity'] <- 
  'Transmembrane receptor protein\ntyrosine kinase activity'
pth.abo.df$term.description[
  pth.abo.df$term.description == 'Transmembrane signaling receptor activity'] <- 
  'Transmembrane signaling\nreceptor activity'

pth.abo.df.1 <- pth.abo.df %>% filter(term.description %in% 
                                        c('Virion binding', 'Transmembrane signaling\nreceptor activity'))
pth.abo.df.2 <- pth.abo.df %>% filter(!(term.description %in% 
                                        c('Virion binding', 'Transmembrane signaling\nreceptor activity')))

pth.abo.p1 <- pth.abo.df.1 %>% 
  ggplot(aes(rsID, Molecule, fill=beta, color = Direction)) + 
  geom_tile(linewidth = 0.2) +
  xlab('') + ylab('') +
  scale_color_manual(values = c('firebrick4', 'darkgreen'), guide = 'none') +
  scale_fill_gradient2(low = 'orangered', mid = 'white', high = 'forestgreen') +
  facet_wrap(term.description~., scales = 'free_y', ncol = 1) +
  force_panelsizes(rows = pth.abo.df.1 %>% group_by(term.description) %>% summarise(N=n()) %>% .$N) +
  theme_minimal() +
  theme(panel.grid.major = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = 0.3),
        strip.text = element_text(size = 10, color = 'black'),
        strip.clip = 'off',
        axis.text.x = element_text(angle = 35, size = 7, hjust = 1),
        axis.text.y = element_text(size = 8),
        legend.position = 'top',
        legend.direction = 'horizontal',
        panel.spacing = unit(3, 'lines'))
pth.abo.p2 <- pth.abo.df.2 %>% 
  ggplot(aes(rsID, Molecule, fill=beta, color = Direction)) + 
  geom_tile(linewidth = 0.2) +
  xlab('') + ylab('') +
  scale_color_manual(values = c('firebrick4', 'darkgreen'), guide = 'none') +
  scale_fill_gradient2(low = 'orangered', mid = 'white', high = 'forestgreen') +
  facet_wrap(term.description~., scales = 'free_y', ncol = 1) +
  force_panelsizes(rows = pth.abo.df.2 %>% group_by(term.description) %>% summarise(N=n()) %>% .$N) +
  theme_minimal() +
  theme(panel.grid.major = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = 0.3),
        strip.text = element_text(size = 10, color = 'black'),
        strip.clip = 'off',
        axis.text.x = element_text(angle = 35, size = 7, hjust = 1),
        axis.text.y = element_text(size = 8),
        legend.position = 'top',
        legend.direction = 'horizontal',
        panel.spacing = unit(1, 'lines'))


pth.p <- pth.all.p + pth.abo.p1 + pth.abo.p2 + plot_layout(widths = c(1, 0.41, 0.41), guides = 'collect') +
  plot_annotation(tag_levels = list(c('a', 'b', ''))) &
  scale_fill_gradient2(low = 'orangered', mid = 'white', high = 'forestgreen', 
                                limits = range(c(pth.all.df$beta, pth.abo.df.1$beta, pth.abo.df.2$beta))) &
  theme(legend.position = 'right',
        legend.direction = 'vertical',
        plot.tag = element_text(size = 14, face = 'bold'),
        legend.box.margin = margin(1,1,1,22))
pth.p  


jpeg('results/BD_GWAS/pQTL_v5.jpg', width=7.8, height=6.4, units='in', res=1000)
pth.p
dev.off()

# plot all proteins
pp2 <- tmp %>% ggplot(aes(rsID, Molecule, fill=beta, color = Direction)) + 
  geom_tile() +
  xlab('') + ylab('') +
  scale_color_manual(values = c('firebrick4', 'darkgreen'), guide = 'none') +
  scale_fill_gradient2(low = 'orangered', mid = 'white', high = 'forestgreen') +
  facet_wrap(~Div, ncol = 3, scales = 'free') +
  theme_minimal() +
  theme(panel.grid.major = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = 0.3),
        strip.text = element_text(size = .001, color = 'white'),
        axis.text.x = element_text(angle = 35, size = 7, hjust = 1),
        axis.text.y = element_text(size = 8),
        #axis.ticks.x = element_line(color = 'black', linewidth = 0.3),
        legend.position = 'top',
        legend.direction = 'horizontal',
        panel.spacing = unit(2.2, 'lines'))

pp2


jpeg('results/BD_GWAS/pQTL_all_v2.jpg', width=9, height=9, units='in', res=1000)
pp2
dev.off()


## --------------------------------------------------------------------
## Kanta lab val mediation
## --------------------------------------------------------------------

library(bda)
library(robustbase)

# signif GWAS lead SNP
# signif QTL for GWAS lead SNP
# SNP + expression association with pheno

# lead SNP dosages
system("plink2 --bfile data/BD_GWAS/lead_SNPs --recode A --out data/BD_GWAS/lead_SNPs")
dos <- fread2('data/BD_GWAS/lead_SNPs.raw')[, -c(1, 3:6)]

# data
kanta <- fread2('data/BD_GWAS/Kanta_cleaned_norm.tsv')
bd <- fread2('/finngen/red/clancjo/GWAS/BD_GWAS_cases_controls.tsv')
kin <- fread2('data/R12_kin.tsv')
covar <- fread2('data/phenotypes/LP.covars') %>% 
  dplyr::select(c(IID, AGE_AT_DEATH_OR_END_OF_FOLLOWUP, SEXmale, BL_YEAR, 
                  PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10))
dat <- inner_join(bd, covar)
qtl <- fread2('results/BD_GWAS/BD_GWAS_SNPs_QTL_2.tsv')

# # plot ferritin QTL
# knt <- fread2('data/BD_GWAS/Kanta_cleaned.tsv')
# filter(qtl, Molecule == "p_ferrit_GeomMean", FDR_BY<0.05)
# 
# pfer <- inner_join(knt %>% dplyr::select(c(IID, p_ferrit_GeomMean)) %>% na.omit,
#                    dos %>% dplyr::select(c(IID, chr17_58358769_C_T_C)))
# pfer <- inner_join(pfer, covar)
# pfer <- filter(pfer, !(IID %in% kin$IID))
# pfer$normfer <- pfer$p_ferrit_GeomMean %>% stdnorm
# pfer$logfer <- log(pfer$p_ferrit_GeomMean)
# boxplot(p_ferrit_GeomMean ~ chr17_58358769_C_T_C, data = pfer)
# boxplot(logfer ~ chr17_58358769_C_T_C, data = pfer)
# boxplot(normfer ~ chr17_58358769_C_T_C, data = pfer)
# filter(pfer, chr17_58358769_C_T_C==2)$p_ferrit_GeomMean %>% median()
# filter(pfer, chr17_58358769_C_T_C==1)$p_ferrit_GeomMean %>% median() # 67.76505-39 = 28.75
# filter(pfer, chr17_58358769_C_T_C==0)$p_ferrit_GeomMean %>% median() # 11
# filter(pfer, chr17_58358769_C_T_C==2)$logfer %>% median() # exp(4.216)-exp(3.6635) = 29; 4.216-3.6635 = 0.5525
# filter(pfer, chr17_58358769_C_T_C==1)$logfer %>% median() #
# filter(pfer, chr17_58358769_C_T_C==0)$logfer %>% median() # 11
# 
# glm(p_ferrit_GeomMean ~ ., data = pfer %>% dplyr::select(-c(IID, normfer, logfer)), 
#     family = 'gaussian') %>% summary # beta=41.5
# glm(logfer ~ ., data = pfer %>% dplyr::select(-c(IID, normfer, p_ferrit_GeomMean)), 
#     family = 'gaussian') %>% summary # beta=0.464; exp(4.216)-exp(4.216-0.4642) = 25.16
# # exp(3.663562)-exp(3.663562-0.4642) = 14.48
# glmrob(p_ferrit_GeomMean ~ ., data = pfer %>% dplyr::select(-c(IID, normfer, logfer)), 
#     family = 'gaussian') %>% summary # beta=37.54

# mediation analysis
res <- map(3:133, function(i) {
  # i <- 6
  tmp <- inner_join(kanta[, c(2, i)], dat) 
  tmp.qtl <- filter(qtl, Molecule == colnames(tmp)[2], FDR_BY < 0.05) %>% arrange(P)
  if(nrow(tmp.qtl) > 0) {
    tmp.dos <- dos[, c(1, which(grepl(tmp.qtl$ID[1], colnames(dos))))]
    tmp <- inner_join(tmp, tmp.dos) %>% dplyr::select(-IID)
    tmp <- na.omit(tmp)
    # scale all vars except BloodDonor
    tmp[, -which(colnames(tmp)=='BloodDonor')] <- tmp[, -which(colnames(tmp)=='BloodDonor')] %>% scale
    fo <- as.formula(paste0('BloodDonor ~ .'))
    res <- data.frame(Molecule = colnames(tmp)[1],
                      Ntot = tmp[,1] %>% na.omit %>% length(),
                      Ncases = (tmp[!is.na(tmp[,1]), 2]==1) %>% sum(),
                      glm(fo, data = tmp, family = 'binomial') %>% 
                        summary %>% coef %>% .[c(2, 16), ]
    )
    colnames(res)[7] <- 'P'
    sobel <- bda::mediation.test(tmp[, 1], tmp[, 2], tmp[, 16])
    res <- data.frame(Variable = rownames(res), 
                      res,
                      SobelP = sobel[2, 1])
    rownames(res) <- NULL
    res
  }
}) %>% do.call(rbind, .)

# include QTL allele and direction
res <- map(res$Molecule %>% unique, function(x) {
  # x <- 'ab_hb_met_GeomMean'
  tmp <- filter(res, Molecule == x)
  tmp.qtl <- filter(qtl, 
         grepl(tmp$Variable[2] %>% strsplit('') %>% 
                 .[[1]] %>% .[1:15] %>% paste(collapse = ''), ID),
         Molecule == tmp$Variable[1],
         FDR_BY < 0.05)
  data.frame(tmp,
             QTL_A1 = tmp.qtl$A1,
             QTL_DIR = ifelse(tmp.qtl$BETA>0, '+', '-'),
             QTL_BETA = tmp.qtl$BETA) %>% return()
}) %>% do.call(rbind, .)

# write results
fwrite(res, 'results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled.tsv', sep = '\t')

# check
res <- fread2('results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled.tsv')
res %>% group_by(Molecule) %>% summarise(M=mean(P)) %>% arrange(M) %>% data.frame
res %>% filter(Molecule == 'b_hba1c_GeomMean')
res %>% filter(Variable == 'chr6_32636375_A_G_A')
res %>% filter(Variable == 'chr17_58358769_C_T_C')

res %>% filter(Molecule == 'b_trom_GeomMean')

qtl %>% filter(ID == 'chr7_101559560_G_A', FDR_BY < 1)
qtl %>% filter(grepl('chr1_25235176_G_A',  ID), FDR_BY < 0.05)
qtl %>% filter(grepl('chr6_26071867_',  ID), FDR_BY < 0.05)

qtl %>% filter(grepl('chr11_5226799_',  ID), FDR_BY < 0.05)


# proportion mediated
# total effect = medGeno + QTLgeno*medExp
res <- fread2('results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled.tsv')
qtl <- fread2('results/BD_GWAS/BD_GWAS_SNPs_QTL_2.tsv')
dos <- fread2('data/BD_GWAS/lead_SNPs.raw')[, -c(1, 3:6)]

# compute ALT allele to variant
res <- map_dfr(unique(res$Molecule), function(m) {
  # m <- 'ab_hb_met_GeomMean'
  tt <- filter(res, Molecule == m)
  ALT <- tt[2, 'Variable'] %>% str_split_fixed('_', 5) %>% .[1, 4]
  BD_BETA <- tt[2, 'Estimate']
  BD_BETA_ALLELE <- tt[2, 'Variable'] %>% str_split_fixed('_', 5) %>% .[1, 5]
  alleles <- tt[2, 'Variable'] %>% str_split_fixed('_', 5) %>% .[1, 3:4]
  BD_OTHER_ALLELE <- alleles[!(alleles %in% BD_BETA_ALLELE)]
  data.frame(tt, 
             ALT = ALT, 
             BD_BETA = BD_BETA, 
             BD_BETA_ALLELE = BD_BETA_ALLELE,
             BD_OTHER_ALLELE = BD_OTHER_ALLELE)
}) %>% data.frame

# func for mediation proportion
propMed <- function(med.dat, qtl.dat) {
  # med.dat <- res[67:68, ]
  # qtl.dat <- qtl
  gene <- str_split_fixed(med.dat[2, 1], '_', 5) %>% .[1:4]  %>% paste0(collapse = '_')
  qtl.dat <- qtl.dat %>% filter(Molecule == med.dat[1, 'Molecule'], ID == gene)
  (abs(qtl.dat$BETA) * abs(med.dat[1, 'Estimate'])) / 
      (abs(med.dat[2, 'Estimate']) + (abs(qtl.dat$BETA) * abs(med.dat[1, 'Estimate'])))
}

# compute proportion mediated
res <- res$Molecule %>% unique %>% map(function(x) {
  tmp <- filter(res, Molecule == x)
  tmp$PropMed <- propMed(tmp, qtl)
  tmp %>% return()
}) %>% do.call(rbind, .)
res$FDR_BY_Sobel <- p.adjust(res$SobelP, method = 'BY')
res$FDR_BY <- p.adjust(res$P, method = 'BY')
kanta.desc <- fread2('data/BD_GWAS/Kanta_MeasurementName.tsv')
kanta.desc$Measurement <- paste0(kanta.desc$Measurement, '_GeomMean')
res <- left_join(res, kanta.desc, by = c('Molecule'='Measurement'))
fwrite(res, 'results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled_annot.tsv', sep = '\t')
res$P[res$P==0] <- 1e-300

#
res <- fread2('results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled_annot.tsv')
res$P[res$P==0] <- 1e-300
res.tbl <- res %>% filter(FDR_BY < 0.05, FDR_BY_Sobel <0.05) %>% .$Molecule %>% table
names(res.tbl)[res.tbl==2] %>% unique %>% length
res %>% filter(FDR_BY < 0.05, FDR_BY_Sobel <0.05, Molecule %in% names(res.tbl)[res.tbl==2],
               grepl('^chr', Variable)) %>% .$Variable %>% unique %>% length()


# res %>% filter(!grepl('GeomMean', Variable)) %>% filter(FDR_BY < 0.05, FDR_BY_Sobel <0.05) %>% 
#   .$Variable %>% unique %>% length()

# get value names to add unit to the mediation file
med.units <- data.frame(Variable = res$Variable[grepl( 'GeomMean' ,res$Variable)] %>% unique())
med.units$kantaname <- gsub('_GeomMean' ,'', med.units$Variable) %>% gsub('_', '-', .)
# fwrite(med.units, 'data/phenotypes/kanta_units.tsv', sep = '\t')
# units filled in manually
med.units <- fread('data/phenotypes/kanta_units.tsv', fill = T, data.table = F, header = T)[, 1:3]

# join with mediation results data
res <- left_join(res, med.units[, c(1,3)])

# estimate QTL in original units
knt <- fread2('data/BD_GWAS/Kanta_cleaned.tsv') # kanta in original units
res <- res$Molecule %>% unique %>% map_dfr(., function(x) {
  # x <- 'ab_hb_met_GeomMean'
  tmp <- res %>% filter(Molecule == x)
  tmp2 <- inner_join(knt[, c('IID', tmp[1, 1])], 
                    dos[, c('IID', tmp[2, 1])]) %>% na.omit
  colnames(tmp2)[2:3] <- c('Mol', 'SNP')
  meanval <- mean(c(median(filter(tmp2, SNP==1)$Mol) - median(filter(tmp2, SNP==0)$Mol),
                    median(filter(tmp2, SNP==2)$Mol) - median(filter(tmp2, SNP==1)$Mol)), na.rm = T)
  tmp$Mean_QTL_Effect_orig <- meanval
  if(tmp$QTL_A1[1] != str_split(tmp[2,1], '_')[[1]][5]) tmp$Mean_QTL_Effect_orig <- tmp$Mean_QTL_Effect_orig*(-1)
  tmp %>% return()
})

# write out
fwrite(res, 'results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled_annot.tsv', sep = '\t')

# make plot
# data; count significant variants and molecules
res <- fread2('results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled_annot.tsv')
res$P[res$P==0] <- 1e-300
res.tbl <- res %>% filter(FDR_BY < 0.05, FDR_BY_Sobel < 0.05) %>% .$Molecule %>% table
names(res.tbl)[res.tbl==2] %>% unique %>% length
res %>% filter(FDR_BY < 0.05, FDR_BY_Sobel <0.05, Molecule %in% names(res.tbl)[res.tbl==2],
               grepl('^chr', Variable)) %>% .$Variable %>% unique %>% length()

fwrite(res, 'results/BD_GWAS/BD_GWAS_kanta_norm_mediation_scaled_annot_v2.tsv',
       sep = '\t', quote = F)

# determine isgnificance
res <- res$Molecule %>% unique %>% map_dfr(function(x) {
  # x <- 'b_baso_GeomMean'
  tmp.res <- filter(res, Molecule == x)
  if(tmp.res$FDR_BY_Sobel[1] < 0.05 & tmp.res$FDR_BY[1] < 0.05) {
    tmp.res$Signif <- 'Significant'
  } else tmp.res$Signif <- 'Not significant'
  tmp.res %>% return()
}) %>% data.frame

res %>% filter(Signif == 'Significant') %>% .$Molecule %>% unique

# res$Signif <- rep('Not significant', nrow(res))
# res$Signif[
#   res$FDR_BY < 0.05 & res$FDR_BY_Sobel < 0.05 & (res$Molecule %in% names(res.tbl)[res.tbl==2])
#   ] <- 'Significant'

# res <- res %>% filter(Molecule %in% names(res.tbl)[res.tbl==2])

# palette
my.pal <- c('Iron' = '#EE0000B2',
            'Immune system' = '#FF6348B2',
            'Glucose' = '#008B45B2',
            'Hemostasis' = '#F39C12B0',
            'Lipids' = '#374E55B2',
            'Liver function' = '#8E44ADB2',
            'Electrolytes' = '#00A1D5B2',
            'Kidney function' = '#D870A9B2',
            'Thyroid gland function' = '#130F40B2'
)
# panel a) scatter
p.med.pval <- res %>% filter(Variable == Molecule) %>% 
  ggplot(aes(-log10(P), -log10(SobelP), size = PropMed, color = Group)) +
  geom_point(alpha = 0.7) +
  geom_hline(yintercept = -log10(res$SobelP[res$Signif=='Significant' & res$FDR_BY_Sobel<0.05] %>% max), 
             linetype = 'dashed', linewidth = 0.3) +
  geom_vline(xintercept = -log10(res$P[res$FDR_BY<0.05 & res$Signif=='Significant'] %>% max), 
             linetype = 'dashed', linewidth = 0.3) +
  scale_x_continuous(transform = 'log10') +
  scale_y_continuous(transform = 'log10') +
  ylab(expression(atop("Sobel test of mediation", "-log"[10]*"(p)"))) +
  xlab(expression(atop("-log"[10]*"(p)", "Lab value in blood donors vs. FinnGen"))) +
  scale_color_manual(values = my.pal) +
  labs(size = 'Proportion mediated', color = 'Lab value category') +
  scale_size(range = c(2, 9)) +
  coord_cartesian(clip = 'off') +
  theme_minimal() +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  theme(panel.grid.minor = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = 0.3, color = 'black'),
        legend.text = element_text(size = 8))
p.med.pval.legend <- p.med.pval %>% get_legend() %>% as_ggplot()

p.med.pval <- res %>% filter(Variable == Molecule) %>% 
  ggplot(aes(-log10(P), -log10(SobelP), size = PropMed, color = Group)) +
  geom_point(alpha = 0.66) +
  geom_hline(yintercept = -log10(res$SobelP[res$FDR_BY_Sobel<0.05] %>% max), 
             linetype = 'dashed', linewidth = 0.3) +
  geom_vline(xintercept = -log10(res$P[res$FDR_BY<0.05] %>% max), 
             linetype = 'dashed', linewidth = 0.3) +
  scale_x_continuous(transform = 'log10') +
  scale_y_continuous(transform = 'log10') +
  ylab(expression(atop("Sobel test of mediation", "-log"[10]*"(p)"))) +
  xlab(expression(atop("-log"[10]*"(p)", "Lab value in blood donors vs. FinnGen"))) +
  scale_color_manual(values = my.pal) +
  labs(size = 'Proportion mediated', color = 'Lab value category') +
  scale_size(range = c(2, 9)) +
  coord_cartesian(clip = 'off') +
  theme_minimal() +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  theme(panel.grid.minor = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = 0.3, color = 'black'),
        axis.ticks = element_line(color = 'black'),
        legend.position = 'none')

# panel for forest-bar plot
# tmp <- res[seq(1, nrow(res), by = 2), ] %>% filter(Molecule != 'b_tromb_GeomMean') %>%
#   filter(FDR_BY<0.05, FDR_BY_Sobel<0.05) %>% arrange(Estimate)
tmp <- res %>% filter(Signif == 'Significant', Variable == Molecule) %>% arrange(Estimate)
tmp$OR <- exp(tmp$Estimate)
tmp$OR_Upper <- exp(tmp$Estimate + tmp$Std..Error*1.96)
tmp$OR_Lower <- exp(tmp$Estimate - tmp$Std..Error*1.96)
tmp$Upper <- tmp$Estimate + tmp$Std..Error*1.96
tmp$Lower <- tmp$Estimate - tmp$Std..Error*1.96
tmp$Name <- factor(tmp$Name, levels = tmp$Name %>% unique())
# qtl direction according to ALT
# tmp$QTL_BETA[tmp$QTL_A1!=tmp$ALT] <- tmp$QTL_BETA[tmp$QTL_A1!=tmp$ALT]*(-1)
# qtl direction accoring to enrichment in BD
tmp$BD_ENRICH <- sapply(1:nrow(tmp), function(i) {
  if(tmp$BD_BETA[i] > 0) tmp$BD_BETA_ALLELE[i] else tmp$BD_OTHER_ALLELE[i]
})
tmp$QTL_BETA[tmp$QTL_A1!=tmp$BD_ENRICH] <- tmp$QTL_BETA[tmp$QTL_A1!=tmp$BD_ENRICH]*(-1)
tmp$QTL_DIR <- ifelse(tmp$QTL_BETA < 0, -1, 1)

p.kanta.forest <- tmp %>% ggplot(aes(Name, OR, ymax = OR_Upper, ymin = OR_Lower)) +
  geom_bar(stat = 'identity', alpha = 0.1) +
  geom_errorbar(width = .6, linewidth = 0.3) +
  geom_rug(aes(Name, QTL_DIR, color = QTL_DIR),
           sides = 'b', size = 3.4, length = unit(0.25, 'cm'), alpha = 0.8) +
  scale_color_gradient(low = '#FDE121dF', high = '#2C728EFF') +
  #coord_cartesian(ylim = c(-0.53, 0.53), clip = 'off') +
  scale_y_continuous(transform = 'log', limits = c(0.55, 1.7)) +
  ylab(expression(atop('Odds ratio [95% CI]', 'Blood donors vs. FinnGen'))) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
        legend.position = 'none')
p.kanta.forest

p.kanta.forest.legend <- data.frame(A=1:2, B=2:1, C=c('Up', 'Down')) %>% 
  ggplot(aes(A, B, color=C)) +
  geom_point(shape = 15, size = 3) +
  scale_color_manual(values = c( '#FDE121dF', '#2C728EFF'),
                     name = 'QTL direction') +
  theme_minimal() +
  theme(legend.position = 'right',
        legend.text = element_text(size = 8, margin = margin(l = 1)),
        legend.title.position = 'top',
        legend.margin = margin(0,0,0,0),
        legend.box.margin = margin(0,0,0,0),
        legend.key.spacing.x = unit(0, 'mm'))
p.kanta.forest.legend <- p.kanta.forest.legend %>% get_legend() %>% as.ggplot()
p.kanta.forest.legend



# MVMR

library(gt)
library(patchwork)

mvmr.kanta <- fread2('results/BD_GWAS/MVMR_Kanta_results.tsv') %>% 
  arrange(beta) %>% 
  mutate(newname = paste0(Group, ' | ', Name)) %>% 
  mutate(newname = factor(newname, levels = newname)) %>% 
  mutate(signif = ifelse(p.value < 1e-5, 'p < 1e-5', 'n.s.'))

p0 <- ggplot(mvmr.kanta, 
             aes(beta, newname, #shape = signif,
                 xmin = beta-1.96*se, xmax=beta+1.96*se)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, linetype = 'dashed') +
  #scale_shape_manual(values = c(1, 16)) +
  geom_point(aes(qhet, newname), color = 'black', shape = 5, size = 3) +
  xlab('Beta') +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.x = element_line(color = 'black'),
        #axis.text.x = element_text(size = 7, angle = 0),
        legend.position = 'none')

p.mvmr.legend <- data.frame(A=1:2, B=2:1, 
                            C=c('IVW estimate   ', 'Weak instrument robust estimate')) %>% 
  ggplot(aes(A, B, shape = C)) +
  geom_point(size = 3) +
  scale_shape_manual(values = c(16, 5),
                     name = '') +
  theme_minimal() +
  theme(legend.position = 'top',
        legend.direction = 'horizontal',
        legend.text = element_text(size = 8, margin = margin(l = 1)),
        legend.title = element_blank(),
        legend.margin = margin(0,0,0,0),
        legend.box.margin = margin(0,0,0,0),
        legend.key.spacing.x = unit(0, 'mm'))
p.mvmr.legend <- p.mvmr.legend %>% get_legend() %>% as.ggplot()
p.mvmr.legend

p1 <- ggplot(mvmr.kanta, aes(Fstat, newname, fill = Group)) +
  geom_bar(stat = 'identity') +
  geom_vline(xintercept = 10, linetype = 'dashed') +
  scale_fill_manual(values = my.pal) +
  xlab('F-statistic') +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.ticks.x = element_line(color = 'black'),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        #axis.text.x = element_text(size = 7, angle = 0),
        legend.position = 'none')


# jpeg('results/BD_GWAS/mediation_v3.jpg', width=7.8, height=9.3, units='in', res=1000)
# (p.kanta.forest + p.kanta.forest.legend + plot_layout(widths = c(1, .3))) /
#   (p.med.pval + p.med.pval.legend + plot_layout(widths = c(1, .3))) + 
#   plot_layout(heights = c(0.48, 1)) + plot_annotation(tag_levels = list(c('a', '', 'b', ''))) &
#   theme(plot.tag = element_text(size = 14, face = 'bold'))
# dev.off()

jpeg('results/BD_GWAS/mediation_v4.jpg', width=7.9, height=10.5, units='in', res=1000)
(p.med.pval + p.med.pval.legend + plot_layout(widths = c(1, .3))) /
  (p.kanta.forest + p.kanta.forest.legend + plot_layout(widths = c(1, .3))) +
  p.mvmr.legend +
  free(p0 + p1 + plot_layout(widths = c(1, .55))) +
  plot_layout(heights = c(0.8, 0.4, 0.001, 0.42)) + 
  plot_annotation(tag_levels = list(c('a', '', 'b', '', 'c', ''))) &
  theme(plot.tag = element_text(size = 14, face = 'bold'))
dev.off()

# jpeg('results/BD_GWAS/mediation.jpg', width=12, height=5.9, units='in', res=600)
# p.med.pval + (p.kanta.forest.legend / p.kanta.forest + plot_layout(heights = c(.01, 1))) + 
#   plot_layout(widths = c(1, 0.38)) + plot_annotation(tag_levels = list(c('a', 'b'))) &
#   theme(plot.tag = element_text(size = 14, face = 'bold'))
# dev.off()



