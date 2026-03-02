
library(tidyverse)
library(data.table)
library(patchwork)
#install.packages("patchwork")
#install.packages("/finngen/green/patchwork_1.2.0.tar.gz", repos =NULL, type = "source")


## -----------------------------------------------
## helper functions
## -----------------------------------------------

# convert from log 
convert.p <- function(x) return(10^-x)

# adjust p-values
fdr_by <- function(x) p.adjust(x, method='BY') %>% return

# map colors to top HLA allele R2 level with other alleles
hlaCorCol <- function(x, hla) {
  
  #h <- hla[, !grepl('DRB3|DRB4|DRB5', colnames(hla))]
  h <- hla[, grepl('', colnames(hla))]
  top.ind <- which(colnames(h)==as.character(arrange(x, P)[1, 'ID']))
  h.corr  <- data.frame(ID = colnames(h)[-c(1:2)],
                        TOP_r2 = map(3:ncol(h), function(i) { # compute HLA allele R2
                          cor(h[, i], h[, top.ind])^2
                        }) %>% unlist
  )
  h.corr$corrcolor <- h.corr$TOP_r2 %>% cut(breaks=c(0, 0.2, 0.4, 0.6, 0.8, 0.9999999, Inf), 
                                            labels=c('grey30', '#0C92DB', '#008E60FF', 
                                                     '#FFA500', '#FF0000', '#7D26CD'),
                                            right=F)
  h.corr$calpha <- ifelse(h.corr$corrcolor=='grey30', 0.5, 1)
  h.corr %>% return
}


## -----------------------------------------------
## data
## -----------------------------------------------

# hla allele dosages
#hla.bgen   <- '/finngen/library-red/finngen_R12/hla_1.0/bgen/R12_HLA.bgen'
#hla.sample <- '/finngen/library-red/finngen_R12/hla_1.0/bgen/R12_HLA.bgen.sample'

# convert to plink dosage format
#system(paste0("plink2 --bgen ", hla.bgen, " ref-last --sample ", hla.sample, 
#             " --sort-vars --make-pgen --out data/genotypes/R12_HLA"))
#system(paste0("plink2 --pfile data/genotypes/R12_HLA --recode A --out data/genotypes/R12_HLA"))

# HLA dosages
hla <- fread('~/proj/GWAS_blooddonor_vs_FinnGen/data/genotypes/R12_HLA.raw', data.table=F)[, -c(3:6)]
colnames(hla)[-c(1:2)] <- str_split_fixed(colnames(hla)[-c(1:2)], '_', 2)[, 1]

# hlaCorCol(res %>% filter(ADJ=='basic'), hla)  

# filter out those individuals that are in our study
# covariates used in GWAS
pheno_cov_GWAS <- read_tsv("~/proj/GWAS_blooddonor_vs_FinnGen/data/GWAS/pheno_cov_basic_noBATCH_R12.tsv.gz")
pheno_cov_GWAS <- pheno_cov_GWAS[,1]
hla <- merge(hla, pheno_cov_GWAS, by="FID")

# read and process HLA association results
res <- map2(list.files('/finngen/red/', 'HLA_step2', full.names=T),
            list.files('/finngen/red/', 'HLA_step2') %>% gsub('HLA_step2_|_BloodDonor.regenie', '', .),
            function(x, y) {
              out <- fread(x, data.table=F) %>% 
                mutate(P=convert.p(LOG10P)) %>% 
                mutate(FDR_BY=fdr_by(P)) %>% 
                arrange(GENPOS)
              out <- data.frame(out, ADJ=y)
              out$ID <- factor(out$ID, levels=out$ID)
              out$HLA <- out$ID %>% gsub(':', '', ., fixed=T)
              out <- left_join(out, hlaCorCol(out, hla))
              out %>% return()
            }) %>% do.call(rbind, .)

res$GENE  <- str_split_fixed(res$HLA, '\\*', 2)[, 1] 
#res       <- filter(res, !(GENE %in% c('DRB3', 'DRB4', 'DRB5')))
res$GENE  <- factor(res$GENE, 
                    levels=c('A','C','B','DRB5','DRB3','DRB4','DRB1','DQA1','DQB1','DPB1'))
res$LABEL <- res$ID %>% str_split_fixed(., '\\*', 2) %>% .[, 2]

# change the names in ADJ column
res$ADJ  <- case_when(res$ADJ=="basic" ~ "Unadjusted",
                    res$ADJ=="6_32636375_A_G" ~ "rs9272324",
                    res$ADJ=="DRB1_0401" ~ "DRB1*04:01")

res$ADJ   <- factor(res$ADJ, levels=c("Unadjusted", "rs9272324", "DRB1*04:01"))
res$FDR   <- p.adjust(res$P, method='BY')


# text label data
txt.dat <- map(res$ADJ %>% levels, function(a) {
  map(res$GENE %>% unique, function(g) {
    #a <- "DRB1*04:01"
    #g <- "B"
    filter(res, ADJ==a, GENE==g, FDR<=0.05) %>% 
      #arrange(P) %>% .[1:2, ] %>% dplyr::select(-EXTRA) %>% na.omit
      arrange(P) %>% dplyr::select(-EXTRA) %>% na.omit
  }) %>% do.call(rbind, .)
})
names(txt.dat) <- res$ADJ %>% levels

txt.dat[[3]]$LABEL <- c("02:02", "27:05", "07:02", "08:01", "01:01", "15:01\n03:01","", "05:01", "01:02", "02:01\n06:02","")
## -----------------------------------------------
## plot
## -----------------------------------------------

# main plot
p1 <- res %>% ggplot(aes(GENE, LOG10P)) +
  
  geom_point(shape='\u2015', size=5, color=res$corrcolor, alpha=res$calpha) +
  geom_hline(yintercept = -log10(res %>% filter(FDR<0.05) %>% arrange(P) %>% .$P %>% max), 
             linetype='dotted', linewidth=0.3, color='grey20', alpha=0.5) +
  
  #ylab(expression("-log"[10]*"(p)")) +
  ylab(bquote(-log[10](p))) +
  facet_wrap(vars(ADJ), scales='free', ncol=1, strip.position='right') +
  coord_cartesian(clip='off') +
  
  geom_text(aes(GENE, LOG10P, label=LABEL),
            data = txt.dat[[1]], size=2.5, nudge_x=.41, color=txt.dat[[1]]$corrcolor) +
  geom_text(aes(GENE, LOG10P, label=LABEL),
            data = txt.dat[[2]], size=2.5, nudge_x=.41, color=txt.dat[[2]]$corrcolor) +
  geom_text(aes(GENE, LOG10P, label=LABEL),
            data = txt.dat[[3]], size=2.5, nudge_x=.41, color=txt.dat[[3]]$corrcolor) +
  
  theme_light() +
  theme(strip.background=element_rect(fill='grey90'),
        strip.text=element_text(color='black', vjust=1, size=8),
        panel.border=element_blank(),#element_rect(fill=NA, color='black'),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        axis.ticks.x=element_blank(),
        axis.title.x=element_blank(),
        axis.line.y=element_line(linewidth=0.3, color='grey70'),
        axis.line.x=element_line(linewidth=0.3, color='grey70'),
        axis.text=element_text(color='black'),
        axis.text.y=element_text(color='black', size=8),
        panel.spacing=unit(2.5, 'lines'),
        legend.position='none'
  ) 

# legend #3970ac #0F52BA
mycols <- c('grey30', '#0C92DB', '#008E60FF', 
            '#FFA500', '#FF0000', '#7D26CD')
tmp <- data.frame(V=runif(n = 60),
                  B=runif(n = 60),
                  K=rep(c('0.0 - 0.2', '0.2 - 0.4', '0.4 - 0.6', 
                          '0.6 - 0.8', '0.8 - 1.0', 'Lead HLA allele'), each=10))
p2 <- ggplot(tmp, aes(V, B, fill=K)) +
  geom_tile() +
  scale_fill_manual(values=mycols, name=expression("R"^2*" with lead HLA allele")) +
  theme_light() +
  theme(legend.direction = 'horizontal', 
        legend.key.width = unit(1.0, 'lines'),
        legend.key.height = unit(0.6, 'lines'),
        legend.title=element_text(size=9.5),
        legend.text=element_text(size=7),
        legend.key.size=unit(3, 'pt'))
p2 <- ggpubr::get_legend(p2) %>% ggpubr::as_ggplot()

# figure
jpeg('~/proj/GWAS_blooddonor_vs_FinnGen/results/plots/HLA_assoc_DRB3-5.jpg', width=7.5, height=6.5, units='in', res=600)
p1 / plot_spacer() / p2 + plot_layout(heights=c(1, 0.01, 0.1))
dev.off() 

HLA_plot <- p1 / plot_spacer() / p2 + plot_layout(heights=c(1, 0.01, 0.1))
ggsave(HLA_plot, filename = "~/proj/GWAS_blooddonor_vs_FinnGen/results/plots/HLA_assoc_DRB3-5.pdf",
       width = 179, height = 139, dpi = 300, units = "mm")

# copy figure to red
cmd <- "gsutil cp ~/proj/GWAS_blooddonor_vs_FinnGen/results/plots/HLA_assoc_DRB3-5.jpg gs://fg-production-sandbox-5-red/clancjo/"
system(cmd)

cmd <- "gsutil cp ~/proj/GWAS_blooddonor_vs_FinnGen/results/plots/HLA_assoc_DRB3-5.pdf gs://fg-production-sandbox-5-red/clancjo/"
system(cmd)

# save res file
write_tsv(res,"~/proj/GWAS_blooddonor_vs_FinnGen/results/HLA_ass_res.tsv")

# copy res file to red
cmd <- "gsutil cp ~/proj/GWAS_blooddonor_vs_FinnGen/results/HLA_ass_res.tsv gs://fg-production-sandbox-5-red/clancjo/"
system(cmd)

##################
