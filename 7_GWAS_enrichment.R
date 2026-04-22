# GWAS enrichment analysis

library(readr)
library(data.table)
library(dplyr)
library(readxl)
library(biomaRt)
library(AnnotationDbi)
library(org.Hs.eg.db)

directory <- "/path/to/"
setwd(directory)

DMR_all <- fread("combp_DMRs.txt")
CpG <- fread("AUD_meta_ann.txt")
CpG_all <- CpG[CpG$bonferroni_bacon<0.05,]

# define values
library(stringr)
genes_DMR <- c(str_split_fixed(DMR_all$unique_names, ";", 7))
genes_DMR <- genes_DMR[genes_DMR != ""]
genes_DMR <- genes_DMR[!duplicated(genes_DMR)]
genes_DMR <- genes_DMR[!is.na(genes_DMR)]

genes_CpG <- c(str_split_fixed(CpG_all$Gene, ";", 21))
genes_CpG <- genes_CpG[genes_CpG != ""]
genes_CpG <- genes_CpG[!duplicated(genes_CpG)]
genes_CpG <- genes_CpG[!is.na(genes_CpG)]

#CpG - map entrez gene id
CpG_maps <- data.frame(mapIds(org.Hs.eg.db, keys = genes_CpG,
                             column = "ENTREZID", keytype = "SYMBOL"))
colnames(CpG_maps) <- "entrez"
CpG_maps <- CpG_maps[!is.na(CpG_maps$entrez),] #95 annotated to genes
CpG_maps <- CpG_maps[!duplicated(CpG_maps)]

#DMRs - map entrez gene id
DMR_maps <- data.frame(mapIds(org.Hs.eg.db, keys = genes_DMR,
                              column = "ENTREZID", keytype = "SYMBOL"))
colnames(DMR_maps) <- "entrez"
DMR_maps <- DMR_maps[!is.na(DMR_maps$entrez),] #40 annotated to genes
DMR_maps <- DMR_maps[!duplicated(DMR_maps)]

#set annotation file schreiben:
cat("CpG",CpG_maps,file="GWAS_enrichment/CpG_set.txt")
cat("DMR",DMR_maps,file="GWAS_enrichment/DMR_set.txt")

#load clumped CpGs
mQTL <- read_delim("GWAS_enrichment/meQTLs/clumped_meQTL.txt", 
                   delim = "\t", escape_double = FALSE, 
                   trim_ws = TRUE)

CpG_all_mQTL <- CpG_all[CpG_all$MarkerName %in% mQTL$CpG,]

genes_CpG_mQTL <- c(str_split_fixed(CpG_all_mQTL$Gene, ";", 21))
genes_CpG_mQTL <- genes_CpG_mQTL[genes_CpG_mQTL != ""]
genes_CpG_mQTL <- genes_CpG_mQTL[!duplicated(genes_CpG_mQTL)]
genes_CpG_mQTL <- genes_CpG_mQTL[!is.na(genes_CpG_mQTL)]

#CpG - map entrez gene id
CpG_maps_mQTL <- data.frame(mapIds(org.Hs.eg.db, keys = genes_CpG_mQTL,
                              column = "ENTREZID", keytype = "SYMBOL"))
colnames(CpG_maps_mQTL) <- "entrez"
CpG_maps_mQTL <- CpG_maps_mQTL[!is.na(CpG_maps_mQTL$entrez),] #45 annotated to genes

cat("CpG_mQTL",CpG_maps_mQTL,file="GWAS_enrichment/CpG_set_mQTL.txt")

### MAGMA Skript ###
#cd /path/to/GWAS_enrichment

#PAU
#./magma --annotate --snp-loc GWAS_sumstats/PAU_EUR_Aug2023.txt --gene-loc gene_loc/NCBI37.3.gene.loc --out annotation/AUD_annot_EUR
#./magma --annotate --snp-loc GWAS_sumstats/PAU_trans_ancestry_Aug2023.txt --gene-loc gene_loc/NCBI37.3.gene.loc --out annotation/AUD_annot_trans

#./magma --bfile reference/g1000_eur --gene-annot annotation/AUD_annot_EUR.genes.annot --pval GWAS_sumstats/PAU_EUR_Aug2023.txt use=SNP_ID,Pvalue ncol=SampleSize --out PAU_EUR
#./magma --bfile reference/g1000_eur --gene-annot annotation/AUD_annot_trans.genes.annot --pval GWAS_sumstats/PAU_trans_ancestry_Aug2023.txt use=SNP_ID,Pvalue ncol=SampleSize --out PAU_trans


#./magma --gene-results PAU_trans.genes.raw --set-annot CpG_set.txt --out CpG_results_PAU_trans
#./magma --gene-results PAU_EUR.genes.raw --set-annot CpG_set.txt --out CpG_results_PAU_EUR

#./magma --gene-results PAU_trans.genes.raw --set-annot CpG_set_mQTL.txt --out CpG_mQTL_results_PAU_trans
#./magma --gene-results PAU_EUR.genes.raw --set-annot CpG_set_mQTL.txt --out CpG_mQTL_results_PAU_EUR

#./magma --gene-results PAU_trans.genes.raw --set-annot DMR_set.txt --out DMR_results_PAU_trans
#./magma --gene-results PAU_EUR.genes.raw --set-annot DMR_set.txt --out DMR_results_PAU_EUR


#MDD
#./magma --annotate --snp-loc GWAS_sumstats/MDD_sumstats_2025.txt --gene-loc gene_loc/NCBI37.3.gene.loc --out annotation/MDD_annot
#./magma --bfile reference/g1000_eur --gene-annot annotation/MDD_annot.genes.annot --pval GWAS_sumstats/MDD_sumstats_2025.txt use=ID,PVAL ncol=NEFF --out MDD
#./magma --gene-results MDD.genes.raw --set-annot CpG_set.txt --out CpG_results_MDD
#./magma --gene-results MDD.genes.raw --set-annot CpG_set_mQTL.txt --out CpG_mQTL_results_MDD
#./magma --gene-results MDD.genes.raw --set-annot DMR_set.txt --out DMR_results_MDD

#PTSD
#./magma --annotate --snp-loc GWAS_sumstats/PTSD_sumstats_2024.txt --gene-loc gene_loc/NCBI37.3.gene.loc --out annotation/PTSD_annot
#./magma --bfile reference/g1000_eur --gene-annot annotation/PTSD_annot.genes.annot --pval GWAS_sumstats/PTSD_sumstats_2024.txt use=ID,P ncol=NEFF --out PTSD
#./magma --gene-results PTSD.genes.raw --set-annot CpG_set.txt --out CpG_results_PTSD
#./magma --gene-results PTSD.genes.raw --set-annot CpG_set_mQTL.txt --out CpG_mQTL_results_PTSD
#./magma --gene-results PTSD.genes.raw --set-annot DMR_set.txt --out DMR_results_PTSD

# Cigarettes per day 
#./magma --gene-results GWAS_sumstats/CigperDay.genes.raw --set-annot CpG_set.txt --out CpG_cig_per_day
#./magma --gene-results GWAS_sumstats/CigperDay.genes.raw --set-annot CpG_set_mQTL.txt --out CpG_mQTL_cig_per_day
#./magma --gene-results GWAS_sumstats/CigperDay.genes.raw --set-annot DMR_set.txt --out DMR_cig_per_day

# AlcDep 2018 PGC
#./magma --annotate --snp-loc GWAS_sumstats/PGC_alcdep_2018.tsv --gene-loc gene_loc/NCBI37.3.gene.loc --out annotation/PGC_alcdep_annot
#./magma --bfile reference/g1000_eur --gene-annot annotation/PGC_alcdep_annot.genes.annot --pval GWAS_sumstats/PGC_alcdep_2018.tsv use=SNP,P ncol=N --out PGC_alcdep
#./magma --gene-results PGC_alcdep.genes.raw --set-annot CpG_set.txt --out CpG_results_PGC_alcdep
#./magma --gene-results PGC_alcdep.genes.raw --set-annot CpG_set_mQTL.txt --out CpG_mQTL_results_PGC_alcdep
#./magma --gene-results PGC_alcdep.genes.raw --set-annot DMR_set.txt --out DMR_results_PGC_alcdep


# GSCAN 2022 Drinks per week 
#./magma --annotate --snp-loc GWAS_sumstats/GSCAN_DrnkWk_2022_EUR_hg19.txt --gene-loc gene_loc/NCBI37.3.gene.loc --out annotation/GSCAN_DrnkWk
#./magma --bfile reference/g1000_eur --gene-annot annotation/GSCAN_DrnkWk.genes.annot --pval GWAS_sumstats/GSCAN_DrnkWk_2022_EUR_hg19.txt use=SNP,P ncol=N --out GSCAN_DrnkWk
#./magma --gene-results GSCAN_DrnkWk.genes.raw --set-annot CpG_set.txt --out CpG_results_GSCAN_DrnkWk
#./magma --gene-results GSCAN_DrnkWk.genes.raw --set-annot CpG_set_mQTL.txt --out CpG_mQTL_results_GSCAN_DrnkWk
#./magma --gene-results GSCAN_DrnkWk.genes.raw --set-annot DMR_set.txt --out DMR_results_GSCAN_DrnkWk


#read in PAU sumstats
PAU <- read_delim("GWAS_enrichment/GWAS_sumstats/PAU_trans_ancestry_Aug2023.txt", 
                  delim = "\t", escape_double = FALSE, 
                  trim_ws = TRUE)


h2 <- merge(mQTL, PAU, by.x=c("SNP chr", "SNP pos"), by.y=c("Chrosome","Position"))

#which mQTLs are GWAS significant?
PAU_mQTLs <- h2[h2$PValue<0.00000005,]

#which CpG sites are PAU mQTLs?
table(CpG_all$MarkerName %in% PAU_mQTLs$CpG) # one CpG site

CpG_mQTL <- CpG_all[CpG_all$MarkerName %in% PAU_mQTLs$CpG,]

# Generate plots with the results of GWAS enrichment analysis

pheno <- c(rep("PAU",times=3), rep("AlcDep", times=3),rep("DrinkWeek", times=3),rep("CigsperDay",times=3),rep("MDD",times=3),rep("PTSD",times=3))
region <- rep(c("DMP","DMP mQTL","DMR"),times=6)
p <-c(0.43231,0.48634, 0.44384,
      0.95857,0.8667,0.056445,
      0.18391,0.33625,0.07305,
      0.48412,0.6375,0.95857,
      0.44384,0.52637,0.63687,
      0.86494,0.87066,0.48412)
df <- data.frame(pheno=pheno,region=region,p=p)

library(ggplot2)
pdf("GWAS_enrichment/GWAS_enrichment_plot.pdf",width = 5,height=5)
ggplot(df, aes(fill=region, y=-log10(p), x=pheno)) + xlab("") + ylim(0,3)+
  geom_bar(position="dodge", stat="identity") + ylab("-log10(p)") +
  scale_fill_manual(values = c("#1F78B4","#A6CEE3","#000000")) + theme_minimal(base_size = 14) + 
  theme(axis.text.x = element_text(angle = 45, hjust=1)) + guides(fill=guide_legend(title="")) + 
  geom_hline(yintercept = -log10(0.05),linetype ="dashed")+geom_hline(yintercept = -log10(0.05/4))
dev.off()

write.table(df, file="GWAS_enrichment/GWAS_enrichment.csv", sep=",", row.names = F)

#### Gene level overlap for phenotypes included in the manuscript ####

# Import gene-based enrichment results
PTSD.genes <- read.csv("/GWAS_enrichment/PTSD.genes.out", sep="")
PGC_alcdep.genes <- read.csv("/GWAS_enrichment/PGC_alcdep.genes.out", sep="")
PAU_trans.genes <- read.csv("/GWAS_enrichment/PAU_trans.genes.out", sep="")
MDD.genes <- read.csv("/GWAS_enrichment/MDD.genes.out", sep="")
GSCAN_DrnkWk.genes <- read.csv("/GWAS_enrichment/GSCAN_DrnkWk.genes.out", sep="")
CigperDay.genes <- read.csv("/GWAS_enrichment/results/CigperDay/magma.genes.out", sep="")

gene_list <- list(PTSD.genes,PGC_alcdep.genes,PAU_trans.genes,MDD.genes,GSCAN_DrnkWk.genes,CigperDay.genes)
names(gene_list) <- c("PTSD","AlcDep","PAU","MDD","DrnkWk","CigperDay")
  
# Convert ENTREZID to gene symbol
library(biomaRt)
mart <- useDataset("hsapiens_gene_ensembl", useMart("ensembl"))

for(i in 1:length(gene_list)){
res <- gene_list[[i]]
rownames(res)<-res$GENE
genes <- res$GENE
gene_id <- getBM(filters= "entrezgene_id", attributes= c("entrezgene_id","hgnc_symbol"),values=genes,mart= mart)
gene_id <- gene_id[!(duplicated(gene_id$entrezgene_id)),]
rownames(gene_id)<-gene_id$entrezgene_id
res2 <- merge(res,gene_id,by=0)
res2$bonferroni <- p.adjust(res2$P,method = "bonferroni")

res2_sig <- res2[order(res2$P,decreasing = F),]
res2_sig <- res2_sig[res2_sig$P<0.05,]
gene_list[[i]] <- res2_sig
}

# With bonferroni correct p values 
gene_list_bon <- gene_list
for(i in 1:length(gene_list_bon)){
  res <- gene_list_bon[[i]]
  res <- res[res$bonferroni<0.05,]
  gene_list_bon[[i]] <- res
}

# Format meta-analysis results to the gene level 
library(readxl)
library(stringr)
meta <- CpG
meta <- as.data.frame(meta)
meta <- meta[meta$bonferroni_bacon<0.05,]
meta <- meta[complete.cases(meta$unique_names),]
genenames <- str_split(meta$unique_names,pattern=";")

# check how many genes are present at max
l <- lapply(genenames,table)
l <- lapply(l,length)
num_gen <- unlist(l)
max(num_gen) # 5

library(tidyverse)
meta <- meta  %>%
  add_column(gene1 = "",
             gene2 = "",gene3 = "",
             gene4 = "",gene5 = "")

for(i in 1:length(genenames)){
  genenames[[i]] <- unique(genenames[[i]])
  meta[i,15] <- genenames[[i]][1]
  if(length(genenames[[i]]) > 1){
    meta[i,16] <- genenames[[i]][2]
  }
  if(length(genenames[[i]]) > 2){
    meta[i,17] <- genenames[[i]][3]
  }
  if(length(genenames[[i]]) >3){
    meta[i,18] <- genenames[[i]][4]
  }
  if(length(genenames[[i]]) > 4){
    meta[i,19] <- genenames[[i]][5]
  }
  
}

meta_genes <- c(meta$gene1,meta$gene2,meta$gene3,meta$gene4,meta$gene5)
meta_genes <- meta_genes[!(duplicated(meta_genes))]
meta_genes <- meta_genes[!(meta_genes =="")]

# Upset plots - first with unadjusted p from MAGMA
results <- list(Meta = genes_CpG,
                PAU = unique(gene_list$PAU$hgnc_symbol),
                Alc_dep = unique(gene_list$AlcDep$hgnc_symbol),
                DrnkWk = unique(gene_list$DrnkWk$hgnc_symbol),
                CigperDay = unique(gene_list$CigperDay$hgnc_symbol),
                MDD = unique(gene_list$MDD$hgnc_symbol),
                PTSD=unique(gene_list$PTSD$hgnc_symbol))


library(UpSetR)
upset_plot1 <- upset(fromList(results), sets = c("Meta", "PAU", "Alc_dep", "DrnkWk", "CigperDay","MDD","PTSD"))

png("GWAS_enrichment/upsetplot_p_unadjusted.png", width = 600, height=300)
upset_plot1
dev.off()

# Upset plots - with bonferroni-adjusted p from MAGMA
results_bon <- list(Meta = genes_CpG,
                PAU = unique(gene_list_bon$PAU$hgnc_symbol),
                Alc_dep = unique(gene_list_bon$AlcDep$hgnc_symbol),
                DrnkWk = unique(gene_list_bon$DrnkWk$hgnc_symbol),
                CigperDay = unique(gene_list_bon$CigperDay$hgnc_symbol),
                MDD = unique(gene_list_bon$MDD$hgnc_symbol),
                PTSD=unique(gene_list_bon$PTSD$hgnc_symbol))

upset_plot2 <- upset(fromList(results_bon), sets = c("Meta", "PAU", "Alc_dep", "DrnkWk", "CigperDay","MDD","PTSD"))

png("GWAS_enrichment/upsetplot_p_adjusted.png", width = 600, height=300)
upset_plot2
dev.off()


