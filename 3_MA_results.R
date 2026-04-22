########## META-ANALYSE ######
## meta-analyze with METAL, load sumstats into R environment
library(qqman)
library(readr)
library(data.table)
library(dplyr)
library(writexl)
library(ggplot2)
library(tidyverse)

setwd("/path/to/")

# Step 1: read annotation file of EPIC array and METAL-output
EPIC <- read.csv("MethylationEPIC_v-1-0_B4.csv", 
                 skip = 7)
EPIC <- EPIC[,c("IlmnID","Genome_Build","CHR","MAPINFO","UCSC_RefGene_Name","UCSC_RefGene_Group", 
                "UCSC_CpG_Islands_Name", "Phantom4_Enhancers", "Phantom5_Enhancers", "GencodeCompV12_Group")]
EPIC <- EPIC %>% rename(
  cg = IlmnID,
  chr = CHR,
  pos = MAPINFO,
  Gene = UCSC_RefGene_Name
)

AUD_meta_fixed  <- fread("3_METAL_OUTPUT/AUD_meta_SE_20May2025_LZ1.txt")
AUD_meta_random <- fread("3_METAL_OUTPUT/AUD_meta_RANDOM_11Jan2026_LZ1.txt")

# Step 2a: extract those annotated CpG sites also found in the meta analysis results and sort them after chromosome number and position
anno_EPIC <- EPIC[EPIC$cg %in% AUD_meta_fixed$MarkerName,]

# Step 2b: merge results
AUD_meta_random <- AUD_meta_random[,c(1,12:15)]
AUD_meta <- merge(AUD_meta_fixed, AUD_meta_random, by="MarkerName")

# Step 3: FDR-adjustment of p-values and sorting
AUD_meta$bon <-p.adjust(AUD_meta$`P-value`, method = "bonferroni")
names(AUD_meta)[names(AUD_meta)== "P-value"] <- "P"
AUD_meta <- AUD_meta[order(AUD_meta$P),]

#adjustment for pvalues of random effects model
AUD_meta$bon_random <-p.adjust(AUD_meta$PvalueARE, method = "bonferroni")


#Step 2: extract number of significant CpG sites
Bon_CpGs <- AUD_meta$MarkerName[AUD_meta$bon<0.05]
Bon_sig <- length(AUD_meta$MarkerName[AUD_meta$bon<0.05])

#Step 4: create folder, set working directory
RunID     <- "runID"                       #please adjust for every run
main_dir  <- "path/to/"

if (file.exists(RunID)){
  setwd(file.path(main_dir, RunID))
} else {
  dir.create(file.path(main_dir, RunID))
  setwd(file.path(main_dir, RunID))
}

# annotation
AUD_ann <- merge(AUD_meta, anno_EPIC, by.x= "MarkerName", by.y = "cg")
AUD_ann <- AUD_ann[order(AUD_ann$P),]

uniqueGene <- AUD_ann %>% separate_rows(Gene, sep = ";")
uniqueGene <- uniqueGene %>% distinct(MarkerName, Gene)
uniqueGene <- uniqueGene %>% group_by(MarkerName) %>% summarize(unique_names = paste(Gene, collapse = ";"))
AUD_ann <- merge(AUD_ann, uniqueGene, by = "MarkerName", all = TRUE)

AUD_ann$unique_names[AUD_ann$unique_names=="NA"] <- NA 

fwrite(AUD_ann, paste0("AUD_meta_ann_",RunID,".txt"), quote = F, row.names = F, sep = ",")

#bacon correction
library(bacon)
AUD_ann$z_scores <- AUD_ann$Effect/AUD_ann$StdErr
bc <- bacon(matrix(AUD_ann$z_scores, ncol=1))
bias_val <- bias(bc)
inflation_val <- inflation(bc)
AUD_ann$z_corrected <- (AUD_ann$z_scores - bias_val)/inflation_val
AUD_ann$effect_corrected <- AUD_ann$z_corrected*AUD_ann$StdErr
AUD_ann$p_corrected <- 2*pnorm(-abs(AUD_ann$z_corrected))
AUD_ann$bonferroni_bacon <- p.adjust(AUD_ann$p_corrected, method ="bonferroni")

lambda_corr <- median(qchisq(AUD_ann$p_corrected, df=1, lower.tail = F))/qchisq(0.5,df=1)
lambda_uncorr <- median(qchisq(AUD_ann$P, df=1, lower.tail = F))/qchisq(0.5,df=1)

fwrite(AUD_ann, paste0("/path/to/AUD_meta_ann.txt"), quote = F, row.names = F, sep = ",")


## qqplots
library(qqman)
png("qqplot_uncorrected.png")
qq(AUD_ann$P)
dev.off()

png("qqplot_corrected.png")
qq(AUD_ann$p_corrected)
dev.off()

###significant sites
Bon_CpGs_bacon <- AUD_ann$MarkerName[AUD_ann$bonferroni_bacon<0.05]
Bon_sig_bacon <- length(AUD_ann$MarkerName[AUD_ann$bonferroni_bacon<0.05])
  
#significant sites in random effects
table(AUD_ann$PvalueARE[AUD_ann$MarkerName %in% Bon_CpGs_bacon] <0.05)


############## sensitivity analyses ##########################

# Import results of the sensitvity analysis for smoking/non-smoking
AUD_smoke <- read.delim("/path/to/AUD_smoke_meta_SE.txt")
AUD_nonsmoke <- read.delim("/path/to/AUD_nonsmoke_meta_SE.txt")
AUD_nonsmoke_noNIAAA <- read.delim("/path/to/AUD_nonsmoke_meta_SE_noNIAAA.txt")

anno_EPIC_smoke <- EPIC[EPIC$cg %in% AUD_smoke$MarkerName,]
anno_EPIC_smoke <- EPIC[order(EPIC$chr,EPIC$pos)]
anno_EPIC_nonsmoke <- EPIC[EPIC$cg %in% AUD_nonsmoke$MarkerName,]
#[order(chr,pos)]
anno_EPIC_nonsmoke_noNIAAA <- EPIC[EPIC$cg %in% AUD_nonsmoke_noNIAAA$MarkerName,]
[order(chr,pos)]

#FDR-adjustment of p-values and sorting
AUD_smoke$bon <-p.adjust(AUD_smoke$`P.value`, method = "bonferroni")
names(AUD_smoke)[names(AUD_smoke)== "P.value"] <- "P"
AUD_smoke <- AUD_smoke[order(AUD_smoke$P),]

AUD_nonsmoke$bon <-p.adjust(AUD_nonsmoke$`P.value`, method = "bonferroni")
names(AUD_nonsmoke)[names(AUD_nonsmoke)== "P.value"] <- "P"
AUD_nonsmoke <- AUD_nonsmoke[order(AUD_nonsmoke$P),]

AUD_nonsmoke_noNIAAA$bon <-p.adjust(AUD_nonsmoke_noNIAAA$`P.value`, method = "bonferroni")
names(AUD_nonsmoke_noNIAAA)[names(AUD_nonsmoke_noNIAAA)== "P.value"] <- "P"
AUD_nonsmoke_noNIAAA <- AUD_nonsmoke_noNIAAA[order(AUD_nonsmoke_noNIAAA$P),]

AUD_smoke_ann <- merge(AUD_smoke, anno_EPIC_smoke, by.x= "MarkerName", by.y = "cg")
AUD_smoke_ann <- AUD_smoke_ann[order(AUD_smoke_ann$P),]
fwrite(AUD_smoke_ann, "path/to/AUD_smoke_meta_ann.txt", quote = F, row.names = F, sep = ",")

AUD_nonsmoke_ann <- merge(AUD_nonsmoke, anno_EPIC_nonsmoke, by.x= "MarkerName", by.y = "cg")
AUD_nonsmoke_ann <- AUD_nonsmoke_ann[order(AUD_nonsmoke_ann$P),]
fwrite(AUD_nonsmoke_ann, "path/to/AUD_nonsmoke_meta_ann.txt", quote = F, row.names = F, sep = ",")

AUD_nonsmoke_ann_noNIAAA <- merge(AUD_nonsmoke_noNIAAA, anno_EPIC_nonsmoke, by.x= "MarkerName", by.y = "cg")
AUD_nonsmoke_ann_noNIAAA <- AUD_nonsmoke_ann_noNIAAA[order(AUD_nonsmoke_ann_noNIAAA$P),]
fwrite(AUD_nonsmoke_ann_noNIAAA, "path/to/AUD_nonsmoke_meta_ann_noNIAAA.txt", quote = F, row.names = F, sep = ",")

# Plot correlation of effect sizes 
AUD_ann_subset <- AUD_ann[,c("MarkerName","Effect","p_corrected","bonferroni_bacon")] 
colnames(AUD_ann_subset) <- c("MarkerName","Effect","P","fdr")
AUD_smoke_ann_subset <- AUD_smoke_ann[,c("MarkerName","Effect","P","fdr")] 
AUD_nonsmoke_ann_subset <- AUD_nonsmoke_ann[,c("MarkerName","Effect","P","fdr")] 
AUD_nonsmoke_ann_noNIAAA_subset <- AUD_nonsmoke_ann_noNIAAA[,c("MarkerName","Effect","P.value")] 
colnames(AUD_nonsmoke_ann_noNIAAA_subset) <- c("MarkerName","Effect","P")

cor_main_smoke <- merge(AUD_ann_subset,AUD_smoke_ann_subset,by="MarkerName")
cor_main_nonsmoke <- merge(AUD_ann_subset,AUD_nonsmoke_ann_subset,by="MarkerName")

#correlation with smoke and non-smoke (no NIAAA)
cor_smoke_nonsmoke <- merge(AUD_nonsmoke_ann_noNIAAA_subset,AUD_smoke_ann_subset,by="MarkerName")
cor.test(cor_smoke_nonsmoke$Effect.x,cor_smoke_nonsmoke$Effect.y)

cor_smoke_nonsmoke2 <- cor_smoke_nonsmoke[cor_smoke_nonsmoke$P.x<0.05,]
cor.test(cor_smoke_nonsmoke2$Effect.x,cor_smoke_nonsmoke2$Effect.y)

# Only for nominal significant CpG sites 
cor_main_smoke2 <- cor_main_smoke[cor_main_smoke$P.x<0.05,]
cor_main_nonsmoke2 <- cor_main_nonsmoke[cor_main_nonsmoke$P.x<0.05,]

# smoking 
cor.test(cor_main_smoke$Effect.x,cor_main_smoke$Effect.y)
# data:  cor_main_smoke$Effect.x and cor_main_smoke$Effect.y
# t = 119.35, df = 598015, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.1500586 0.1550096
# sample estimates:
#   cor 
# 0.1525351 

p1 <- ggplot(cor_main_smoke, aes(x=Effect.x,y=Effect.y))+geom_point(size=0.5)+
  geom_smooth(method="lm",formula=y~x)+xlab("Effect main analysis")+ylab("Effect smoking only")+
  ggtitle("all CpG sites, r=0.15, p<2.2e-16") + theme_classic()

cor.test(cor_main_smoke2$Effect.x,cor_main_smoke2$Effect.y)
# data:  cor_main_smoke2$Effect.x and cor_main_smoke2$Effect.y
# t = 63.757, df = 55154, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.2542062 0.2697517
# sample estimates:
#   cor 
# 0.2619959

p2 <- ggplot(cor_main_smoke2, aes(x=Effect.x,y=Effect.y))+geom_point(size=0.5)+
  geom_smooth(method="lm",formula=y~x)+xlab("Effect main analysis")+ylab("Effect smoking only")+
  ggtitle("nominally significant CpG sites, r=0.26, p<2.2e-16")  + theme_classic()

#are significant CpG sites also significant in smoking ?
sig_main_smoke <- AUD_smoke_ann[AUD_smoke_ann$MarkerName %in% AUD_meta$MarkerName[AUD_meta$bon<0.05],]
table(sig_main_smoke$P < 0.05)
#true 16


#non-smoking
cor.test(cor_main_nonsmoke$Effect.x,cor_main_nonsmoke$Effect.y)
# data:  cor_main_nonsmoke$Effect.x and cor_main_nonsmoke$Effect.y
# t = 666.75, df = 707944, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.6196402 0.6225020
# sample estimates:
#   cor 
# 0.6210732
p3 <- ggplot(cor_main_nonsmoke, aes(x=Effect.x,y=Effect.y))+geom_point(size=0.5)+
  geom_smooth(method="lm",formula=y~x)+xlab("Effect main analysis")+ylab("Effect non-smoking only")+
  ggtitle("all CpG sites, r=0.62, p<2.2e-16") + theme_classic()

cor.test(cor_main_nonsmoke2$Effect.x,cor_main_nonsmoke2$Effect.y)
#data:  cor_main_nonsmoke2$Effect.x and cor_main_nonsmoke2$Effect.y
#t = 397.2, df = 46783, p-value < 2.2e-16
#alternative hypothesis: true correlation is not equal to 0
#95 percent confidence interval:
#  0.8761428 0.8802879
#sample estimates:
#  cor 
#0.8782318 
p4 <- ggplot(cor_main_nonsmoke2, aes(x=Effect.x,y=Effect.y))+geom_point(size=0.5)+
  geom_smooth(method="lm",formula=y~x)+xlab("Effect main analysis")+ylab("Effect non-smoking only")+
  ggtitle("nominally significant CpG sites, r=0.88, p<2.2e-16") + theme_classic()

library(ggpubr)
p_sens <- ggarrange(p1,p2,p3,p4,nrow=2,ncol=2)
ggsave("plots/sensitivity_smoking.png",p_sens,dpi = 300, width = 12, height = 12)

p_nonsmoke <- ggarrange(p3,p4,nrow=2)
ggsave("plots/sensitivity_smoking_nonsmoke.png",p_nonsmoke,dpi = 300, width = 6, height = 9)

#are significant CpG sites also significant in smoking ?
sig_main_nonsmoke <- AUD_nonsmoke_ann[AUD_nonsmoke_ann$MarkerName %in% AUD_ann$MarkerName[AUD_ann$bonferroni_bacon<0.05],]
table(sig_main_nonsmoke$P < 0.05)
#true 16

# Sensitivity analysis MA EPIC/MBD-seq 

MA_EPIC_MBD <- read.delim("/path/to/AUD_EPIC_MBD_EZ1.txt")

anno_EPIC_MBD <- EPIC[cg %in% MA_EPIC_MBD$MarkerName][order(chr,pos)]

#FDR-adjustment of p-values and sorting
MA_EPIC_MBD$fdr <-p.adjust(MA_EPIC_MBD$`P.value`, method = "fdr")
MA_EPIC_MBD$bon <-p.adjust(MA_EPIC_MBD$`P.value`, method = "bonferroni")
names(MA_EPIC_MBD)[names(MA_EPIC_MBD)== "P.value"] <- "P"
MA_EPIC_MBD <- MA_EPIC_MBD[order(MA_EPIC_MBD$P),]

MA_EPIC_MBD_ann <- merge(MA_EPIC_MBD, anno_EPIC_MBD, by.x= "MarkerName", by.y = "cg")
MA_EPIC_MBD_ann <- MA_EPIC_MBD_ann[order(MA_EPIC_MBD_ann$P),]
fwrite(MA_EPIC_MBD_ann, "path/to/MA_EPIC_MBD_meta_ann.txt", quote = F, row.names = F, sep = ",")

# Plot correlation of effect sizes 
AUD_ann_subset <- AUD_ann[,c("MarkerName","Effect","P","fdr")] 
MA_EPIC_MBD_ann_subset <- MA_EPIC_MBD_ann[,c("MarkerName","Effect","P","fdr")] 

cor_main_EPIC_MBD <- merge(AUD_ann_subset,MA_EPIC_MBD_ann_subset,by="MarkerName")

# Only for nominal significant CpG sites 
cor_main_EPIC_MBD2 <- cor_main_EPIC_MBD[cor_main_EPIC_MBD$P.x<0.05,]

# Correlatiob 
cor.test(cor_main_EPIC_MBD$Effect.x,cor_main_EPIC_MBD$Effect.y)

# data:  cor_main_EPIC_MBD$Effect.x and cor_main_EPIC_MBD$Effect.y
# t = 40648, df = 708383, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#  0.9997847 0.9997867
# sample estimates:
#       cor 
# 0.9997857 

p5 <- ggplot(cor_main_EPIC_MBD, aes(x=Effect.x,y=Effect.y))+geom_point(size=0.5)+
  xlab("Effect main analysis")+ylab("Effect MA Microarray MBD-seq")+
  ggtitle("all CpG sites, r=0.9998, p<2.2e-16") + theme_classic()

# cor.test(cor_main_EPIC_MBD2$Effect.x,cor_main_EPIC_MBD2$Effect.y)
# data:  cor_main_EPIC_MBD2$Effect.x and cor_main_EPIC_MBD2$Effect.y
# t = 27618, df = 66562, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.9999557 0.9999570
# sample estimates:
#   cor 
# 0.9999564 

p6 <- ggplot(cor_main_EPIC_MBD2, aes(x=Effect.x,y=Effect.y))+geom_point(size=0.5)+
  xlab("Effect main analysis")+ylab("Effect MA Microarray MBD-seq")+
  ggtitle("nominally significant CpG sites, r=1.00, p<2.2e-16") + theme_classic()

p_sens2 <- ggarrange(p5,p6,nrow=2,ncol=1)
ggsave("plots/sensitivity_EPIC_MBD.png",p_sens2,dpi = 300, width = 6, height = 10)



######## PLOTS ######


#Miami Plot
AUD_ann$chr <- as.numeric(AUD_ann$chr)

library(miamiplot)
miami <- ggmiami(data = AUD_ann, 
            split_by = "Effect", split_at = 0, p = "p_corrected", 
            upper_ylab = "Hypermethylation",chr_colors = c("#003E65","#969997"),genome_line = 7.06e-08,genome_line_color = "#003E65",
            suggestive_line = NULL,lower_ylab = "Hypomethylation")+theme(text = element_text(size = 20))
ggsave("plots/Miamiplot.pdf",miami, width=6.5,height=4.5)

########


####plot significant CpG sites
#load individual sumstats
CIMH <- read_table2("/path/to/CIMH_filtered_21Aug2024_LZ.txt")
GSMS <- read_table2("/path/to/GSMS_filtered_21Aug2024_LZ.txt")
GTP <- read_table2("/path/to/GTP_filtered_21Aug2024_LZ.txt")
NESDA <- read_table2("/path/to/NESDA_filtered_21Aug2024_LZ.txt")
NIAAA <- read_table2("/path/to/NIAAA_filtered_21Aug2024_LZ.txt")
UCSF <- read_table2("/path/to/UCSF_filtered_21Aug2024_LZ.txt")
YP <- read_table2("/path/to/YalePenn_filtered_13Sep2024_LZ.txt")

### PLOTS OF INDIVIDUAL CpG SITES ###

#cg24889777
p3_data <- data.frame(cohort=c("CIMH","GTP","NIAAA","YP","NESDA","GSMS", "META"),
                      effect=c(CIMH$BETA[CIMH$PROBEID=="cg24889777"],GTP$BETA[GTP$PROBEID=="cg24889777"],
                               NIAAA$BETA[NIAAA$PROBEID=="cg24889777"],YP$BETA[YP$PROBEID=="cg24889777"],
                               NESDA$BETA[NESDA$PROBEID=="cg24889777"],GSMS$BETA[GSMS$PROBEID=="cg24889777"],
                               AUD_ann$Effect[AUD_ann$MarkerName=="cg24889777"]),
                      se=c(CIMH$SE[CIMH$PROBEID=="cg24889777"],GTP$SE[GTP$PROBEID=="cg24889777"],
                           NIAAA$SE[NIAAA$PROBEID=="cg24889777"],UCSF$SE[UCSF$PROBEID=="cg24889777"],
                           YP$SE[YP$PROBEID=="cg24889777"],NESDA$SE[NESDA$PROBEID=="cg24889777"],
                           GSMS$SE[GSMS$PROBEID=="cg24889777"],
                           AUD_ann$StdErr[AUD_ann$MarkerName=="cg24889777"]),
                      ord=c("META","YP","NIAAA","NESDA","GTP","GSMS","CIMH"),
                      color=c("cohort","cohort","cohort","cohort","cohort","cohort","meta"))
        
p3_data$upper <- p3_data$effect+p3_data$se
p3_data$lower <- p3_data$effect-p3_data$se

plot3 <- ggplot(p3_data, aes(y = factor(cohort,ord), x = effect)) +
  geom_point(shape = c(19,19,19,19,19,19,18), size = c(5,5,5,5,5,5,10)) +  
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25) +
  geom_vline(xintercept = 0, color = "#000000", linetype = "dashed", cex = 1, alpha = 0.5) +
  ggtitle("cg24889777 (LOC100505942)") +
  xlab("Effect Size") + 
  ylab(" ") + 
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"),
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.text.x.bottom = element_text(size = 12, colour = "black"),
        axis.title.x = element_text(size = 12, colour = "black"))

ggsave("plots/cg24889777_LOC100505942.png", plot3)


#cg18394552
p1_data <- data.frame(cohort=c("CIMH","GTP","NIAAA","UCSF","YP","META"),
                      effect=c(CIMH$BETA[CIMH$PROBEID=="cg18394552"],GTP$BETA[GTP$PROBEID=="cg18394552"],
                               NIAAA$BETA[NIAAA$PROBEID=="cg18394552"],UCSF$BETA[UCSF$PROBEID=="cg18394552"],
                               YP$BETA[YP$PROBEID=="cg18394552"],AUD_ann$Effect[AUD_ann$MarkerName=="cg18394552"]),
                      se=c(CIMH$SE[CIMH$PROBEID=="cg18394552"],GTP$SE[GTP$PROBEID=="cg18394552"],
                           NIAAA$SE[NIAAA$PROBEID=="cg18394552"],UCSF$SE[UCSF$PROBEID=="cg18394552"],
                           YP$SE[YP$PROBEID=="cg18394552"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg18394552"]),
                      ord=c("META","YP","UCSF","NIAAA","GTP","CIMH"),
                      color=c("cohort","cohort","cohort","cohort","cohort","meta"))
p1_data$upper <- p1_data$effect+p1_data$se
p1_data$lower <- p1_data$effect-p1_data$se

plot1 <- ggplot(p1_data, aes(y = factor(cohort,ord), x = effect)) +
  geom_point(shape = c(19,19,19,19,19,18), size = c(5,5,5,5,5,10)) +  
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25) +
  geom_vline(xintercept = 0, color = "#000000", linetype = "dashed", cex = 1, alpha = 0.5) +
  ggtitle("cg18394552 (intergenic)") +
  xlab("Effect Size") + 
  ylab(" ") + 
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"),
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.text.x.bottom = element_text(size = 12, colour = "black"),
        axis.title.x = element_text(size = 12, colour = "black"))

ggsave("plots/cg18394552.png", plot1)



#cg03546163
p4_data <- data.frame(cohort=c("CIMH","GTP","NIAAA","YP","META"),
                      effect=c(CIMH$BETA[CIMH$PROBEID=="cg03546163"],GTP$BETA[GTP$PROBEID=="cg03546163"],
                               NIAAA$BETA[NIAAA$PROBEID=="cg03546163"],YP$BETA[YP$PROBEID=="cg03546163"],
                               AUD_ann$Effect[AUD_ann$MarkerName=="cg03546163"]),
                      se=c(CIMH$SE[CIMH$PROBEID=="cg03546163"],GTP$SE[GTP$PROBEID=="cg03546163"],
                           NIAAA$SE[NIAAA$PROBEID=="cg03546163"],YP$SE[YP$PROBEID=="cg03546163"],
                           AUD_ann$StdErr[AUD_ann$MarkerName=="cg03546163"]),
                      ord=c("META","YP","NIAAA","GTP","CIMH"),
                      color=c("cohort","cohort","cohort","cohort","meta")
                      )
p4_data$upper <- p4_data$effect+p4_data$se
p4_data$lower <- p4_data$effect-p4_data$se

plot4 <- ggplot(p4_data, aes(y = factor(cohort,ord), x = effect)) +
  geom_point(shape = c(19,19,19,19,18), size = c(5,5,5,5,10)) +  
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25) +
  geom_vline(xintercept = 0, color = "#000000", linetype = "dashed", cex = 1, alpha = 0.5) +
  ggtitle("cg03546163 (FKBP5)") +
  xlab("Effect Size") + 
  ylab(" ") + 
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"),
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.text.x.bottom = element_text(size = 12, colour = "black"),
        axis.title.x = element_text(size = 12, colour = "black"))

ggsave("plots/cg03546163_FKBP5.png", plot4)

#cg12510140
p7_data <- data.frame(cohort=c("CIMH","GTP","NIAAA","YP","NESDA","GSMS","META"),
                      effect=c(CIMH$BETA[CIMH$PROBEID=="cg12510140"],GTP$BETA[GTP$PROBEID=="cg12510140"],
                               NIAAA$BETA[NIAAA$PROBEID=="cg12510140"],YP$BETA[YP$PROBEID=="cg12510140"],NESDA$BETA[NESDA$PROBEID=="cg12510140"],
                               GSMS$BETA[GSMS$PROBEID=="cg12510140"],AUD_ann$Effect[AUD_ann$MarkerName=="cg12510140"]),
                      se=c(CIMH$SE[CIMH$PROBEID=="cg12510140"],GTP$SE[GTP$PROBEID=="cg12510140"],
                           NIAAA$SE[NIAAA$PROBEID=="cg12510140"],
                           YP$SE[YP$PROBEID=="cg12510140"],NESDA$SE[NESDA$PROBEID=="cg12510140"],
                           GSMS$SE[GSMS$PROBEID=="cg12510140"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg12510140"]),
                      ord=c("META","YP","NIAAA","NESDA","GTP","GSMS","CIMH"),
                      color=c("cohort","cohort","cohort","cohort","cohort","cohort","meta"))

p7_data$upper <- p7_data$effect+p7_data$se
p7_data$lower <- p7_data$effect-p7_data$se

plot7 <- ggplot(p7_data, aes(y = factor(cohort,ord), x = effect)) +
  geom_point(shape = c(19,19,19,19,19,19,18), size = c(5,5,5,5,5,5,10)) +  
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25) +
  geom_vline(xintercept = 0, color = "#000000", linetype = "dashed", cex = 1, alpha = 0.5) +
  ggtitle("cg12510140 (CES3)") +
  xlab("Effect Size") + 
  ylab(" ") + 
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"),
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.text.x.bottom = element_text(size = 12, colour = "black"),
        axis.title.x = element_text(size = 12, colour = "black"))

ggsave("plots/cg12510140_CES3.png", plot7)


#CNNM4
#cg14817906
p5_data <- data.frame(cohort=c("CIMH","GTP","NIAAA","UCSF","YP","NESDA","GSMS","META"),
                      effect=c(CIMH$BETA[CIMH$PROBEID=="cg14817906"],GTP$BETA[GTP$PROBEID=="cg14817906"],
                               NIAAA$BETA[NIAAA$PROBEID=="cg14817906"],UCSF$BETA[UCSF$PROBEID=="cg14817906"],
                               YP$BETA[YP$PROBEID=="cg14817906"],NESDA$BETA[NESDA$PROBEID=="cg14817906"],
                               GSMS$BETA[GSMS$PROBEID=="cg14817906"],AUD_ann$Effect[AUD_ann$MarkerName=="cg14817906"]),
                      se=c(CIMH$SE[CIMH$PROBEID=="cg14817906"],GTP$SE[GTP$PROBEID=="cg14817906"],
                           NIAAA$SE[NIAAA$PROBEID=="cg14817906"],UCSF$SE[UCSF$PROBEID=="cg14817906"],
                           YP$SE[YP$PROBEID=="cg14817906"],NESDA$SE[NESDA$PROBEID=="cg14817906"],
                           GSMS$SE[GSMS$PROBEID=="cg14817906"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg14817906"]),
                      ord=c("META","YP","UCSF","NIAAA","NESDA","GTP","GSMS","CIMH"),
                      color=c("cohort","cohort","cohort","cohort","cohort","cohort","cohort","meta"))
p5_data$upper <- p5_data$effect+p5_data$se
p5_data$lower <- p5_data$effect-p5_data$se

plot5 <- ggplot(p5_data, aes(y = factor(cohort,ord), x = effect)) +
  geom_point(shape = c(19,19,19,19,19,19,19,18), size = c(5,5,5,5,5,5,5,10)) +  
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25) +
  geom_vline(xintercept = 0, color = "#000000", linetype = "dashed", cex = 1, alpha = 0.5) +
  ggtitle("cg14817906 (CNNM4)") +
  xlab("Effect Size") + 
  ylab(" ") + 
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"),
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.text.x.bottom = element_text(size = 12, colour = "black"),
        axis.title.x = element_text(size = 12, colour = "black"))

ggsave("plots/cg14817906_CNNM4.png", plot5)

#cg13189264
p6_data <- data.frame(cohort=c("CIMH","GTP","NIAAA","YP","NESDA","GSMS","META"),
                      effect=c(CIMH$BETA[CIMH$PROBEID=="cg13189264"],GTP$BETA[GTP$PROBEID=="cg13189264"],
                               NIAAA$BETA[NIAAA$PROBEID=="cg13189264"],YP$BETA[YP$PROBEID=="cg13189264"],
                               NESDA$BETA[NESDA$PROBEID=="cg13189264"],GSMS$BETA[GSMS$PROBEID=="cg13189264"],
                               AUD_ann$Effect[AUD_ann$MarkerName=="cg13189264"]),
                      se=c(CIMH$SE[CIMH$PROBEID=="cg13189264"],GTP$SE[GTP$PROBEID=="cg13189264"],
                           NIAAA$SE[NIAAA$PROBEID=="cg13189264"],UCSF$SE[UCSF$PROBEID=="cg13189264"],
                           YP$SE[YP$PROBEID=="cg13189264"],NESDA$SE[NESDA$PROBEID=="cg13189264"],
                           GSMS$SE[GSMS$PROBEID=="cg13189264"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg13189264"]),
                      ord=c("META","YP","NIAAA","NESDA","GTP","GSMS","CIMH"),
                      color=c("cohort","cohort","cohort","cohort","cohort","cohort","meta"))
p6_data$upper <- p6_data$effect+p6_data$se
p6_data$lower <- p6_data$effect-p6_data$se

plot6 <- ggplot(p6_data, aes(y = factor(cohort,ord), x = effect)) +
  geom_point(shape = c(19,19,19,19,19,19,18), size = c(5,5,5,5,5,5,10)) +  
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25) +
  geom_vline(xintercept = 0, color = "#000000", linetype = "dashed", cex = 1, alpha = 0.5) +
  ggtitle("cg13189264 (SLC6A17)") +
  xlab("Effect Size") + 
  ylab(" ") + 
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"),
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.text.x.bottom = element_text(size = 12, colour = "black"),
        axis.title.x = element_text(size = 12, colour = "black"))

ggsave("plots/cg13189264_SLC6A17.png", plot6)

#AMBRA1
#cg16371518
p2_data <- data.frame(cohort=c("CIMH","GTP","NIAAA","UCSF","YP","NESDA","GSMS","META"),
                      effect=c(CIMH$BETA[CIMH$PROBEID=="cg16371518"],GTP$BETA[GTP$PROBEID=="cg16371518"],
                               NIAAA$BETA[NIAAA$PROBEID=="cg16371518"],UCSF$BETA[UCSF$PROBEID=="cg16371518"],
                               YP$BETA[YP$PROBEID=="cg16371518"],NESDA$BETA[NESDA$PROBEID=="cg16371518"],
                               GSMS$BETA[GSMS$PROBEID=="cg16371518"],AUD_ann$Effect[AUD_ann$MarkerName=="cg16371518"]),
                      se=c(CIMH$SE[CIMH$PROBEID=="cg16371518"],GTP$SE[GTP$PROBEID=="cg16371518"],
                           NIAAA$SE[NIAAA$PROBEID=="cg16371518"],UCSF$SE[UCSF$PROBEID=="cg16371518"],
                           YP$SE[YP$PROBEID=="cg16371518"],NESDA$SE[NESDA$PROBEID=="cg16371518"],
                           GSMS$SE[GSMS$PROBEID=="cg16371518"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg16371518"]),
                      ord=c("META","YP","UCSF","NIAAA","NESDA","GTP","GSMS","CIMH"),
                      color=c("cohort","cohort","cohort","cohort","cohort","cohort","cohort","meta"))
p2_data$upper <- p2_data$effect+p2_data$se
p2_data$lower <- p2_data$effect-p2_data$se

plot2 <- ggplot(p2_data, aes(y = factor(cohort,ord), x = effect)) +
  geom_point(shape = c(19,19,19,19,19,19,19,18), size = c(5,5,5,5,5,5,5,10)) +  
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25) +
  geom_vline(xintercept = 0, color = "#000000", linetype = "dashed", cex = 1, alpha = 0.5) +
  ggtitle("cg16371518 (AMBRA1)") +
  xlab("Effect Size") + 
  ylab(" ") + 
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"),
        axis.text.y = element_text(size = 12, colour = "black"),
        axis.text.x.bottom = element_text(size = 12, colour = "black"),
        axis.title.x = element_text(size = 12, colour = "black"))

ggsave("plots/cg16371518_AMBRA1.png", plot2)

library(ggpubr)
plot_CpGs <- ggarrange(plot3, plot1, plot2, plot5, plot6, plot7, nrow=2, ncol=3)
ggsave(file="CpG_plot.png", width=12, height = 6)
