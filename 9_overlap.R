# overlap with published cohort-EWASs and EWASs from postmortem human brain 

#load libraries
library(readxl)
library(readr)
library(data.table)
library(ggplot2)

setwd("path/to")

#methylation_results_cohorts.xlsx is an excel file consisting of Supplementary Tables from 
  #Lohoff et al. (2021) Molecular Psychiatry
  #Clark et al. (2022) Addiction Biology
  #Witt et al. (2019) Addiction
  #Lohoff et al. (2022) Molecular Pschyiatry

NIAAA <- read_excel("methylation_results_cohorts.xlsx", 
                    sheet = "NIAAA")

clark <- read_excel("methylation_results_cohorts.xlsx", 
                    sheet = "Clark")

witt <- read_excel("methylation_results_cohorts.xlsx", 
                    sheet = "Witt")


lohoff <- read_excel("methylation_results_cohorts.xlsx", 
                     sheet = "Lohoff")

meta <- fread("AUD_meta_ann.txt")
meta_full <- meta
#meta sig
meta <- meta[meta$bonferroni_bacon<0.05,]

#annotate clark
EPIC <- read_table2("EPIC_manifest.txt")
colnames(EPIC) <- c("CHR","MAPINFO","TARGETID","GENE")


clark$chr_pos <- paste(clark$chr,clark$position,sep="_")
EPIC$chr_pos <- paste(EPIC$CHR,EPIC$MAPINFO,sep="_")
clark_red <- merge(clark, EPIC[,3:5], by="chr_pos", all.x = T)             

  #replace NAs in cg with chr_pos
clark2 <- clark_red[!is.na(clark_red$cg),]
clark_red$cg[is.na(clark_red$cg)] <- clark_red$chr_pos[is.na(clark_red$cg)]

results <- list(Meta = meta$MarkerName,
                Lohoff_AUD = NIAAA$cg,
                Lohoff_ALC = lohoff$ID,
                Witt = witt$CpG,
                Clark = clark_red$cg)


library(UpSetR)
upset_plot <- upset(fromList(results), sets = c("Meta", "Lohoff_AUD", "Clark", "Witt", "Lohoff_ALC"))

png("cohort_rep/upsetplot.png", width = 480, height=300)
upset_plot
dev.off()


#how many sites overlap between alcohol consumption EWAS and meta-analysis?
table(meta$MarkerName %in% lohoff$ID)

#include direction
meta_hyper <- meta[meta$Effect>0,]
meta_hypo <- meta[meta$Effect<0,]

lohoff_hyper <- lohoff[lohoff$Zscore>0,]
lohoff_hypo <- lohoff[lohoff$Zscore<0,]

table(meta_hyper$MarkerName %in% lohoff_hyper$ID)
table(meta_hypo$MarkerName %in% lohoff_hypo$ID)

meta$alc <- ifelse(meta$MarkerName %in% lohoff$ID,"yes","no")

write.table(meta, file="cohort_rep/meta_with_alc_info.csv", sep=",", row.names = F,quote=F)

#check overlap
overlap <- merge(meta, lohoff, by.x="MarkerName", by.y = "ID")

plot(overlap$Effect, overlap$Zscore)


#plot
overlap$corr <- 
  with(overlap, ifelse(Effect < 0 & Zscore > 0, "META down - Lohoff up",
                       ifelse(Effect > 0 & Zscore > 0, "META up - Lohoff up", 
                              ifelse(Effect < 0 & Zscore < 0,"META down - Lohoff down",
                                     "META up - Lohoff down"))))
overlap$corr <- 
  factor(overlap$corr, 
         ordered = TRUE, 
         levels = c("META down - Lohoff up","META up - Lohoff down","META down - Lohoff down" ,"META up - Lohoff up"))

customPlot <- list(
  theme_minimal(base_size = 12), 
  scale_fill_manual(values=c("#BE0028","#004B96")), 
  scale_colour_manual(values=c("#BE0028","#004B96"))
)

library(ggrepel)

ggplot(overlap , aes(x=Effect, y=Zscore,colour=corr)) + geom_point(size=2) +
  xlab("Alcohol Use Disorder (META)")+
  ylab("Alcohol Consumption (Lohoff)")+
  theme(panel.border = element_rect(colour = "black", fill=NA, size=2))+
  customPlot+geom_hline(aes(yintercept = 0),size=0.5) + 
  geom_vline(aes(xintercept = 0),size=0.5) +
  theme(panel.border = element_rect(colour = "black", fill=NA, linewidth =2))
ggsave("cohort_rep/META_comparison.png", width = 6, height = 4, dpi=600)



#hypergeometric test - Fisher exact test
length(union(lohoff$ID,meta$MarkerName)) #2660 #2557
length(setdiff(lohoff$ID,meta$MarkerName)) #2378 #2439
length(setdiff(meta$MarkerName,lohoff$ID)) #156 #53
length(intersect(lohoff$ID,meta$MarkerName)) #126 #65

testmat <- matrix(c(720000-2660,2378,156,126),nrow = 2)
testmat <- matrix(c(720000-2557,2439,53,35),nrow = 2)

fisher.test(testmat, alternative = "greater")


#overlap with brain findings
#white

#brain_results_white.xlsx is based on the supplementary material in White et al. (2023) Biological Psychiatry Global Open Science

library(readxl)
white <- read_excel("cohort_rep/brain_results_white.xlsx", 
                    sheet = "Bacon corrected", col_types = c("text", 
                                                             "numeric", "numeric", "numeric", 
                                                             "numeric", "numeric", "numeric", 
                                                             "numeric", "numeric", "numeric", 
                                                             "numeric", "numeric", "numeric", "numeric", 
                                                             "numeric", "numeric", "numeric", "numeric", 
                                                             "numeric", "numeric", "numeric", "numeric",
                                                             "numeric", "numeric", "numeric", "numeric", 
                                                             "numeric", "numeric", "numeric", "numeric", 
                                                             "numeric","numeric", "numeric"), na = "NA")



BA9_sig <- white$probe[white$Bacon_FDR_DLPFC_M<0.05 &!is.na(white$Bacon_FDR_DLPFC_M)]
NAc_sig <- white$probe[white$Bacon_FDR_NAc_M<0.05 &!is.na(white$Bacon_FDR_NAc_M)]

BA9_sug <- white$probe[white$Bacon_P_DLPFC_M<0.00001 &!is.na(white$Bacon_P_DLPFC_M)]
NAc_sug <- white$probe[white$Bacon_P_NAc_M<0.00001 &!is.na(white$Bacon_P_NAc_M)]

#Meta-Analyse
BA9_meta <- read_excel("cohort_rep/brain_results_white_meta.xlsx", 
                       sheet = "DLPFC+BA9")

NAc_meta <- read_excel("cohort_rep/brain_results_white_meta.xlsx", 
                       sheet = "NAc+VS")

BA9_meta_sig <- BA9_meta$probe[BA9_meta$FDR< 0.05 &!is.na(BA9_meta$FDR)]
NAc_meta_sig <- NAc_meta$probe[NAc_meta$FDR< 0.05 &!is.na(NAc_meta$FDR)]

BA9_meta_sug <- BA9_meta$probe[BA9_meta$`P-value`<0.00001 &!is.na(BA9_meta$`P-value`)]
NAc_meta_sug <- NAc_meta$probe[NAc_meta$`P-value`<0.00001 &!is.na(NAc_meta$`P-value`)]


#zillich

# Zillich2022.xlsx is based on the supplementary tables S3a-S3e from Zillich et al. (2022) Neuropsychopharmacology

ZI_CN <- read_excel("cohort_rep/Zillich2022.xlsx", 
                          sheet = "S3d Top 100 CN", na = "NA", 
                          skip = 2)

ZI_VS <- read_excel("cohort_rep/Zillich2022.xlsx", 
                    sheet = "S3e Top 100 VS", na = "NA", 
                    skip = 2)

ZI_BA9 <- read_excel("cohort_rep/Zillich2022.xlsx", 
                    sheet = "S3b Top 100 BA9", na = "NA", 
                    skip = 2)

ZI_PUT <- read_excel("cohort_rep/Zillich2022.xlsx", 
                    sheet = "S3c Top 100 PUT", na = "NA", 
                    skip = 2)

ZI_ACC <- read_excel("cohort_rep/Zillich2022.xlsx", 
                    sheet = "S3a Top 100 ACC", na = "NA", 
                    skip = 2)

ZI_BA9_sug <- ZI_BA9$CG[ZI_BA9$P<0.00001]
ZI_NAc_sug <- ZI_VS$CG[ZI_VS$P<0.00001]
ZI_CN_sug <- ZI_CN$CG[ZI_CN$P<0.00001]
ZI_PUT_sug <- ZI_PUT$CG[ZI_PUT$P<0.00001]
ZI_ACC_sug <- ZI_ACC$CG[ZI_ACC$P<0.00001]


results_brain <- list(Meta = meta$MarkerName,
                White_NAc = NAc_sug,
                White_DLPFC = BA9_sug,
                Zillich_DLPFC = ZI_BA9_sug,
                Zillich_PUT = ZI_PUT_sug,
                Zillich_CN = ZI_CN_sug,
                Zillich_VS = ZI_NAc_sug,
                Zillich_ACC = ZI_ACC_sug)


library(UpSetR)
upset_brain <- upset(fromList(results_brain), sets = c("Meta", "White_NAc", "Zillich_VS","White_DLPFC", "Zillich_DLPFC",
                                                 "Zillich_PUT", "Zillich_CN","Zillich_ACC"))

png("cohort_rep/upsetplot_brain.png", width = 2800, height=2100, res=400)
upset_brain
dev.off()
