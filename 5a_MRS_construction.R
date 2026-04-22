####################################################
THIS SCRIPT HAS BEEN ADAPTED FROM CHEN ET AL. (2023)
"PRUNING AND THRESHOLDING APPROACH FOR METHYLATION 
RISK SCORES IN MULTI-ANCESTRY POPULATIONS"
EPIGENETICS, 2023
DOI: 10.1080/15592294.2023.2187172
####################################################
THE ORIGINAL SCRIPTS CAN BE FOUND UNDER:
github.com/jche453/Pruning-Thresholding-MRS


#####################################
##############STEP ONE###############
#####################################
#####################################

setwd("/path/to/")

`%notin%` <- Negate(`%in%`)

library(readr)
library(data.table)
library(dplyr)
library(haven)

# Load phenotypes file of target sample
pheno <- fread("pheno_validation_cohort.txt")

# Load DNA methylation (beta) file of target sample
betas = get(load("beta_QN_filtered.RData"))
betas <- betas[complete.cases(betas),]   #exclude all probes with missings
betas = data.frame(t(betas))

save(betas, file="MRS/betas.RData")


##########################################################
###Run cmr function to generate Co-methylation regions####
##########################################################

### Generate co-methylated regions ###
#install.packages("comeback_1.0.1.tar.gz", repos = NULL, type="source")
#comeback_0.1.0.tar.gz can be found at https://bitbucket.org/flopflip/comeback.

library(comeback)
#load function downloaded from github: github.com/jche453/Pruning-Thresholding-MRS
source("MRS/MRS_func.R")

cmrs <- cmr(Mdata = betas, corlo = 0.3)
#cmrs is the output from cmr(), and saved all the co-methylation regions in a list
save(cmrs, file="MRS/CMR.RData")

load("MRS/CMR.RData")

# To generate Co-methylation regions dataframe for later analysis, 
# you can either input cmrs calculated from your own dataset,
CoMeRegion = GenCoMeRegion(cmrs = cmrs, beta = betas, Overlap = F)

#CoMeRegion is a matrix that assigned a unique number to each co-methylation region
save(CoMeRegion, file = "MRS/CoMeRegion.rda")

#####################################
##############STEP TWO###############
#####################################
### Calculate MRS
library(robustHD)

# Load real phenotype and methylation data
DNAm <- betas
DNAm = t(DNAm)

library(data.table)
###Load AUD summary statistics from discovery dataset
SS_AUD <- fread("AUD_meta_ann_bacon.txt")

#The summary statistics file should have at least four columns: CpGs names, beta coefficient, 
#standand errors and p-values
SS = SS_AUD[,c("MarkerName", "Effect", "StdErr", "p_corrected")]
#change the columns according to your dataset, 1st: CpGs, 2nd: coefficients, 3rd: SE and 4th: p-value
#Rename the column names as "Marker", "BETA" and "Pvalue"
colnames(SS) = c("Marker", "BETA", "SE", "Pvalue")
head(SS)
#Get the smallest p-value
minpvalue = min(SS$Pvalue[SS$Pvalue != 0])
minpvalue = sapply(strsplit(as.character(minpvalue), "-"), "[", 2)

###Load Co-methylation regions for LURIC -> CoMeRegion
load("PGC_SUD/4_AUD_meta-analysis/6_meta_analysis/8_MRS/CoMeRegion.rda")
#Specify how p-value threshold, for example, if you want 5 * 10 ^ (-2), specify pthread to be 2
Pthred = 2:minpvalue
MRS = GenMRS(betas, SS, Pthred, CoMeRegion, CoMeBack = T, weightSE = F)
#Basic information of MRS
write.csv(MRS$pvalueinfo, "MRS/MRS_SE_pvalueinfo_bacon.csv", row.names = F)
write.csv(MRS$MRS, "MRS/MRS_SE_bacon.csv", row.names = F)


#####################################
##############STEP THREE#############
#####################################

#Compare prediction performance of MRS and select the optimized MRS

head(pheno)
#pheno needs to have at least one column called "ID" that matches beta file's rownames, 
#and another column called "pheno" for phenotype (e.g. prenatal smoking)

pheno2 <- pheno[,c("ID","total_alc","sex","labdate","birthday")]

#Merge MRS data and Phenotype data
MRS_Pheno = merge(MRS$MRS, pheno2, by = "ID")
fwrite(MRS_Pheno, "MRS/MRS_pheno_bacon.txt", sep=";", quote=F, row.names = F)


#Prediction performance of all MRS would be saved in CorResults
CorResults = matrix(NA, ncol(MRS$MRS)-1, 1)
rownames(CorResults) = colnames(MRS$MRS)[-1]
for (j in 2:ncol(MRS$MRS)){
  CorResults[(j-1),1] = cor(MRS_Pheno[,j], MRS_Pheno$total_alc, use = "complete")^2
}


#for (j in 2:19){
#  CorResults[(j-1),1] = cor(MRS_Pheno[,j], MRS_Pheno$total_alc, use = "complete")^2
#}

#delete empty threshold
#CorResults <- CorResults[1:18,]

CorResults = data.frame(CorResults)
colnames(CorResults) = "R2"
#Maximum prediction
max(CorResults)
#P-value threshold that leads to maximum prediction
MaxPNumber = which(CorResults == max(CorResults))
MaxPNumber
rownames(CorResults)[MaxPNumber] #"P5e-07"

#Plot figures
library(ggplot2)
CorResults[,"Pvalue"] = as.numeric(sapply(strsplit(rownames(CorResults), "P5e."), "[", 2))
CorResults[is.na(CorResults$Pvalue),"Pvalue"] = -log10(as.numeric(sapply(strsplit(rownames(CorResults)[is.na(CorResults$Pvalue)], "P"), "[", 2))/5)
plotMRS <- ggplot(aes(x = Pvalue, y = R2), data = CorResults) +
  geom_line(size = 1.3)+
  geom_point() +
  scale_y_continuous(name="Prediction accuracy") +
  scale_x_continuous(name = "-log10(P-value/5)") +
  scale_color_brewer(palette="Paired") + 
  ggtitle("") +
  theme( plot.title = element_text(hjust = 0.5), #Adjusts the text properties of the plot title
         axis.line = element_line(colour = "black"), #Adds axis lines in black color
         panel.background = element_blank(), #Removes gray background
         axis.ticks = element_blank(), #Removes axis tick marks
         legend.title = element_blank(),
         legend.position = "bottom"
  )
ggsave("MRS/CorResults_bacon.png", plot =plotMRS, height = 6, width = 6) 



