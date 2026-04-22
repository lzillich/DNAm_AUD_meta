#Quality Control of EWAS results - EPIC

library(readr)
library(data.table)
library(QCEWAS)

#Step 1: read files
## annotation file
EPIC <- read_table2("path/to/annotation") #Illumina manifest
colnames(EPIC) <- c("CHR","MAPINFO","TARGETID","GENE")

## read cross-reactive probes and snps
#  https://doi.org/10.1186/s13059-016-1066-1
setwd("/path/to")

crossreact = fread("13059_2016_1066_MOESM1_ESM.csv")                                # cross hypbridizing probes

cgsnp = fread("13059_2016_1066_MOESM4_ESM.csv")[AF>0.01|EUR_AF>0.01|AFR_AF>0.01]    # snp in cg site
cgsnp1 = cgsnp[!grepl(";",EUR_AF)][abs(as.numeric(EUR_AF)-.5)<0.49,PROBE]
cgsnp2 = cgsnp[grepl(";",EUR_AF)][,.(EUR_AF=as.numeric(unlist(strsplit(EUR_AF,";")))),by="PROBE"][abs(EUR_AF-0.5)<0.49,PROBE]
cgsnp3 = cgsnp[!grepl(";",AFR_AF)][abs(as.numeric(AFR_AF)-.5)<0.49,PROBE]
cgsnp4 = cgsnp[grepl(";",AFR_AF)][,.(AFR_AF=as.numeric(unlist(strsplit(AFR_AF,";")))),by="PROBE"][abs(AFR_AF-0.5)<0.49,PROBE]
cgsnp5 = cgsnp[!grepl(";",AF)][abs(as.numeric(AF)-.5)<0.49,PROBE]
cgsnp6 = cgsnp[grepl(";",AF)][,.(AF=as.numeric(unlist(strsplit(AF,";")))),by="PROBE"][abs(AF-0.5)<0.49,PROBE]

sbesnp = fread("13059_2016_1066_MOESM5_ESM.csv")[AF>0.01|EUR_AF>0.01|AFR_AF>0.01]   # snp at single base extension
sbesnp1 = sbesnp[!grepl(";",EUR_AF)][abs(as.numeric(EUR_AF)-.5)<0.49,PROBE]
sbesnp2 = sbesnp[grepl(";",EUR_AF)][,.(EUR_AF=as.numeric(unlist(strsplit(EUR_AF,";")))),by="PROBE"][abs(EUR_AF-0.5)<0.49,PROBE]
sbesnp3 = sbesnp[!grepl(";",AFR_AF)][abs(as.numeric(AFR_AF)-.5)<0.49,PROBE]
sbesnp4 = sbesnp[grepl(";",AFR_AF)][,.(AFR_AF=as.numeric(unlist(strsplit(AFR_AF,";")))),by="PROBE"][abs(AFR_AF-0.5)<0.49,PROBE]
sbesnp5 = sbesnp[!grepl(";",AF)][abs(as.numeric(AF)-.5)<0.49,PROBE]
sbesnp6 = sbesnp[grepl(";",AF)][,.(AF=as.numeric(unlist(strsplit(AF,";")))),by="PROBE"][abs(AF-0.5)<0.49,PROBE]

probesnp = fread("13059_2016_1066_MOESM6_ESM.csv")[AF>0.01|EUR_AF>0.01|AFR_AF>0.01] # snp in probe sequence with MAF>0.01
probesnp1 = probesnp[!grepl(";",EUR_AF)][abs(as.numeric(EUR_AF)-.5)<0.49,PROBE]
probesnp2 = probesnp[grepl(";",EUR_AF)][,.(EUR_AF=as.numeric(unlist(strsplit(EUR_AF,";")))),by="PROBE"][abs(EUR_AF-0.5)<0.49,PROBE]
probesnp3 = probesnp[!grepl(";",AFR_AF)][abs(as.numeric(AFR_AF)-.5)<0.49,PROBE]
probesnp4 = probesnp[grepl(";",AFR_AF)][,.(AFR_AF=as.numeric(unlist(strsplit(AFR_AF,";")))),by="PROBE"][abs(AFR_AF-0.5)<0.49,PROBE]
probesnp5 = probesnp[!grepl(";",AF)][abs(as.numeric(AF)-.5)<0.49,PROBE]
probesnp6 = probesnp[grepl(";",AF)][,.(AF=as.numeric(unlist(strsplit(AF,";")))),by="PROBE"][abs(AF-0.5)<0.49,PROBE]


#Step 2: read results files main analysis
setwd("/path/to")

main_models <- read_delim("main_models.zip", 
                              delim = ";", escape_double = FALSE, trim_ws = TRUE)

colnames(main_models)[1] <- "PROBEID"


#Step 3: filter SNPs
sites2rm = unique(c(crossreact$V1,
                    cgsnp1,cgsnp2,cgsnp3,cgsnp4,cgsnp5,cgsnp6,
                    sbesnp1,sbesnp2,sbesnp3,sbesnp4,sbesnp5,sbesnp6,
                    probesnp1,probesnp2,probesnp3,probesnp4,probesnp5,probesnp6))
main_models = main_models[!(main_models$PROBEID %in% sites2rm),] # filter sites


#Step 4: run EWAS QC, create output table
EWAS_QC(main_models,EPIC,"cohort_name")

#write file
write.table(main_models,"/path/to"), sep=" ",quote = F, row.names = F)
