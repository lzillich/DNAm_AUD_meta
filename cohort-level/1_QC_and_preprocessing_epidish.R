## DNA methylation signatures of AUD and alcohol consumption 
## Filtering of probes and normalisation written by Benjamin Lehne (Imperial College London), adapted by Lea Zillich and Josef Frank
## contact: Lea Zillich (lea.zillich@zi-mannheim.de)


########## QC and preprocessing #############
#Please specify:
dir_gen <- "AUD_MA_PGC/5_test_scripts/QC/"                      #working directory    
dir_idat <- "/daten/rohdaten/"                                  #path to parent folder of idat files
dir_aux <- "/"                                                  #path to auxiliary files
array <- "IlluminaHumanMethylationEPIC"                         #array which was used either "IlluminaHumanMethylationEPIC" or "IlluminaHumanMethylation450k"
anno_type <- "ilm10b4.hg19"                                     #select type of annotation
cohort_name <- "CIMH"                                           #cohort name
samplesheet_name <- "SampleSheet_2016-066-ILL_N=302.csv"        #Phenotype file that contains the column "Basename", which is Chip_Position e.g. 2002356492_R01P03
initial = "LZ"                                                  #please indicate your initials

#thresholds should be used for all cohorts
thres=1E-16                                                     #detection p-value threshold
callrate.thres=0.95                                             #callrate threshold
bc_threshold <- "0.05"                                          #beadcount threshold: percentage of samples with beadcounts < 3

#Please download the illumina annotation file corresponding to the version of the array used in your study.
#Please indicate the path to the file here:
annofile = "/anno/infinium-methylationepic-v-1-0-b4-manifest-file.csv"      #EPIC

  
####### START QUALITY CONTROL #############
#From here on, the script should run without any further adjustments. 
#If you encounter problems, please contact Lea Zillich (lea.zillich@zi-mannheim.de)

#loading packages
library(data.table)
library(magrittr)
library(minfi)
library(wateRmelon)
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
library(IlluminaHumanMethylationEPICmanifest)
library(ENmix)
library(readr)
library(readxl)
library(varhandle)
library(FlowSorted.Blood.EPIC)
library(utils)
library(matrixStats)
library(crayon)
library(EpiDISH)

#Step 1: read sample sheet
setwd(dir_idat)
samplesheet <- fread(samplesheet_name)

#Step 2: read idat files
  
#read data
#merge named matrices with heterogeneous rownames
# keep only intersection
setwd(dir_idat)
filenames <- sort(unique(sub("_(Grn|Red).*","",dir(rec=T,pattern='.*idat'))))
if (length(filenames)<1) stop("No idat files found, please check, if the directory dir_idat is correct.")


locations = data.frame(Basename=filenames, Slide = sub(".*/([^_]+)_.*","\\1",filenames), Array = sub(".*_","",filenames))

missing_files <- setdiff(samplesheet$Basename,gsub(".*/","",locations$Basename))
unknown_files <- setdiff(gsub(".*/","",locations$Basename),samplesheet$Basename)
if (length(missing_files)) {
  cat(missing_files,"\n")
  stop(red("idat files missing\n"))
}
if (length(unknown_files)) {
  cat(red("!!!Warning: there are unknown idat files in folder\n"))
  cat(red("these will be ignored:\n"))
  cat(unknown_files,"\n")
  filenames = setdiff(filenames,unknown_files)
  cat(red("please double-check, if samplesheet is complete\n"))
}

  setwd(dir_idat)
  RGset = read.metharray(filenames,T,T,T)
	RGset@annotation <- c(array = array, annotation = anno_type)
	
	setwd(dir_gen)
	if (!dir.exists("output")) dir.create("output")
	save(RGset, file = "output/backup_rgset.Rdata", compress = F)
	
	RGset <- bgcorrect.illumina(RGset)  # Illumina background subtraction 

	# Type II probes
	TypeII.Name <- getProbeInfo(RGset, type = "II")$Name
	TypeII.Green <- getGreen(RGset)[getProbeInfo(RGset, type = "II")$AddressA,]
	TypeII.Red <- getRed(RGset)[getProbeInfo(RGset, type = "II")$AddressA,]
	rownames(TypeII.Red) <- TypeII.Name
	colnames(TypeII.Red) <- sampleNames(RGset)
	rownames(TypeII.Green) <- TypeII.Name
	colnames(TypeII.Green) <- sampleNames(RGset)

	# Type I probes, split into green and red channels
	TypeI.Green.Name <- getProbeInfo(RGset, type = "I-Green")$Name
	TypeI.Green.M <- getGreen(RGset)[getProbeInfo(RGset, type = "I-Green")$AddressB,]
	rownames(TypeI.Green.M) <- TypeI.Green.Name
	colnames(TypeI.Green.M) <- sampleNames(RGset)
	TypeI.Green.U <- getGreen(RGset)[getProbeInfo(RGset, type = "I-Green")$AddressA,]
	rownames(TypeI.Green.U) <- TypeI.Green.Name
	colnames(TypeI.Green.U) <- sampleNames(RGset)

	TypeI.Red.Name <- getProbeInfo(RGset, type = "I-Red")$Name
	TypeI.Red.M <- getRed(RGset)[getProbeInfo(RGset, type = "I-Red")$AddressB,]
	rownames(TypeI.Red.M) <- TypeI.Red.Name
	colnames(TypeI.Red.M) <- sampleNames(RGset)
	TypeI.Red.U <- getRed(RGset)[getProbeInfo(RGset, type = "I-Red")$AddressA,]
	rownames(TypeI.Red.U) <- TypeI.Red.Name
	colnames(TypeI.Red.U) <- sampleNames(RGset)

	#Control probes
	controls=getProbeInfo(RGset, type = "Control")
	types=unique(controls$Type)
	types=types[types!='NEGATIVE']
	ctrl.names=controls[controls$Type %in% types,'ExtendedType']
	ctrl.address=controls[controls$Type %in% types,'Address']
	ctrl.Green <- matrix(NA_real_, ncol = ncol(RGset), nrow = length(ctrl.names), dimnames = list(ctrl.names, sampleNames(RGset)))
	ctrl.Green[ctrl.names,] <- getGreen(RGset)[ctrl.address,]
	ctrl.Red <- matrix(NA_real_, ncol = ncol(RGset), nrow = length(ctrl.names), dimnames = list(ctrl.names, sampleNames(RGset)))
	ctrl.Red[ctrl.names,] <- getRed(RGset)[ctrl.address,]
	rownames(ctrl.Green)=paste(rownames(ctrl.Green), '.grn', sep='')
	rownames(ctrl.Red)=paste(rownames(ctrl.Red), '.red', sep='')
        ctrl = rbind(ctrl.Green, ctrl.Red)

	#detection p-values
	dp = detectionP(RGset, type = "m+u")

	#get snps
	snps <- getSnpBeta(RGset)
	
setwd(dir_gen)

#Step 3: PCA of control-probe intensities
ctrl <- t(ctrl)
pca <- prcomp(na.omit(ctrl))
ctrlprobes.scores = pca$x
colnames(ctrlprobes.scores) = paste(colnames(ctrlprobes.scores), '_cp', sep='')

save(TypeII.Red ,TypeII.Green ,TypeI.Red.M ,TypeI.Red.U ,TypeI.Green.M ,TypeI.Green.U , file="output/intensities.RData",compress=F)
save(ctrl,ctrlprobes.scores, snps,  file = "output/ctrlprobes.RData",compress=F)
save(dp, file = "output/detectionPvalue.RData",compress=F)

rm.all.but(c("dir_idat", "dir_gen", "array", "anno_type", "annofile", "thres","callrate.thres", "initial", "samplesheet", "bc_threshold","cohort_name"))

#Step 4: Filter data
if (array=="IlluminaHumanMethylationEPIC") {
  require(IlluminaHumanMethylationEPICmanifest)
  anno=fread(annofile,skip=7,fill=T,nrows=865918)}

if (array=="IlluminaHumanMethylation450k") {
  require(IlluminaHumanMethylation450kmanifest)
anno=fread(annofile, skip = 7, nrows=485512)}

anno=anno[,c('Infinium_Design_Type','Color_Channel', 'CHR', 'MAPINFO', 'Name')]
cas=anno[substr(anno$Name, 1,3)=='ch.' & !(anno$CHR %in% c('X','Y')),]
cgs=anno[substr(anno$Name, 1,2)=='cg'& !(anno$CHR %in% c('X','Y')),]
auto = c(cgs$Name, cas$Name)
auto=as.matrix(auto)

setwd(dir_gen)
setwd("output")

#Filter detection p-value
load('intensities.RData')
load('detectionPvalue.RData')

d=dp[rownames(TypeII.Green),colnames(TypeII.Green)]
TypeII.Green.d = ifelse(d<thres,TypeII.Green,NA)
TypeII.Red.d = ifelse(d<thres,TypeII.Red,NA)
d=dp[rownames(TypeI.Green.M),colnames(TypeI.Green.M)]
TypeI.Green.M.d = ifelse(d<thres,TypeI.Green.M,NA)
TypeI.Green.U.d = ifelse(d<thres,TypeI.Green.U,NA)
d=dp[rownames(TypeI.Red.M),colnames(TypeI.Red.M)]
TypeI.Red.M.d = ifelse(d<thres,TypeI.Red.M,NA)
TypeI.Red.U.d = ifelse(d<thres,TypeI.Red.U,NA)

rm(dp,d)


# Filter autosomes
samples=colnames(TypeI.Red.M)
category=auto
markers=as.matrix(intersect(rownames(TypeII.Green.d), category))
TypeII.Green = TypeII.Green.d[markers,samples]
TypeII.Red = TypeII.Red.d[markers,samples]
markers=intersect(rownames(TypeI.Green.M.d), category)
TypeI.Green.M = TypeI.Green.M.d[markers,samples]
TypeI.Green.U = TypeI.Green.U.d[markers,samples]
markers=intersect(rownames(TypeI.Red.M.d), category)
TypeI.Red.M = TypeI.Red.M.d[markers,samples]
TypeI.Red.U = TypeI.Red.U.d[markers,samples]

#raw betas
TypeII.betas = TypeII.Green/(TypeII.Red+TypeII.Green+100)
TypeI.Green.betas = TypeI.Green.M/(TypeI.Green.M+TypeI.Green.U+100)
TypeI.Red.betas = TypeI.Red.M/(TypeI.Red.M+TypeI.Red.U+100)
beta = as.matrix(rbind(TypeII.betas,TypeI.Green.betas,TypeI.Red.betas))
sample.call=colSums(!is.na(beta))/nrow(beta)
marker.call=rowSums(!is.na(beta))/ncol(beta)
save(sample.call, marker.call, file='callRates.RData')
save(beta, file='beta_raw.RData',compress=F)


#call-rate filtering
samples=names(sample.call[sample.call>callrate.thres])
markers=as.matrix(intersect(rownames(TypeII.Green.d), category))
TypeII.Green = TypeII.Green.d[markers,samples]
TypeII.Red = TypeII.Red.d[markers,samples]
markers=intersect(rownames(TypeI.Green.M.d), category)
TypeI.Green.M = TypeI.Green.M.d[markers,samples]
TypeI.Green.U = TypeI.Green.U.d[markers,samples]
markers=intersect(rownames(TypeI.Red.M.d), category)
TypeI.Red.M = TypeI.Red.M.d[markers,samples]
TypeI.Red.U = TypeI.Red.U.d[markers,samples]
rm(TypeII.Green.d,TypeII.Red.d,TypeI.Green.M.d,TypeI.Green.U.d,TypeI.Red.M.d,TypeI.Red.U.d)

  #save removed sample names
fwrite(data.table(names(sample.call[sample.call<callrate.thres])),"callrate_low.txt")

#Step 5: Quantile-normalization
#QN
TypeII.Green=normalizeQuantiles(TypeII.Green)
TypeII.Red = normalizeQuantiles(TypeII.Red)
TypeI.Green.M = normalizeQuantiles(TypeI.Green.M)
TypeI.Green.U = normalizeQuantiles(TypeI.Green.U)
TypeI.Red.M = normalizeQuantiles(TypeI.Red.M)
TypeI.Red.U = normalizeQuantiles(TypeI.Red.U)
TypeII.betas = TypeII.Green/(TypeII.Red+TypeII.Green+100)
TypeI.Green.betas = TypeI.Green.M/(TypeI.Green.M+TypeI.Green.U+100)
TypeI.Red.betas = TypeI.Red.M/(TypeI.Red.M+TypeI.Red.U+100)
beta = as.matrix(rbind(TypeII.betas,TypeI.Green.betas,TypeI.Red.betas))
rm(TypeII.Green,TypeII.Red,TypeI.Green.M,TypeI.Green.U,TypeI.Red.M,TypeI.Red.U,TypeII.betas,TypeI.Green.betas,TypeI.Red.betas)
save(beta, file='beta_QN.RData',compress=F)


#Step 6: further filter steps
# create rgset1 object to evaluate beadcounts
setwd(dir_gen)
rgset1 <- get(load("output/backup_rgset.Rdata"))

#Beadcount
cat("\nfilter beadcount beadcounts\n")
bc = beadcount(rgset1)
bc_sample <- rowSums(is.na(bc))/ncol(bc)
lowbeadcount = names(bc_sample[bc_sample>bc_threshold])



  #sites2rm
  sitemiss1 = rowSums(is.na(beta))/ncol(beta)
  failedsites = names(sitemiss1[sitemiss1>0.02])
  
  sites2rm = unique(c(lowbeadcount,failedsites))
  beta = beta[!(rownames(beta) %in% sites2rm),]

  save(sites2rm,file="sitesmarkedforremoval.Rdata")
  
  

#Step 7: sex-check
rgset12 = mapToGenome(rgset1)
sex = getSex(rgset12)
sex$catSex <- ifelse(sex$predictedSex=="M",0,1)
mismatch <- samplesheet$Basename[samplesheet$sex != sex$catSex]
mismatch <- mismatch[!is.na(mismatch)]
fwrite(data.table(data.frame(sex),keep.rownames=T),"output/predicted_sex.csv")
fwrite(data.table(mismatch),"output/mismatch_sex.txt")

beta = beta[,!(colnames(beta) %in% mismatch)]


#Step 8: Cell counts
## Load ref dataset
load("IDOLOptimizedCpGs_REF.Rdata")

## Calculate cell types using RPC method
RPC <- epidish(beta, as.matrix(ref), method = "RPC")

cc <- as.data.frame(RPC$estF) #RPC count estimates

colnames(cc) = c("CD8T_IDOLOpt","CD4T_IDOLOpt","NK_IDOLOpt","BCell_IDOLOpt","Mono_IDOLOpt","Neu_IDOLOpt")

fwrite(data.table(cc,keep.rownames=TRUE),"output/cell_type_composition.csv")

#change wd and save final object
setwd(dir_gen)
save(beta, file='output/beta_QN_filtered.RData',compress=F)

#save variance of CpG Sites
var_beta <- rowVars(beta)
df_var_beta <- data.frame(rownames(beta),var_beta)
names(df_var_beta)[names(df_var_beta)=="rownames.beta."] <- "cg"
write.table(df_var_beta,file='output/variance.txt', row.names = F, quote = F)

setwd("output")
zip(zipfile = paste0("QC_",cohort_name,"_",initial,".zip"),files = c("sitesmarkedforremoval.Rdata", "mismatch_sex.txt", "callrate_low.txt","variance.txt"))

cat(green("Thank you for running the QC script! :)\n"))
cat(green("Let's proceed with the EWAS!\n"))