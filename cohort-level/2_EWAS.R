## DNA methylation signatures of AUD and alcohol consumption 
## written by Lea Zillich
## gathering of phenotypic data and EWAS results written by Lotte Houtepen (adapted)
## contact: Lea Zillich (lea.zillich@zi-mannheim.de)

####### PHENOTYPE FILE #############

# Please check, if the following variables are in your phenotype file:
# - Basename (ID variable, Chip_Position)
# - AUD (0=no, 1=yes)
# - AUDIT_C (continuous score)
# - age (continuous score)
# - sex (sex, 0=male, 1=female)
# - smoking (0=non-smoker, 1=former, 2=current)
# - gPC1, gPC1,gPC3 (genotype principal components, continuous)
# - co_adj (selection covariates as necessary in your cohort (e.g. MDD or PTSD, ancestry, if you have multiple groups))

# Please make sure the phenotype-file only consists of complete cases (no missings)
# If you need to exclude a lot of subjects due to missing data on one or two variables, 
# please contact us to discuss how we can impute the missings


####### SPECIFICATIONS #############

#Please specify:
dir_gen <- "AUD_MA_PGC/5_test_scripts/QC/"                    #working directory    
dir_qc <- "/daten/rohdaten/"                                  #path to QC folder
dir_out <- "results/"                                         #path to results
cohort <- "CIMH"                                              #cohort name
phenofile <- "SampleSheet_2016-066-ILL_N=302.csv"             #Phenotype file that contains the column "Basename", which is Chip_Position e.g. 2002356492_R01P03
initial = "LZ"  

# Please adjust the covariates according to your data set.
#for example, the CIMH cohort is all male and was ascertained for AUD, so we would delete "sex" and "co_adj" from the code below.
covariates <- c("age","sex","smoking","gPC1","gPC2","gPC3","co_adj")
covariates_sen <- c("age","sex","gPC1","gPC2","gPC3","co_adj")

# Please indicate the models you will run for the main analysis here.
# For example, the CIMH cohort has no information on AUDIT, so we would delete AUDITC
models <- c("AUD", "AUDITC", "DrinkWeek")


### END OF SPECIFICATIONS ###

# The following covariates should only be adjusted in case of multicollinearity:
technical <- c("PC1_cp","PC2_cp","PC3_cp","PC4_cp")
celltypes <- c("Mono_IDOLOpt","BCell_IDOLOpt","CD8T_IDOLOpt","CD4T_IDOLOpt","NK_IDOLOpt")

######### SCRIPT STARTS ######################
#From here on, the script should run without any further adjustments. 
#If you encounter problems, please contact Lea Zillich (lea.zillich@zi-mannheim.de)

#loading packages and help functions
library(data.table)
library(readr)
library(readxl)
library(corrplot)
library(MASS)
library(lmtest)
library(sandwich)
library(crayon)

gather_info <- function(ci) {
  a   <- cbind("Total N", nrow(ci), NA)
  b   <- cbind("AUD n (%)", sum(ci$AUD==1), sum(ci$AUD==1)/nrow(ci)*100)
  d   <- cbind("AUDIT-C M (SD)", mean(ci$AUDITC), sd(ci$AUDITC))
  e   <- cbind("Drinks per Week (SD)", mean(ci$DrinkWeek), sd(ci$DrinkWeek))
  f   <- cbind("Age (years) M (SD)", mean(ci$age), sd(ci$age))
  g   <- cbind("female sex n (%)", sum(ci$sex==1), sum(ci$sex==1)/nrow(ci)*100)
  h   <- cbind("current smoking n (%)", sum(ci$smoking==2), sum(ci$smoking==2)/nrow(ci)*100)
  j   <- cbind("former smoking n (%)", sum(ci$smoking==1), sum(ci$smoking==1)/nrow(ci)*100)
  k   <- cbind("no smoking n (%)", sum(ci$smoking==0), sum(ci$smoking==0)/nrow(ci)*100)
  l   <- cbind("Cohort Adj (%)", sum(ci$co_adj==0), sum(ci$co_adj==0)/nrow(ci)*100)
  
  CharTable 	<- rbind(a, b, d, e, f, g, h, j, k,l)
}


#Step 1: import files
setwd(dir_gen)
pheno <- fread(phenofile)

setwd(dir_qc)
beta <- get(load("output/beta_QN_filtered.RData"))
cc <- read_csv("output/cell_type_composition.csv")
load("output/ctrlprobes.RData")
pcs <- data.table(ctrlprobes.scores[,1:10], keep.rownames = T)

#Step 2: merge and filter datasets
full =intersect(colnames(beta), pheno$Basename) 
beta = beta[,full]
pheno = pheno[pheno$Basename %in% full,]
cc = cc[cc$rn %in% full,]
pcs = pcs[pcs$rn %in% full,]

pheno<-pheno[order(pheno$Basename),]
beta <- beta[,order(colnames(beta))]
cc <- cc[order(cc$rn),celltypes]
pcs <- pcs[order(pcs$rn),]

pheno <- cbind(pheno, cc, pcs)

table(colnames(beta) == pheno$Basename)  #must be TRUE


#step 3: correlation matrix of predictors
setwd(dir_out)
cor_vars <- subset(pheno, select = c(models,covariates,celltypes,technical))
cor_pred <- cor(cor_vars)
write.csv(cor_pred, "correlations_predictors.csv", row.names = T)

test_multi <- cor_pred
is.na(test_multi) <- test_multi==1 

#to test for correlations between the covariates, we need to set the correlations between the main predictors to NA

if("AUDITC" %in% models) {test_multi["AUD","AUDITC"] <-NA
                          test_multi["AUDITC","AUD"] <-NA}

if("DrinkWeek" %in% models) {test_multi["AUD","DrinkWeek"] <-NA
                          test_multi["DrinkWeek","AUD"] <-NA}

if(("AUDITC" %in% models) & ("DrinkWeek" %in% models)) {test_multi["AUDITC","DrinkWeek"] <-NA
                          test_multi["DrinkWeek","AUDITC"] <-NA}


idx <- which(test_multi > 0.7, arr.ind=TRUE)
multicoll <- data.frame(Row=rownames(test_multi)[idx[, 1]], Col=colnames(test_multi)[idx[, 2]], Val=test_multi[idx])

if (length(multicoll$Val)>0) {
  cat(red(paste0("correlation between ",multicoll$Row, " and ", multicoll$Col, " is ", multicoll$Val, collapse = "\n"),"\n"))
  cat(red("There is evidence for multicollinearity in the models and one or more predictors need to be excluded\n"))
  stop(red("Please contact Lea Zillich to discuss the next steps (lea.zillich@zi-mannheim.de)\n"))
}

if (length(multicoll$Val)==0) {
  cat(green("There is no evidence for multicollinearity! :)\n"))
  }

##change cat variables to factors
pheno$AUD <- as.factor(pheno$AUD)
pheno$AUD <- relevel(pheno$AUD, ref = "0")

pheno$smoking <- as.factor(pheno$smoking)
pheno$smoking <- relevel(pheno$smoking, ref = "0")

pheno$sex <- as.factor(pheno$sex)
pheno$sex <- relevel(pheno$sex, ref = "0")

##scale PCs
for (pc in technical) {
pheno[,pc] <- scale(pheno[, ..pc])
}

#transpose beta matrix
meth <-t(beta)
nprobes=ncol(meth)

#################################################
#################### MAIN #######################
#################################################

setwd(dir_out)
if (!dir.exists("main_models")) dir.create("main_models")
setwd("main_models")

for (mod in models) {
  results <- data.frame(probeid = colnames(meth),
                        beta = rep(0, times = nprobes),
                        se = rep(0, times = nprobes),
                        p_val = rep(0, times = nprobes),
                        n = rep(0, times = nprobes),
                        meanM = rep(0, times = nprobes))
  
  modelrun <- formula(paste0("CpG ~", mod ,"+", paste(covariates,collapse = "+"),"+",paste(technical,collapse = "+"),"+", paste(celltypes,collapse = "+")))
  
  for(i in 1:nprobes) {
    tryCatch({
      CpG <- meth[,i]
      rlm.fit <- rlm(modelrun, data = pheno, maxit = 200)
      test <- coeftest(rlm.fit, vcov=vcovHC(rlm.fit, type="HC3"))
      
      BETA <- test[2, "Estimate"]
      SE <- test[2, "Std. Error"]
      PVAL <- test[2, "Pr(>|z|)"]
      N <- length(rlm.fit$residual)
      meanM <- mean(CpG)
      
      data.table::set(results, i, 2L, BETA)
      data.table::set(results, i, 3L, SE)
      data.table::set(results, i, 4L, PVAL)
      data.table::set(results, i, 5L, N)
      data.table::set(results, i, 6L, meanM)
    }, error = function(err) {
      message("Error in ", colnames(meth)[i])
      data.table::set(results, i, 2L, NA)
      data.table::set(results, i, 3L, NA)
      data.table::set(results, i, 4L, NA)
      data.table::set(results, i, 5L, NA)
      data.table::set(results, i, 6L, NA)
    })
    
    if(i %% 4000 == 0) {cat("Progress:", 100*i/nprobes, "%\n")}
    
    #Export results
    colnames(results) <- c("probeID", "BETA", "SE", "P_VAL", "N","meanM")
    
    fwrite(results, 
           file = paste(mod,cohort,initial,"main.txt",sep="_"), 
           col.names = TRUE, 
           row.names = FALSE, 
           quote = FALSE,
           sep=";")
    
    #lambda
    lambda <- qchisq(median(as.numeric(results$P_VAL),na.rm=T), df = 1, lower.tail = F)/qchisq(0.5, 1)
    write.table(c(nprobes, lambda),file=paste("lambda",cohort,mod,"main.txt",sep="_")) 
  }
}

# Table Main
AllSamples <- gather_info(pheno)
colnames(AllSamples) <- c("Variable", "M or N (total)", "SD or % (total)")

## Tables by AUD
# Table main models
AllSamplesAUD <- gather_info(pheno[pheno$AUD==1,])
colnames(AllSamplesAUD) <- c("Variable", "M or N (AUD)", "SD or % (AUD)")
AllSamplesCtrl <- gather_info(pheno[pheno$AUD==0,])
colnames(AllSamplesCtrl) <- c("Variable", "M or N (Ctrl)", "SD or % (Ctrl)")
AllSamples <- cbind(AllSamples,AllSamplesAUD[,2:3], AllSamplesCtrl[,2:3])
write.csv(AllSamples, file=paste(cohort,"pheno_all.csv",sep="_"), row.names = FALSE, quote=FALSE)

setwd(dir_gen)
files2zip_main <- dir("main_models", full.names = TRUE)
zip(zipfile = paste0("main_models_",cohort,".zip"), files = files2zip_main)

cat(green("Thank you for running the main models!\n"))
cat(green("Let's proceed with the sensitivity analyses. :)\n"))

#################################################
############# SENSITIVITY SMOKE #################
#################################################

setwd(dir_out)
if (!dir.exists("sensitivity_nonsmoke")) dir.create("sensitivity_nonsmoke")
setwd("sensitivity_nonsmoke")

## Sensitivity Analysis (non-smokers)
pheno_nonsmoke <- pheno[pheno$smoking == 0,]
meth_nonsmoke = t(beta[,pheno_nonsmoke$Basename])

#Sensitivity Analysis should only be run, if at least 30 cases and 30 controls are present after filtering for smoking
if(length(pheno_nonsmoke[pheno_nonsmoke$AUD ==1,]) >= 30 &
   length(pheno_nonsmoke[pheno_nonsmoke$AUD ==0,]) >= 30){
  
  for (mod in models) {
    results <- data.frame(probeid = colnames(meth_nonsmoke),
                          beta = rep(0, times = nprobes),
                          se = rep(0, times = nprobes),
                          p_val = rep(0, times = nprobes),
                          n = rep(0, times = nprobes),
                          meanM = rep(0, times = nprobes))
    
    modelrun <- formula(paste0("CpG ~", mod ,"+", paste(covariates_sen,collapse = "+"),"+",paste(technical,collapse = "+"),"+", paste(celltypes,collapse = "+")))
    
    
    for(i in 1:nprobes) {
      tryCatch({
        CpG <- meth_nonsmoke[,i]
        rlm.fit <- rlm(modelrun, data = pheno_nonsmoke, maxit = 200)
        test <- coeftest(rlm.fit, vcov=vcovHC(rlm.fit, type="HC3"))
        
        BETA <- test[2, "Estimate"]
        SE <- test[2, "Std. Error"]
        PVAL <- test[2, "Pr(>|z|)"]
        N <- length(rlm.fit$residual)
        meanM <- mean(CpG)
        
        data.table::set(results, i, 2L, BETA)
        data.table::set(results, i, 3L, SE)
        data.table::set(results, i, 4L, PVAL)
        data.table::set(results, i, 5L, N)
        data.table::set(results, i, 6L, meanM)
      }, error = function(err) {
        message("Error in ", colnames(meth_nonsmoke)[i])
        data.table::set(results, i, 2L, NA)
        data.table::set(results, i, 3L, NA)
        data.table::set(results, i, 4L, NA)
        data.table::set(results, i, 5L, NA)
        data.table::set(results, i, 6L, NA)
      })
      
      if(i %% 4000 == 0) {cat("Progress:", 100*i/nprobes, "%\n")}
      
      #Export results
      colnames(results) <- c("probeID", "BETA", "SE", "P_VAL", "N","meanM")
      
      fwrite(results, 
             file = paste(mod,cohort,initial,"sensitivity_nonsmoke.txt",sep="_"), 
             col.names = TRUE, 
             row.names = FALSE, 
             quote = FALSE,
             sep=";")
      
      
      #lambda
      lambda <- qchisq(median(as.numeric(results$P_VAL),na.rm=T), df = 1, lower.tail = F)/qchisq(0.5, 1)
      write.table(c(nprobes, lambda),file=paste("lambda",cohort,mod,"NonSmoke.txt",sep="_")) 
      
    }
  }
  
  
  # Table sensitivity analyses
  NonSmokeSamples <- gather_info(pheno_nonsmoke)
  colnames(NonSmokeSamples) <- c("Variable", "M or N (total)", "SD or % (total)")
  
  # Table sensitivity analyses
  SamplesNonSmoke <- gather_info(pheno_nonsmoke[pheno_nonsmoke$AUD==1,])
  colnames(SamplesNonSmoke) <- c("Variable", "M or N (AUD)", "SD or % (AUD)")
  
  SamplesCtrlNS <- gather_info(pheno_nonsmoke[pheno_nonsmoke$AUD==0,])
  colnames(SamplesCtrlNS) <- c("Variable", "M or N (Ctrl)", "SD or % (Ctrl)")
  
  NonSmokeSamples <- cbind(NonSmokeSamples, SamplesNonSmoke[,2:3], SamplesCtrlNS[,2:3])
  
  write.csv(NonSmokeSamples, file=paste(cohort,"info","NonSmoke.csv",sep="_"), row.names = FALSE, quote=FALSE)
  
  setwd(dir_gen)
  files2zip_sen <- dir("sensitivity_nonsmoke", full.names = TRUE)
  zip(zipfile = paste0("sensitivity_nonsmoke_",cohort,".zip"), files = files2zip_sen)
}else{
  cat(red("Unfortunately, the sample size is not sufficient to run the analysis.\n"))
}



#################################################
############# SENSITIVITY SMOKE #################
#################################################

setwd(dir_out)
if (!dir.exists("sensitivity_smoke")) dir.create("sensitivity_smoke")
setwd("sensitivity_smoke")

## Sensitivity Analysis (smokers)
pheno_smoke <- pheno[pheno$smoking == 1,]
meth_smoke = t(beta[,pheno_smoke$Basename])

#Sensitivity Analysis should only be run, if at least 30 cases and 30 controls are present after filtering for smoking
if(length(pheno_smoke[pheno_smoke$AUD ==1,]) >= 30 &
   length(pheno_smoke[pheno_smoke$AUD ==0,]) >= 30){
  
  for (mod in models) {
    results <- data.frame(probeid = colnames(meth_smoke),
                          beta = rep(0, times = nprobes),
                          se = rep(0, times = nprobes),
                          p_val = rep(0, times = nprobes),
                          n = rep(0, times = nprobes),
                          meanM = rep(0, times = nprobes))
    
    modelrun <- formula(paste0("CpG ~", mod ,"+", paste(covariates_sen,collapse = "+"),"+",paste(technical,collapse = "+"),"+", paste(celltypes,collapse = "+")))
    
    for(i in 1:nprobes) {
      tryCatch({
        CpG <- meth_smoke[,i]
        rlm.fit <- rlm(modelrun, data = pheno_smoke, maxit = 200)
        test <- coeftest(rlm.fit, vcov=vcovHC(rlm.fit, type="HC3"))
        
        BETA <- test[2, "Estimate"]
        SE <- test[2, "Std. Error"]
        PVAL <- test[2, "Pr(>|z|)"]
        N <- length(rlm.fit$residual)
        meanM <- mean(CpG)
        
        data.table::set(results, i, 2L, BETA)
        data.table::set(results, i, 3L, SE)
        data.table::set(results, i, 4L, PVAL)
        data.table::set(results, i, 5L, N)
        data.table::set(results, i, 6L, meanM)
      }, error = function(err) {
        message("Error in ", colnames(meth_smoke)[i])
        data.table::set(results, i, 2L, NA)
        data.table::set(results, i, 3L, NA)
        data.table::set(results, i, 4L, NA)
        data.table::set(results, i, 5L, NA)
        data.table::set(results, i, 6L, NA)
      })
      
      if(i %% 4000 == 0) {cat("Progress:", 100*i/nprobes, "%\n")}
      
      #Export results
      colnames(results) <- c("probeID", "BETA", "SE", "P_VAL", "N","meanM")
      
      fwrite(results, 
             file = paste(mod,cohort,initial,"sensitivity_smoke.txt",sep="_"), 
             col.names = TRUE, 
             row.names = FALSE, 
             quote = FALSE,
             sep=";")
      
      
      #lambda
      lambda <- qchisq(median(as.numeric(results$P_VAL),na.rm=T), df = 1, lower.tail = F)/qchisq(0.5, 1)
      write.table(c(nprobes, lambda),file=paste("lambda",cohort,mod,"Smoke.txt",sep="_")) 
      
    }
  }
  
  
  # Table sensitivity analyses
  SmokeSamples <- gather_info(pheno_smoke)
  colnames(SmokeSamples) <- c("Variable", "M or N (total)", "SD or % (total)")
  
  # Table sensitivity analyses
  SamplesSmoke <- gather_info(pheno_smoke[pheno_smoke$AUD==1,])
  colnames(SamplesSmoke) <- c("Variable", "M or N (AUD)", "SD or % (AUD)")
  
  SamplesCtrlS <- gather_info(pheno_smoke[pheno_smoke$AUD==0,])
  colnames(SamplesCtrlS) <- c("Variable", "M or N (Ctrl)", "SD or % (Ctrl)")
  
  SmokeSamples <- cbind(SmokeSamples, SamplesSmoke[,2:3], SamplesCtrlS[,2:3])
  
  write.csv(SmokeSamples, file=paste(cohort,"info","Smoke.csv",sep="_"), row.names = FALSE, quote=FALSE)
  
  setwd(dir_gen)
  files2zip_sen <- dir("sensitivity_smoke", full.names = TRUE)
  zip(zipfile = paste0("sensitivity_smoke_",cohort,".zip"), files = files2zip_sen)
}else{
  cat(red("Unfortunately, the sample size is not sufficient to run the analysis.\n"))
}


cat(green("Thank you for running the script!\n"))

