if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

install.packages(c("data.table","magrittr","readr","varhandle","utils", "matrixStats", "MASS", 
                   "corrplot","lmtest", "sandwich", "crayon","readxl"))

BiocManager::install(c("minfi","wateRmelon","ENmix","IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
                       "IlluminaHumanMethylationEPICmanifest", "FlowSorted.Blood.EPIC", "EpiDISH"))