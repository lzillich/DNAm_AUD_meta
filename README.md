# Zillich et al. - A large-scale Meta-Analysis of DNA Methylation Signatures of Alcohol Use Disorder in the Psychiatric Genomics Consortium 

 R scripts for all analyses 

 ## cohort-level
 
 contains all analysis scripts cohorts were provided with
 
  cohort-level/0_install_packages.R - installs needed packages
  
  cohort-level/1_QC_and_preprocessing_epidish.R - standardized quality control and preprocessing pipeline
  
  cohort-level/2_EWAS.R - standardized cohort-level EWAS
  

 ## meta-analysis
 
  1_QC_results_EPIC.R - quality control and filtering of array-based results files
  
  1_QC_results_MBDsew.R - quality control and filtering of MBD-seq-based results files
  
  2_MA_script.txt - script for primary meta-analysis and sensitvity analyses
  
  3_MA_results.R - inspection of results and plots
  
  4_DMR.R - construction of differentially methylated regions
  
  5a_MRS_construction.R - MRS construction based on github.com/jche453/Pruning-Thresholding-MRS
  
  5b_MRS_models.R - linear and logistic regression models to assess MRS in LURIC
  
  6_GO.R - Gene Ontology enrichment analysis
  
  7_GWAS_enrichment.R - enrichment analysis of results of genome-wide association studies of related traits
  
  8_leave_n_out_plot.R - plot results of leave-one-out analyses
  
  9_overlap.R - investigate overlap with published cohort-level EWASs and EWASs of alcohol use disorder in postmortem human brain tissue
  

