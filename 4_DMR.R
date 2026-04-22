# identification of DMR using comb-p

RunID <- "runID" #

library(readr)
library(data.table)
library(dplyr)
library(ENmix)

setwd("/path/to/")

# Step 1: read annotation file and annotated results from meta-analysis
stats <- read_csv("/path/to/AUD_meta_ann.txt")

main_dir <- "path/to"

if (file.exists(RunID)){
  setwd(file.path(main_dir, RunID))
} else {
  dir.create(file.path(main_dir, RunID))
  setwd(file.path(main_dir, RunID))
}

# Step 2: prepare for comb-p analysis

stats$end <- stats$pos+1
statscpv <- stats[, c("MarkerName","chr","pos","end","p_corrected")]

names(statscpv)[names(statscpv)=="MarkerName"] <- "probe"
names(statscpv)[names(statscpv)=="pos"] <- "start"
names(statscpv)[names(statscpv)=="p_corrected"] <- "p"

statscpv$chr <- as.character(statscpv$chr)
statscpv <- statscpv[order(statscpv$chr, statscpv$start),]

# Step 3: run comb-p 
combp(statscpv, seed=0.00001)

# Step 4: read results
resu_combp <- read_csv("resu_combp.csv")
dmrs <- resu_combp[resu_combp$sidak < 0.05 & resu_combp$nprobe > 1,]
dmrs$region <- rownames(dmrs)

library(splitstackshape)
sites <- cSplit(dmrs,"probe",sep=";")
sites2 <- data.frame(region= rep(c(1:57),times=11), 
                     sites =c(sites$probe_01,sites$probe_02,sites$probe_03,sites$probe_04,sites$probe_05,sites$probe_06,sites$probe_07,sites$probe_08,
                       sites$probe_09,sites$probe_10,sites$probe_11))
sites2 <- sites2[!is.na(sites2$sites),]
stats_sites <- merge(sites2, stats, by.x="sites",by.y = "MarkerName", all.x = T)


# add column with unique names
library(tidyr)

h1 <- stats_sites[,c("region","unique_names")]
h1 <- h1[!duplicated(h1),]

dmrs <- merge(dmrs, h1, by = "region")

# create data set with one CpG site per region
df <- stats_sites[c(1:max(stats_sites$region)),] 
for(i in 1:max(stats_sites$region)){
  site_subset <- stats_sites[stats_sites$region == i,]
  df[i,] <- site_subset[min(site_subset$P) == site_subset$P,]
}
write.table(df,paste0("combp_DMRs_bacon_",RunID,".txt"),row.names = F,quote=F)
write.table(stats_sites, paste0("combp_DMRs_bacon_indiv_site_",RunID,".txt"),row.names = F,quote=F)

# create a manhattan plot 
AUD_ann <- stats


# manhattan plot using gwaRs package
library(gwaRs)
library(ggplot2)
BonCutoff <- 0.05/708385
man_plot_res <- AUD_ann[,c("chr","pos","p_corrected","MarkerName")]
colnames(man_plot_res) <- c("CHR","BP","P","SNP")
df <- df[order(df$P),] 

# manhattan plot 
man_plot(man_plot_res, chromCol = c("#D0D0CF","#969997"),suggestiveline = -log10(BonCutoff), highlight = stats_sites$sites, highlightCol = "#70305A", genomewideline = FALSE,title = "Manhattan Plot of Differentially Methylated Regions") + 
  theme(axis.text.x = element_text(colour="grey20", size = 10,
                                   angle = 0, hjust = 0.5,
                                   vjust = 0.5),
                              axis.text.y = element_text(colour ="grey20", size = 12), 
                               axis.title = element_text(size = 14,face = "plain"), title = element_text(size = 15,face = "bold"))
ggsave(paste0("gwaRs_man_DMR_",RunID,".png"), dpi=800, width = 12, height = 8)
