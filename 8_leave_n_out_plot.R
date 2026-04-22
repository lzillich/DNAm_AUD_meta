##Plot Leave N out

setwd("/path/to")

####plot significant CpG sites
#load individual sumstats
CIMH <- read_delim("/leaveNout/AUD_leave_CIMHout1.txt", 
                   delim = "\t", escape_double = FALSE, 
                   trim_ws = TRUE)
GSMS <- read_delim("/leaveNout/AUD_leave_GSMSout1.txt", 
                   delim = "\t", escape_double = FALSE, 
                   trim_ws = TRUE)
GTP <- read_delim("/AUD_leave_GTPout1.txt", 
                   delim = "\t", escape_double = FALSE, 
                   trim_ws = TRUE)
UCSF <- read_delim("/leaveNout/AUD_leave_UCSFout1.txt", 
                   delim = "\t", escape_double = FALSE, 
                   trim_ws = TRUE)
NIAAA <- read_delim("/leaveNout/AUD_leave_NIAAAout1.txt", 
                    delim = "\t", escape_double = FALSE, 
                    trim_ws = TRUE)
NESDA <- read_delim("/leaveNout/AUD_leave_NESDAout1.txt", 
                    delim = "\t", escape_double = FALSE, 
                    trim_ws = TRUE)
YP <- read_delim("/leaveNout/AUD_leave_YalePennout1.txt", 
                 delim = "\t", escape_double = FALSE, 
                 trim_ws = TRUE)
AUD_ann <- read_csv("/AUD_meta_ann.txt")

### PLOTS OF INDIVIDUAL CpG SITES ###

#cg24889777
p3_data <- data.frame(cohort=c("CIMH_out","GTP_out","NIAAA_out","YP_out","NESDA_out","GSMS_out", "META"),
                      effect=c(CIMH$Effect[CIMH$MarkerName=="cg24889777"],GTP$Effect[GTP$MarkerName=="cg24889777"],
                               NIAAA$Effect[NIAAA$MarkerName=="cg24889777"],YP$Effect[YP$MarkerName=="cg24889777"],
                               NESDA$Effect[NESDA$MarkerName=="cg24889777"],GSMS$Effect[GSMS$MarkerName=="cg24889777"],
                               AUD_ann$Effect[AUD_ann$MarkerName=="cg24889777"]),
                      se=c(CIMH$StdErr[CIMH$MarkerName=="cg24889777"],GTP$StdErr[GTP$MarkerName=="cg24889777"],
                           NIAAA$StdErr[NIAAA$MarkerName=="cg24889777"],
                           YP$StdErr[YP$MarkerName=="cg24889777"],NESDA$StdErr[NESDA$MarkerName=="cg24889777"],
                           GSMS$StdErr[GSMS$MarkerName=="cg24889777"],
                           AUD_ann$StdErr[AUD_ann$MarkerName=="cg24889777"]),
                      ord=c("META","YP_out","NIAAA_out","NESDA_out","GTP_out","GSMS_out","CIMH_out"),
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

ggsave("leaveNout/cg24889777_LOC100505942.png", plot3)


#cg18394552
p1_data <- data.frame(cohort=c("CIMH_out","GTP_out","NIAAA_out","UCSF_out","YP_out","META"),
                      effect=c(CIMH$Effect[CIMH$MarkerName=="cg18394552"],GTP$Effect[GTP$MarkerName=="cg18394552"],
                               NIAAA$Effect[NIAAA$MarkerName=="cg18394552"],UCSF$Effect[UCSF$MarkerName=="cg18394552"],
                               YP$Effect[YP$MarkerName=="cg18394552"],AUD_ann$Effect[AUD_ann$MarkerName=="cg18394552"]),
                      se=c(CIMH$StdErr[CIMH$MarkerName=="cg18394552"],GTP$StdErr[GTP$MarkerName=="cg18394552"],
                           NIAAA$StdErr[NIAAA$MarkerName=="cg18394552"],UCSF$StdErr[UCSF$MarkerName=="cg18394552"],
                           YP$StdErr[YP$MarkerName=="cg18394552"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg18394552"]),
                      ord=c("META","YP_out","UCSF_out","NIAAA_out","GTP_out","CIMH_out"),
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

ggsave("leaveNout/cg18394552.png", plot1)



#cg03546163
p4_data <- data.frame(cohort=c("CIMH_out","GTP_out","NIAAA_out","YP_out","META"),
                      effect=c(CIMH$Effect[CIMH$MarkerName=="cg03546163"],GTP$Effect[GTP$MarkerName=="cg03546163"],
                               NIAAA$Effect[NIAAA$MarkerName=="cg03546163"],YP$Effect[YP$MarkerName=="cg03546163"],
                               AUD_ann$Effect[AUD_ann$MarkerName=="cg03546163"]),
                      se=c(CIMH$StdErr[CIMH$MarkerName=="cg03546163"],GTP$StdErr[GTP$MarkerName=="cg03546163"],
                           NIAAA$StdErr[NIAAA$MarkerName=="cg03546163"],YP$StdErr[YP$MarkerName=="cg03546163"],
                           AUD_ann$StdErr[AUD_ann$MarkerName=="cg03546163"]),
                      ord=c("META","YP_out","NIAAA_out","GTP_out","CIMH_out"),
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

ggsave("leaveNout/cg03546163_FKBP5.png", plot4)

#cg12510140
p7_data <- data.frame(cohort=c("CIMH_out","GTP_out","NIAAA_out","YP_out","NESDA_out","GSMS_out","META"),
                      effect=c(CIMH$Effect[CIMH$MarkerName=="cg12510140"],GTP$Effect[GTP$MarkerName=="cg12510140"],
                               NIAAA$Effect[NIAAA$MarkerName=="cg12510140"],YP$Effect[YP$MarkerName=="cg12510140"],NESDA$Effect[NESDA$MarkerName=="cg12510140"],
                               GSMS$Effect[GSMS$MarkerName=="cg12510140"],AUD_ann$Effect[AUD_ann$MarkerName=="cg12510140"]),
                      se=c(CIMH$StdErr[CIMH$MarkerName=="cg12510140"],GTP$StdErr[GTP$MarkerName=="cg12510140"],
                           NIAAA$StdErr[NIAAA$MarkerName=="cg12510140"],
                           YP$StdErr[YP$MarkerName=="cg12510140"],NESDA$StdErr[NESDA$MarkerName=="cg12510140"],
                           GSMS$StdErr[GSMS$MarkerName=="cg12510140"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg12510140"]),
                      ord=c("META","YP_out","NIAAA_out","NESDA_out","GTP_out","GSMS_out","CIMH_out"),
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

ggsave("leaveNout/cg12510140_CES3.png", plot7)


#CNNM4
#cg14817906
p5_data <- data.frame(cohort=c("CIMH_out","GTP_out","NIAAA_out","UCSF_out","YP_out","NESDA_out","GSMS_out","META"),
                      effect=c(CIMH$Effect[CIMH$MarkerName=="cg14817906"],GTP$Effect[GTP$MarkerName=="cg14817906"],
                               NIAAA$Effect[NIAAA$MarkerName=="cg14817906"],UCSF$Effect[UCSF$MarkerName=="cg14817906"],
                               YP$Effect[YP$MarkerName=="cg14817906"],NESDA$Effect[NESDA$MarkerName=="cg14817906"],
                               GSMS$Effect[GSMS$MarkerName=="cg14817906"],AUD_ann$Effect[AUD_ann$MarkerName=="cg14817906"]),
                      se=c(CIMH$StdErr[CIMH$MarkerName=="cg14817906"],GTP$StdErr[GTP$MarkerName=="cg14817906"],
                           NIAAA$StdErr[NIAAA$MarkerName=="cg14817906"],UCSF$StdErr[UCSF$MarkerName=="cg14817906"],
                           YP$StdErr[YP$MarkerName=="cg14817906"],NESDA$StdErr[NESDA$MarkerName=="cg14817906"],
                           GSMS$StdErr[GSMS$MarkerName=="cg14817906"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg14817906"]),
                      ord=c("META","YP_out","UCSF_out","NIAAA_out","NESDA_out","GTP_out","GSMS_out","CIMH_out"),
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

ggsave("leaveNout/cg14817906_CNNM4.png", plot5)

#cg13189264
p6_data <- data.frame(cohort=c("CIMH_out","GTP_out","NIAAA_out","YP_out","NESDA_out","GSMS_out","META"),
                      effect=c(CIMH$Effect[CIMH$MarkerName=="cg13189264"],GTP$Effect[GTP$MarkerName=="cg13189264"],
                               NIAAA$Effect[NIAAA$MarkerName=="cg13189264"],YP$Effect[YP$MarkerName=="cg13189264"],
                               NESDA$Effect[NESDA$MarkerName=="cg13189264"],GSMS$Effect[GSMS$MarkerName=="cg13189264"],
                               AUD_ann$Effect[AUD_ann$MarkerName=="cg13189264"]),
                      se=c(CIMH$StdErr[CIMH$MarkerName=="cg13189264"],GTP$StdErr[GTP$MarkerName=="cg13189264"],
                           NIAAA$StdErr[NIAAA$MarkerName=="cg13189264"],
                           YP$StdErr[YP$MarkerName=="cg13189264"],NESDA$StdErr[NESDA$MarkerName=="cg13189264"],
                           GSMS$StdErr[GSMS$MarkerName=="cg13189264"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg13189264"]),
                      ord=c("META","YP_out","NIAAA_out","NESDA_out","GTP_out","GSMS_out","CIMH_out"),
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

ggsave("leaveNout/cg13189264_SLC6A17.png", plot6)

#AMBRA1
#cg16371518
p2_data <- data.frame(cohort=c("CIMH_out","GTP_out","NIAAA_out","UCSF_out","YP_out","NESDA_out","GSMS_out","META"),
                      effect=c(CIMH$Effect[CIMH$MarkerName=="cg16371518"],GTP$Effect[GTP$MarkerName=="cg16371518"],
                               NIAAA$Effect[NIAAA$MarkerName=="cg16371518"],UCSF$Effect[UCSF$MarkerName=="cg16371518"],
                               YP$Effect[YP$MarkerName=="cg16371518"],NESDA$Effect[NESDA$MarkerName=="cg16371518"],
                               GSMS$Effect[GSMS$MarkerName=="cg16371518"],AUD_ann$Effect[AUD_ann$MarkerName=="cg16371518"]),
                      se=c(CIMH$StdErr[CIMH$MarkerName=="cg16371518"],GTP$StdErr[GTP$MarkerName=="cg16371518"],
                           NIAAA$StdErr[NIAAA$MarkerName=="cg16371518"],UCSF$StdErr[UCSF$MarkerName=="cg16371518"],
                           YP$StdErr[YP$MarkerName=="cg16371518"],NESDA$StdErr[NESDA$MarkerName=="cg16371518"],
                           GSMS$StdErr[GSMS$MarkerName=="cg16371518"],AUD_ann$StdErr[AUD_ann$MarkerName=="cg16371518"]),
                      ord=c("META","YP_out","UCSF_out","NIAAA_out","NESDA_out","GTP_out","GSMS_out","CIMH_out"),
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

ggsave("leaveNout/cg16371518_AMBRA1.png", plot2)

library(ggpubr)
plot_CpGs <- ggarrange(plot3, plot1, plot2, plot5, plot6, plot7, nrow=2, ncol=3)
ggsave(file="leaveNout/CpG_plot.png", width=12, height = 6)

#save files
sig_CGs <- AUD_ann$MarkerName[AUD_ann$bonferroni_bacon<0.05]

CIMH_sig <- CIMH[CIMH$MarkerName %in% sig_CGs,]
GSMS_sig <- GSMS[GSMS$MarkerName %in% sig_CGs,]
GTP_sig <- GTP[GTP$MarkerName %in% sig_CGs,]
NIAAA_sig <- NIAAA[NIAAA$MarkerName %in% sig_CGs,]
NESDA_sig <- NESDA[NESDA$MarkerName %in% sig_CGs,]
YP_sig <- YP[YP$MarkerName %in% sig_CGs,]
UCSF_sig <- UCSF[UCSF$MarkerName %in% sig_CGs,]

library(writexl)
write_xlsx(CIMH_sig, "leaveNout/CIMHout_sig.xlsx")
write_xlsx(UCSF_sig, "leaveNout/UCSFout_sig.xlsx")
write_xlsx(GSMS_sig, "leaveNout/GSMSout_sig.xlsx")
write_xlsx(NIAAA_sig, "leaveNout/NIAAAout_sig.xlsx")
write_xlsx(NESDA_sig, "leaveNout/NESDAout_sig.xlsx")
write_xlsx(GTP_sig, "leaveNout/GTPout_sig.xlsx")
write_xlsx(YP_sig, "leaveNout/YPout_sig.xlsx")
