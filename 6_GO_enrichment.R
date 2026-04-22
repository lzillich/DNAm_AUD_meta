# Script for preparing comb-p results for GO-analysis with Clusterprofiler

RunID <- "run_id"

library(biomaRt)
library(data.table)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
#library(enrichplot)
#library(GOSemSim)
library(ggplot2)
library(ggpubr)


# import of meta analysis results
DMR_all <- fread("/path/to/combp_DMRs.txt")
CpG <- fread("/path/to/AUD_meta_ann.txt")
CpG_all <- CpG[CpG$bonferroni_bacon<0.05,]

# define values
library(stringr)
genes_DMR <- c(str_split_fixed(DMR_all$unique_names, ";", 7))
genes_DMR <- genes_DMR[genes_DMR != ""]
genes_DMR <- genes_DMR[!duplicated(genes_DMR)]
genes_DMR <- genes_DMR[!is.na(genes_DMR)]

genes_CpG <- c(str_split_fixed(CpG_all$Gene, ";", 21))
genes_CpG <- genes_CpG[genes_CpG != ""]
genes_CpG <- genes_CpG[!duplicated(genes_CpG)]
genes_CpG <- genes_CpG[!is.na(genes_CpG)]

# perform GO analysis subontologies separately
# Subontologies
# Biological Process
GO_BP_CpG <- enrichGO(gene = genes_CpG,
                  keyType = "SYMBOL", 
                  OrgDb = org.Hs.eg.db,
                  ont = "BP",
                  pvalueCutoff = 0.05, qvalueCutoff = 0.1)

GO_BP_res_CpG <- GO_BP_CpG@result


GO_BP_DMR <- enrichGO(gene = genes_DMR,
                      keyType = "SYMBOL", 
                      OrgDb = org.Hs.eg.db,
                      ont = "BP",
                      pvalueCutoff = 0.05)

GO_BP_res_DMR <- GO_BP_DMR@result

library(clusterProfiler)
library(enrichplot)
GO_BP_DMR <- pairwise_termsim(GO_BP_DMR)
GO_BP_CpG <- pairwise_termsim(GO_BP_CpG)

#create dotplot manually since emapplot doesn't work out for those p-values (FDR)
GO_BP_res <- GO_BP_res_DMR[,c("Description","pvalue","Count","p.adjust")] 
colnames(GO_BP_res)[3]  <- "Count"
colnames(GO_BP_res)[4] <- "p.FDR" 
GO_BP_res$Ontology <- "BP"


# Moleular Function
GO_MF_CpG <- enrichGO(gene = genes_CpG,
                      keyType = "SYMBOL", 
                      OrgDb = org.Hs.eg.db,
                      ont = "MF",
                      pvalueCutoff = 0.05)

GO_MF_res_CpG <- GO_MF_CpG@result


GO_MF_DMR <- enrichGO(gene = genes_DMR,
                      keyType = "SYMBOL", 
                      OrgDb = org.Hs.eg.db,
                      ont = "MF",
                      pvalueCutoff = 0.05)

GO_MF_res_DMR <- GO_MF_DMR@result


#create dotplot manually since emapplot doesn't work out for those p-values (FDR)
GO_MF_res <- GO_MF_res_DMR[,c("Description","pvalue","Count","p.adjust")] 
colnames(GO_MF_res)[3]  <- "Count"
colnames(GO_MF_res)[4] <- "p.FDR" 
GO_MF_res$Ontology <- "MF"


# Cellular Component
GO_CC_CpG <- enrichGO(gene = genes_CpG,
                      keyType = "SYMBOL", 
                      OrgDb = org.Hs.eg.db,
                      ont = "CC",
                      pvalueCutoff = 0.05)

GO_CC_res_CpG <- GO_CC_CpG@result


GO_CC_DMR <- enrichGO(gene = genes_DMR,
                      keyType = "SYMBOL", 
                      OrgDb = org.Hs.eg.db,
                      ont = "CC",
                      pvalueCutoff = 0.05)

GO_CC_res_DMR <- GO_CC_DMR@result

#create dotplot manually since emapplot doesn't work out for those p-values (FDR)
GO_CC_res <- GO_CC_res_DMR[,c("Description","pvalue","Count","p.adjust")]
colnames(GO_CC_res)[3]  <- "Count"
colnames(GO_CC_res)[4] <- "p.FDR" 
GO_CC_res$Ontology <- "CC"

GO_ALL_res <- rbind(GO_BP_res, GO_MF_res, GO_CC_res)
GO_ALL_res$pvalue <- -log10(GO_ALL_res$pvalue)
df <- GO_ALL_res[order(GO_ALL_res$pvalue, decreasing = TRUE),] 
df <- df[c(1:20),]
position <- rev(df$Description)

ggplot(data = df, aes(x = pvalue, y = Description)) + 
  geom_point(aes(size = Count, colour = Ontology)) +  
  scale_color_manual(values=c("#3A98CC", "#74BA59", "#E8326D"))+ #for scale colour gradient
  #geom_point(aes(size = Count), colour = "#3A98CC") +
  theme_bw() + theme(title = element_text(face = "bold", size = 14), axis.title = element_text(face = "plain")) +
  #scale_color_gradient(low = "#E8326D", high = "#70305A") +                    #for scale colour gradient
  ggtitle("Dotplot of GO ORA results") + 
  ylab("") + xlab("-log10(p)") + 
  scale_y_discrete(limits = position)+
  xlim(2.2,6.5) +
  theme(axis.text = element_text(size=12), aspect.ratio = 2.3, legend.text = element_text(size=12))

ggsave(paste0("path/to/Dotplot_GO_all_DMRs.png"), dpi = 800, scale = 1.2, width = 7, height=5)

library(openxlsx)
Results_DMR_GO <- list("BP" = GO_BP_DMR@result,"CC" = GO_CC_DMR@result, "MF" = GO_MF_DMR@result)
write.xlsx(Results_DMR_GO, file = paste0("/path/to/Results_DMR_GO.xlsx"))


Results_CPG_GO <- list("BP" = GO_BP_CpG@result,"CC" = GO_CC_CpG@result, "MF" = GO_MF_CpG@result)
write.xlsx(Results_CPG_GO, file = paste0("/path/to/Results_CpG_GO.xlsx"))



###### CpG ####
#create dotplot manually since emapplot doesn't work out for those p-values (FDR)
GO_BP_res_CG <- GO_BP_res_CpG[,c("Description","pvalue","Count","p.adjust")]
colnames(GO_BP_res_CG )[3]  <- "Count"
colnames(GO_BP_res_CG )[4] <- "p.FDR" 
GO_BP_res_CG$Ontology <- "BP"

GO_MF_res_CG <- GO_MF_res_CpG[,c("Description","pvalue","Count","p.adjust")]
colnames(GO_MF_res_CG )[3]  <- "Count"
colnames(GO_MF_res_CG )[4] <- "p.FDR" 
GO_MF_res_CG$Ontology <- "MF"

GO_CC_res_CG <- GO_CC_res_CpG[,c("Description","pvalue","Count","p.adjust")]
colnames(GO_CC_res_CG )[3]  <- "Count"
colnames(GO_CC_res_CG )[4] <- "p.FDR" 
GO_CC_res_CG$Ontology <- "CC"

GO_ALL_res_CG <- rbind(GO_BP_res_CG, GO_MF_res_CG, GO_CC_res_CG)
GO_ALL_res_CG$pvalue <- -log10(GO_ALL_res_CG$pvalue)
df_CG <- GO_ALL_res_CG[order(GO_ALL_res_CG$pvalue, decreasing = TRUE),] 
df_CG <- df_CG[c(1:20),]
position_CG <- rev(df_CG$Description)

CpG_plot <- ggplot(data = df_CG, aes(x = pvalue, y = Description)) + 
  geom_point(aes(size = Count, colour = Ontology)) +  
  scale_color_manual(values=c("#3A98CC", "#74BA59", "#E8326D"))+ #for scale colour gradient
  #geom_point(aes(size = Count), colour = "#3A98CC") +
  theme_bw() + theme(title = element_text(face = "bold", size = 14), axis.title = element_text(face = "plain")) +
  #scale_color_gradient(low = "#E8326D", high = "#70305A") +                    #for scale colour gradient
  ggtitle("Dotplot of GO ORA results") + 
  ylab("") + xlab("-log10(p)") + 
  scale_y_discrete(limits = position_CG)+
  xlim(2.2,6.5) +
  theme(axis.text = element_text(size=12), aspect.ratio = 2.3, legend.text = element_text(size=12))

ggsave(CpG_plot, file=paste0("/path/to/Dotplot_GO_all_CpGs.png"), dpi = 800, scale = 1.2, width = 7, height=5)
