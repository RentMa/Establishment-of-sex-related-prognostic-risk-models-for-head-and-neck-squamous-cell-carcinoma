if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("GSVA")


# gene set variation analysis codes in R
install.packages("GSVAdata")
install.packages("haven")
library(GSVA)
library(GSEABase)
library(GSVAdata)
library(haven)

#hallmark
geneset<-getGmt("h.all.v2022.1.Hs.symbols.gmt")
FPKM <- read.table("HNSC_FPKM_male_riskgenes.txt",header=TRUE,row.names=1,sep="\t")
fpkm<-as.matrix(FPKM)
geneset<-as.matrix(geneset)
scores<-gsva(fpkm, geneset, min.sz=1, max.sz=500, verbose=TRUE)
write.table(scores,file = "hallmark-scores.txt", dec = ".", sep = "\t")


#oncogenic
geneset_o<-getGmt("c6.all.v2022.1.Hs.symbols.gmt")
FPKM <- read.table("HNSC_FPKM_male_riskgenes.txt",header=TRUE,row.names=1,sep="\t")
fpkm<-as.matrix(FPKM)
geneset_o<-as.matrix(geneset_o)
scores<-gsva(fpkm, geneset_o, min.sz=1, max.sz=500, verbose=TRUE)
write.table(scores,file = "oncogenic-scores.txt", dec = ".", sep = "\t")


#immunologic
geneset_i<-getGmt("c7.all.v2022.1.Hs.symbols.gmt")
FPKM <- read.table("HNSC_FPKM_male_riskgenes.txt",header=TRUE,row.names=1,sep="\t")
fpkm<-as.matrix(FPKM)
geneset_i<-as.matrix(geneset_i)
scores<-gsva(fpkm, geneset_i, min.sz=1, max.sz=500, verbose=TRUE)
write.table(scores,file = "immunologic-scores.txt", dec = ".", sep = "\t")


##### now normalize the data in excel using (x-min)/(max-min)


# limma gsva
install.packages("edgeR")
library(limma) 
library(edgeR)
library(pheatmap)
library(ggfortify)
library(ggplot2)
library(readr)
library(tidyr)
library(tidyverse)

#load clinical data
TCGA_clinicaldata_risk_model <- read_delim("maleOS_annotation_risk.txt", 
                                           delim = "\t", escape_double = FALSE, 
                                           trim_ws = TRUE) 
TCGA_clinicaldata_risk_model[,1] <- TCGA_clinicaldata_risk_model$Patient_ID
rownames(TCGA_clinicaldata_risk_model)<- TCGA_clinicaldata_risk_model$Patient_ID





####HALLMARK####
gsva_H <- read.delim("hallmark-scores-normalisiert.txt", header = T, sep = "\t", dec = ".")

#gsva_all <- rbind(gsva_H,  gsva_c6) # gsva_c2_pid, gsva_c2_kegg, gsva_c2_biocarta, gsva_c2_reactome, gsva_c2_wiki,

dgs_H <- gsva_H %>% #Patient ID in columns and Genesets as row names
  as.data.frame(.)
row.names(dgs_H) <- dgs_H$pathway
dgs_H$Geneset <- NULL
colnames(dgs_H) <- gsub("\\.", "-", colnames(dgs_H))
#colnames(dgs_H) <- gsub("-01","",colnames(dgs_H), fixed=TRUE)
dgs_H$pathway<-NULL

temp <- TCGA_clinicaldata_risk_model %>% #your groups for Differential expression
  dplyr::select(Patient_ID, risk)

temp <- as.data.frame(colnames(dgs_H)) %>%
  left_join(.,temp, by = c("colnames(dgs_H)" = "Patient_ID")) %>%
  na.omit(risk)

dgs_H <- dgs_H %>%
  as.data.frame(.) %>%
  dplyr::select(temp$`colnames(dgs_H)`)

design <- model.matrix(~0+temp$risk)
colnames(design) <- gsub("temp$risk", "", colnames(design), fixed = T)
design

contr.matrix <- makeContrasts(
  UvsO = high-low, 
  levels = colnames(design))
contr.matrix

vfit <- lmFit(dgs_H, design)
vfit <- contrasts.fit(vfit, contrasts=contr.matrix)
efit <- eBayes(vfit)

dgs_H <- topTable(efit, n=Inf, genelist = rownames(efit), sort.by = "logFC")
write.table(dgs_H, "limma-gsva-Hallmark-normalisiert.txt", sep="\t", row.names=FALSE, na="")

###ONCOGENIC###

gsva_onco <- read.delim("oncogenic-scores-normalisiert.txt", header = T, sep = "\t", dec = ".")

#gsva_all <- rbind(gsva_H,  gsva_c6) # gsva_c2_pid, gsva_c2_kegg, gsva_c2_biocarta, gsva_c2_reactome, gsva_c2_wiki,

dgs_onco <- gsva_onco %>% #Patient ID in columns and Genesets as row names
  as.data.frame(.)
row.names(dgs_onco) <- dgs_onco$pathway
dgs_onco$pathway <- NULL

colnames(dgs_onco) <- gsub("\\.", "-", colnames(dgs_onco))
#colnames(dgs_H) <- gsub("-01","",colnames(dgs_H), fixed=TRUE)

temp <- TCGA_clinicaldata_risk_model %>% #your groups for Differential expression
  dplyr::select(Patient_ID, risk)

temp <- as.data.frame(colnames(dgs_onco)) %>%
  left_join(.,temp, by = c("colnames(dgs_onco)" = "Patient_ID")) %>%
  na.omit(risk)

dgs_onco <- dgs_onco %>%
  as.data.frame(.) %>%
  dplyr::select(temp$`colnames(dgs_onco)`)

design <- model.matrix(~0+temp$risk)
colnames(design) <- gsub("temp$risk", "", colnames(design), fixed = T)
design

contr.matrix <- makeContrasts(
  UvsO = high-low, 
  levels = colnames(design))
contr.matrix

vfit <- lmFit(dgs_onco, design)
vfit <- contrasts.fit(vfit, contrasts=contr.matrix)
efit <- eBayes(vfit)

dgs_onco <- topTable(efit, n=Inf, genelist = rownames(efit), sort.by = "logFC")
write.table(dgs_onco, "limma-gsva-oncogenic-normalisiert.txt", sep="\t", row.names=FALSE, na="")

###IMMONOLOGIC###
gsva_immu <- read.delim("immunologic-scores-normalisiert.txt", header = T, sep = "\t", dec = ".")

#gsva_all <- rbind(gsva_H,  gsva_c6) # gsva_c2_pid, gsva_c2_kegg, gsva_c2_biocarta, gsva_c2_reactome, gsva_c2_wiki,

dgs_immu <- gsva_immu %>% #Patient ID in columns and Genesets as row names
  as.data.frame(.)
row.names(dgs_immu) <- dgs_immu$pathway
dgs_immu$pathway <- NULL
dgs_immu<-as.matrix.data.frame(dgs_immu)
colnames(dgs_immu) <- gsub("\\.", "-", colnames(dgs_immu))
#colnames(dgs_H) <- gsub("-01","",colnames(dgs_H), fixed=TRUE)

temp <- TCGA_clinicaldata_risk_model %>% #your groups for Differential expression
  dplyr::select(Patient_ID, risk)

temp <- as.data.frame(colnames(dgs_immu)) %>%
  left_join(.,temp, by = c("colnames(dgs_immu)" = "Patient_ID")) %>%
  na.omit(risk)

dgs_immu <- dgs_immu %>%
  as.data.frame(.) %>%
  dplyr::select(temp$`colnames(dgs_immu)`)

design <- model.matrix(~0+temp$risk)
colnames(design) <- gsub("temp$risk", "", colnames(design), fixed = T)
design

contr.matrix <- makeContrasts(
  UvsO = high-low, 
  levels = colnames(design))
contr.matrix

vfit <- lmFit(dgs_immu, design)
vfit <- contrasts.fit(vfit, contrasts=contr.matrix)
efit <- eBayes(vfit)

dgs_immu <- topTable(efit, n=Inf, genelist = rownames(efit), sort.by = "logFC")
write.table(dgs_immu, "limma-gsva-immunologic-normalisiert.txt", sep="\t", row.names=FALSE, na="")



####--------------------Volcanoplots:
library(limma)
library(edgeR)
library(tidyverse)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(ggplot2)
#Importing
library(readr)
library(ComplexHeatmap)
library(pheatmap)
library(circlize) #colours
library(RColorBrewer) # colours

df_all <- read_delim("limma-gsva-combined-hallmark-oncogenic-immunologic.txt", 
                                  "\t", escape_double = FALSE, trim_ws = TRUE) # Import your dataset as described in the video 

volcanoplot <- df_all %>% #put here your DEGs, to color the significant genes different # 1.5 was my cutoff for log#fc
  mutate(class = case_when(logFC >= 0 & adj.P.Val < 0.05 ~ "Up",
                           logFC <= 0 & adj.P.Val < 0.05 ~ "Down",
                           (logFC < 0 & logFC > 0) | adj.P.Val >= 0.05 ~ "Not Sig"))


#mypal <- brewer.pal(3, "Set1") # making colours
#mypal2 <- brewer.pal(9, "Set1")

GSVA_Volcanoplot <- ggplot(data = volcanoplot, mapping = aes(x=logFC, y=-log(adj.P.Val), colour = class)) + # defining which variables on which axis
  geom_point() +
  scale_colour_manual(values = c(Up = "red", Down = "blue", `Not Sig` = "#999999"), name = "Regulation") + #setting the color for the points, you can also just write "green" "red etc.
  geom_vline(xintercept = 1.5, color ="gray") + # generate a vertical line
  geom_vline(xintercept = -1.5, color ="gray") +
  geom_hline(yintercept = -log(0.05), color = "gray") + #if you want a horizontal line
  coord_cartesian(ylim = c(0,60),xlim = c(-2.5, 2.5)) + #to set the window size, limits of x and y axis to show If your Plot looks good you dont need it
  xlab("log2 Fold Change") + #labelling the x axis
  ylab("-log10 adj.P") +
  theme(legend.position = "none") + # I have deleted the legend, but you can change this
  theme_classic() +
  theme(axis.title.y = element_text(size = 18), # adjusting the text sizes...
        axis.title.x = element_text(size = 18),
        legend.text=element_text(size=16),
        legend.title=element_text(size=16),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14)) 




GSVA_Volcanoplot
ggsave("DEG_Volcanoplot.pdf", plot = DEG_Volcanoplot, width = 14, height= 14, units = "cm")



##-----Violin plots:


library(openxlsx)       
library(ggplot2)
library(ggpubr)
library(forcats)
kk <- read.delim("Violin_Hallmark_Apoptosis.txt",header = T, sep = "\t", dec = ".") 
head(kk)
ggplot(data = kk,aes(x=group  ,fill=group ,y= HALLMARK_APOPTOSIS
                     ))+geom_violin()+ylim(0,1)+geom_boxplot(width=0.3)+ theme_classic()+scale_fill_manual(values = c("red1","blue","purple"))

x=kk$HALLMARK_APOPTOSIS



y=kk$group
t.test(x~y, var.equal = TRUE, alternative = "two.sided")

