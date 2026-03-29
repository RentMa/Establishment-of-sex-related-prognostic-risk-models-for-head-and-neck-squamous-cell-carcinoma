## VALIDIERUNG DSS MODELL FEMALE##

#import ValidierungCPTAC-maleOS --> Risikogene aus Lasso mit Expressionsdaten von CPTAC und errechnetem Risikoscore


library("glmnet")
library("readr")
library("survival")
library("maxstat")

outTab <- read.delim("Validierung CAPTAC female DSS Bestimmung risk.txt", header = T, sep = "\t", dec = ".")
View(outTab)

#rownames(outTAb) <- outTab$ID

stat <- maxstat.test(Surv(outTab$futime,outTab$fustat)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
View(outTabrisk)
write.table(outTabrisk,
            file="ValidierungCPTAC_femaleDSS_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)



## VALIDIERUNG OS MODELL MALE##

install.packages("DESeq2")
install.packages("glmnet")
install.packages("maxstat")
library(glmnet)
library(readr)
library(survival)
library(maxstat)
library(readr) 
library(readxl) 
library(tidyverse) 
library(DESeq2)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(ComplexHeatmap) #Heatmap
library(circlize) #colours
library(RColorBrewer) # colours
library(countToFPKM)
library(glmnet)
library(survival)
library(maxstat)
library(survminer)


outTab <- read.delim("Validierung CPTAC male OS Bestimmung risk.txt", header = T, sep = "\t", dec = ".")

#rownames(outTAb) <- outTab$ID

stat <- maxstat.test(Surv(outTab$futime,outTab$fustat)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
#cutoff <- 1.6       # ursprünglicher cutoff aus Lasso Cox
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="ValidierungCPTAC_maleOS_Einteilung_risk_original_cutoff.txt",
            sep="\t",
            quote=F,
            row.names=F)



## Kaplanmeier
outTabrisk <- read.delim("ValidierungCPTAC_maleOS_Einteilung_risk.txt", header = T, sep = "\t", dec=".")
outTabrisk$futime <- outTabrisk$futime / 356 * 12
surv_obj <- Surv(outTabrisk$futime , outTabrisk$fustat)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "CPTAC-HNSC",
           xlab = "Survival in months",
           xlim = c(0, 48),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("red1","blue"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("high", "low"))

