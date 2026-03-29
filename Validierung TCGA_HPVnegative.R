## VALIDIERUNG RISK MODEL MALE OS HPV negative MIT TCGA PATIENTEN#

install.packages("markdown")

library(markdown)
library("glmnet")
library("readr")
library("survival")
library("maxstat")
library(readr) 
library(readxl) 
library(tidyverse) 
library("DESeq2")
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

## COAD


outTab <- read.delim("FPKM_COAD_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_COAD_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "COAD",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))





## ESCA


outTab <- read.delim("FPKM_ESCA_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,file="Validierung_ESCA_maleOS_HPVnegative_Einteilung_risk.txt",
sep="\t",
quote=F,
row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "ESCA",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))





# TGCT

outTab <- read.delim("FPKM_TGCT_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,file="Validierung_TGCT_maleOS_HPVnegative_Einteilung_risk.txt",sep="\t",quote=F,row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "TGCT",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))






# CHOL

outTab <- read.delim("FPKM_CHOL_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_CHOL_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "CHOL",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))








## STAD

outTab <- read.delim("FPKM_STAD_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_STAD_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "STAD",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))





## LIHC


outTab <- read.delim("FPKM_LIHC_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_LIHC_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "LIHC",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))







## THCA


outTab <- read.delim("FPKM_THCA_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_THCA_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "THCA",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))








## SARC


outTab <- read.delim("FPKM_SARC_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_SARC_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
#outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "SARC",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))











## PAAD


outTab <- read.delim("FPKM_PAAD_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_PAAD_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "PAAD",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))








## KIRP


outTab <- read.delim("FPKM_KIRP_Berechnung_RiskScore.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_KIRP_maleOS_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "KIRP",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))








## ACC


outTab <- read.delim("FPKM_ACC_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_ACC_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "ACC",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))








## BLCA


outTab <- read.delim("FPKM_BLCA_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_BLCA_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "BLCA",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))



## BRCA_male


outTab <- read.delim("FPKM_BRCA_male_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_BRCA_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "BRCA",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))




## LUSC


outTab <- read.delim("FPKM_LUSC_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_LUSC_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))









## SKCM

outTab <- read.delim("FPKM_SKCM_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_SKCM_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "SKCM",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))


## MESO


outTab <- read.delim("FPKM_MESO_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_MESO_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "MESO",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))





## LGG

outTab <- read.delim("FPKM_LGG_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_LGG_maleOS_HPVnegativeEinteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "LGG",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))



## LUAD

outTab <- read.delim("FPKM_LUAD_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_LUAD_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "LUAD",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))







## PCPG

outTab <- read.delim("FPKM_PCPG_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_PCPG_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "PCPG",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))






## PRAD

outTab <- read.delim("FPKM_PRAD_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_PRAD_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "PRAD",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))






## READ

outTab <- read.delim("FPKM_READ_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_READ_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "READ",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))






## UVM

outTab <- read.delim("FPKM_UVM_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_UVM_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "UVM",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))







## GBM


outTab <- read.delim("FPKM_GBM_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_GBM_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "GBM",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))







## KICH


outTab <- read.delim("FPKM_KICH_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_KICH_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "KICH",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))

## KIRC


outTab <- read.delim("FPKM_KIRC_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_KIRC_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "KIRC",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))









## THYM

outTab <- read.delim("FPKM_THYM_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_THYM_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "THYM",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))








## DLBC


outTab <- read.delim("FPKM_DLBC_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_DLBC_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "DLBC",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))



## KIRP


outTab <- read.delim("FPKM_KIRP_Berechnung_RiskScore_HPVnegative.txt", header = T, sep = "\t", dec = ".")
#View(outTab)

#rownames(outTAb) <- outTab$ID
# convert time variable to numeric
outTab$OS.time <- as.numeric(as.character(outTab$OS.time))
stat <- maxstat.test(Surv(outTab$OS.time,outTab$OS)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
plot(stat)
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))

outTabrisk <- cbind(outTab,risk)
#View(outTabrisk)
write.table(outTabrisk,
            file="Validierung_KIRP_maleOS_HPVnegative_Einteilung_risk.txt",
            sep="\t",
            quote=F,
            row.names=F)

# cox ph
outTabrisk$risk <- factor(outTabrisk$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS.time, OS) ~ risk, data = outTabrisk)
summary(res.cox)


## Kaplanmeier
outTabrisk$OS.time <- outTabrisk$OS.time / 365 * 12
surv_obj <- Surv(outTabrisk$OS.time , outTabrisk$OS)
fit <- survfit(surv_obj~risk, data = outTabrisk) 
summary(fit)
ggsurvplot(fit, 
           title = "KIRP",
           xlab = "Survival in months",
           xlim = c(0, 60),
           break.x.by = 12,
           ylab = "Survival Rate",
           mark.time = T,
           risk.table = T,
           risk.table.title = "",
           risk.table.height = .25,
           palette =c("blue", "red1"),
           pval = T,
           legend.title = "Risk",
           legend.labs = c("low", "high"))
