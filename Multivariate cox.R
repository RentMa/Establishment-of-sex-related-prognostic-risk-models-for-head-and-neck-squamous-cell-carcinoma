#-----multivariate Cox--------



install.packages("survivalAnalysis")
install.packages("tidytidbits")

library(tidyverse)
library(tidytidbits)
library(survivalAnalysis)
library(survival)
library(survminer)
library(tidyverse)
library(stargazer)
library(openxlsx)



#FEMALE

rt <- read.delim("RiskScore with clinical female DSS.txt", header = TRUE, sep = "\t", dec = ".")

# significant variables female DSS Endpunkt DSS: tumor size pT; ECS; risk
rt$pT <- factor(rt$pT, levels = c("T1-T2","T3-T4"))
rt$Extracapsular_spread <- as.factor(rt$Extracapsular_spread)
rt$Extracapsular_spread <- factor(rt$Extracapsular_spread, levels = c("No","Yes"))
rt$risk <- factor(rt$risk, levels = c("low","high"))
res.cox <- coxph(Surv(DSS_days, DSS_5y_event) ~ pT + Extracapsular_spread + risk, data = rt)
summary(res.cox)


# significant variables female DSS Endpunkt OS: tumor size pT; pN; ALI; PNI; risk
rt$pN <- factor(rt$pN, levels = c("N0","N+"))
rt$ALI <- factor(rt$ALI, levels = c("No","Yes"))
rt$PNI <- factor(rt$PNI, levels = c("No","Yes"))
res.cox <- coxph(Surv(OS_days, OS_5y_event) ~ pN + ALI + PNI + risk, data = rt)
summary(res.cox)


# significant variables female DSS Endpunkt PFI: margin_status; risk
rt$margin_status <- factor(rt$margin_status, levels = c("negative","positive"))
res.cox <- coxph(Surv(PFI_days, PFI_5y_event) ~ margin_status + risk, data = rt)
summary(res.cox)


#additional variable female DSS alle Endpunkte: Smoking, Alcohol, pT, pN, margin_status; radiation, risk
rt$Smoking <- factor(rt$Smoking, levels = c("No","Yes"))
rt$Alcohol <- factor(rt$Alcohol, levels = c("No","Yes"))
rt$Radiation <- factor(rt$Radiation, levels = c("No","Yes"))
res.cox <- coxph(Surv(DSS_days, DSS_5y_event) ~ Smoking + Alcohol + pT + pN + margin_status + Radiation + risk, data = rt)
summary(res.cox)


# MALE

rt <- read.delim("RiskScore with clinical male OS.txt", header = TRUE, sep = "\t", dec = ".")
rt$OS_days <- as.numeric(rt$OS_days)
rt$OS_5y_event <- as.numeric(rt$OS_5y_event)

# significant variables male OS Endpunkt OS: HPV16; pT; pN; ECS; ALI; margin_status; Radiation; PNI; risk

res.cox <- coxph(Surv(OS_days, OS_5y_event) ~ HPV16 + pT + pN + Extracapsular_spread + ALI + margin_status + Radiation + PNI + risk, data = rt)
summary(res.cox)


# significant variables male OS Endpunkt DSS: HPV16; pT; pN; ECS; margin_status; PNI; risk

res.cox <- coxph(Surv(DSS_days, DSS_5y_event) ~ HPV16 + pT + pN + Extracapsular_spread + margin_status + PNI + risk, data = rt)
summary(res.cox)


# significant variables male OS Endpunkt PFI: HPV16; cT; pT; pN; ECS; margin_status; PNI; risk

res.cox <- coxph(Surv(PFI_days, PFI_5y_event) ~ HPV16 + cT+ pT + pN + Extracapsular_spread + margin_status + PNI + risk, data = rt)
summary(res.cox)






#------------------MALE OHNE ECS; ALI; PNI; Radiation ----------------------------

# significant variables male OS Endpunkt OS: HPV16; pT; pN; margin_status; risk

rt$HPV16 <- factor(rt$HPV16, levels = c("Negative","Positive"))
rt$pT <- factor(rt$pT, levels = c("T1-T2","T3-T4"))
rt$pN <- factor(rt$pN, levels = c("N0","N+"))
rt$margin_status <- factor(rt$margin_status, levels = c("Negative","Positive"))
rt$risk <- factor(rt$risk, levels = c("low","high"))
res.cox <- coxph(Surv(OS_days, OS_5y_event) ~ HPV16 + pT + pN + margin_status + risk, data = rt)
summary(res.cox)


# significant variables male OS Endpunkt DSS: HPV16; pT; pN; margin_status; risk

res.cox <- coxph(Surv(DSS_days, DSS_5y_event) ~ HPV16+ pT + pN + margin_status + risk, data = rt)
summary(res.cox)


# significant variables male OS Endpunkt PFI: HPV16; cT; pT; pN; margin_status; risk

res.cox <- coxph(Surv(PFI_days, PFI_5y_event) ~ HPV16 + cT+ pT + pN + margin_status + risk, data = rt)
summary(res.cox)



# ------------- MALE HPV negative Modelle auf alle Endpunkte mit den gleichen Variablen wie male mit HPV+ (signifikant aus Crosstab)

rt <- read.delim("RiskScore with clinical_male OS modell HPV negative all male patients.txt", header = TRUE, sep = "\t", dec = ".")


# significant variables male OS Endpunkt OS: HPV16; pT; pN; ECS; ALI; margin_status; Radiation; PNI; risk
rt$HPV16 <- factor(rt$HPV16, levels = c("Negative","Positive"))
rt$Alcohol <- factor(rt$Alcohol, levels = c("No","Yes"))
rt$Smoking <- factor(rt$Smoking, levels = c("No","Yes"))
rt$cT <- factor(rt$HPV16, levels = c("T1-T2","T3-T4"))
rt$pT <- factor(rt$pT, levels = c("T1-2","T3-4"))
rt$cN <- factor(rt$cN, levels = c("N0","N+"))
rt$pN <- factor(rt$pT, levels = c("N0","N+"))
rt$Extracapsular_spread <- as.factor(rt$Extracapsular_spread)
rt$Extracapsular_spread <- factor(rt$Extracapsular_spread, levels = c("No","Yes"))
rt$Grading <- factor(rt$Grading, levels = c("G1-G2","G3-G4"))
rt$ALI <- factor(rt$ALI, levels = c("No","Yes"))
rt$margin_status <- factor(rt$margin_status, levels = c("Negative","Positive"))
rt$Radiation <- factor(rt$Radiation, levels = c("No","Yes"))
rt$PNI <- factor(rt$PNI, levels = c("No","Yes"))
rt$Age_median_60 <- factor(rt$HPV16, levels = c("<60",">60"))
rt$risk <- factor(rt$risk, levels = c("low","high"))
rt$OS_5y_event <- as.numeric(rt$OS_5y_event)
res.cox <- coxph(Surv(OS_days, OS_5y_event) ~ HPV16 + pT + pN + Extracapsular_spread + ALI + margin_status + Radiation + PNI + risk, data = rt)
summary(res.cox)


# significant variables male OS Endpunkt DSS: HPV16; pT; pN; ECS; margin_status; PNI; risk

res.cox <- coxph(Surv(DSS_days, DSS_5y_event) ~ HPV16 + pT + pN + Extracapsular_spread + margin_status + PNI + risk, data = rt)
summary(res.cox)


# significant variables male OS Endpunkt PFI: HPV16; cT; pT; pN; ECS; margin_status; PNI; risk

res.cox <- coxph(Surv(PFI_days, PFI_5y_event) ~ HPV16 + cT+ pT + pN + Extracapsular_spread + margin_status + PNI + risk, data = rt)
summary(res.cox)



#------------------MALE Modell ohne HPV OHNE ECS; ALI; PNI----------------------------

# significant variables male OS Endpunkt OS: HPV16; pT; pN; margin_status; Radiation; risk

res.cox <- coxph(Surv(OS_days, OS_5y_event) ~ HPV16 + pT + pN + margin_status + Radiation + risk, data = rt)
summary(res.cox)


# significant variables male OS Endpunkt DSS: HPV16; pT; pN; margin_status; risk

res.cox <- coxph(Surv(DSS_days, DSS_5y_event) ~ HPV16+ pT + pN + margin_status + risk, data = rt)
summary(res.cox)


# significant variables male OS Endpunkt PFI: HPV16; cT; pT; pN; margin_status; risk

res.cox <- coxph(Surv(PFI_days, PFI_5y_event) ~ HPV16 + cT+ pT + pN + margin_status + risk, data = rt)
summary(res.cox)





#----------   MULTIVARIATE ANALYSE MIT CPTAC   -------------

# FEMALE klinische Variablen multivariat ohne zuvor univariate Analyse (alcohol, smoking, pT, Grading, pN, risk)
rt<- read.delim("ValidierungCPTAC female DSS with clinical.txt", header = T, sep = "\t", dec = ".")
rt$pN <- factor(rt$pN, levels = c("N0","N+"))
rt$risk <- factor(rt$risk, levels = c("low","high"))
rt$Alcohol <- factor(rt$Alcohol, levels = c("no","yes"))
rt$Smoking <- factor(rt$Smoking, levels = c("no","yes"))
res.cox <- coxph(Surv(futime, fustat) ~ Alcohol + Smoking + pT + pN + Grading + age_median62 + risk, data = rt)
summary(res.cox)


# MALE klinische Variablen multivariat ohne zuvor univariate Analyse (alcohol, smoking, pT, Grading, pN, age_median, risk)
rt<- read.delim("ValidierungCPTAC maleOS with clinical.txt", header = T, sep = "\t", dec = ".")
rt$pN <- factor(rt$pN, levels = c("N0","N+"))
rt$risk <- factor(rt$risk, levels = c("low","high"))
rt$Alcohol <- factor(rt$Alcohol, levels = c("no","yes"))
rt$Smoking <- factor(rt$Smoking, levels = c("no","yes"))
res.cox <- coxph(Surv(futime, fustat) ~ Alcohol + Smoking+ pT + pN + Grading + age_median62 + risk, data = rt)
summary(res.cox)
