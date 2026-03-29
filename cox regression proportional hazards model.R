# univariate cox analysis
#lasso modelle OS DSS PFI male & female für jeweils jeden Endpunkt

library(survival)
library(survminer)
library(tidyverse)
library(stargazer)

# import TCGA-HNSCC-Masterfile



#-------Modell female OS mit Endpunkt OS----------

#import RiskScore_femaleOS dataset

# join RiskScore and clinical data TCGA Cohorte
RiskScore_withclinical_femaleOS <- left_join(RiskScore_femaleOS, TCGA_HNSC_Master_clinical_data_v1_8_,by = "Patient_ID")
view(RiskScore_withclinical_femaleOS)

#risklow als Referenzvariable festlegen
RiskScore_withclinical_femaleOS$risk = relevel(RiskScore_withclinical_femaleOS$risk, ref = "low")

#cox PH Model
res.cox <- coxph(Surv(OS_days, OS) ~ risk, data = RiskScore_withclinical_femaleOS)
summary(res.cox)

#output im html Format speichern
stargazer(res.cox, title = "female OS mit Endpunkt OS", style = "default",
          out = "univariate_cox.html")


#-------Modell female OS mit Endpunkt DSS-------

res.cox <- coxph(Surv(DSS_days, DSS) ~ risk, data = RiskScore_withclinical_femaleOS)
summary(res.cox)



#-------Modell female OS mit Endpunkt PFI-------

res.cox <- coxph(Surv(PFI_days, PFI) ~ risk, data = RiskScore_withclinical_femaleOS)
summary(res.cox)


#-------Modell female DSS mit Endpunkt OS-------

#import RiskScore_femaleDSS dataset

# join RiskScore and clinical data TCGA Cohorte
RiskScore_withclinical_femaleDSS <- left_join(RiskScore_femaleDSS, TCGA_HNSC_Master_clinical_data_v1_8_,by = "Patient_ID")
view(RiskScore_withclinical_femaleDSS)

#risklow als Referenzvariable festlegen
RiskScore_withclinical_femaleDSS$risk <- factor(RiskScore_withclinical_femaleDSS$risk, levels = c("low","high"))
RiskScore_withclinical_femaleDSS$risk = relevel(RiskScore_withclinical_femaleDSS$risk, ref = "low")

#cox PH Model
res.cox <- coxph(Surv(OS_days, OS) ~ risk, data = RiskScore_withclinical_femaleDSS)
summary(res.cox)


#-------Modell female DSS mit Endpunkt DSS-------

res.cox <- coxph(Surv(DSS_days, DSS) ~ risk, data = RiskScore_withclinical_femaleDSS)
summary(res.cox)


#-------Modell female DSS mit Endpunkt PFI-------

res.cox <- coxph(Surv(PFI_days, PFI) ~ risk, data = RiskScore_withclinical_femaleDSS)
summary(res.cox)



#-------Modell female PFI mit Endpunkt OS-------

#import RiskScore_femalePFI dataset

# join RiskScore and clinical data TCGA Cohorte
RiskScore_withclinical_femalePFI <- left_join(RiskScore_femalePFI, TCGA_HNSC_Master_clinical_data_v1_8_,by = "Patient_ID")
view(RiskScore_withclinical_femalePFI)

#risklow als Referenzvariable festlegen
RiskScore_withclinical_femalePFI$risk <- factor(RiskScore_withclinical_femalePFI$risk, levels = c("low","high"))

#cox PH Model
res.cox <- coxph(Surv(OS_days, OS) ~ risk, data = RiskScore_withclinical_femalePFI)
summary(res.cox)


#-------Modell female PFI mit Endpunkt DSS-------

res.cox <- coxph(Surv(DSS_days, DSS) ~ risk, data = RiskScore_withclinical_femalePFI)
summary(res.cox)


#-------Modell female PFI mit Endpunkt PFI-------

res.cox <- coxph(Surv(PFI_days, PFI) ~ risk, data = RiskScore_withclinical_femalePFI)
summary(res.cox)


#-------Modell male OS mit Endpunkt OS-------

#import RiskScore_maleOS dataset

# join RiskScore and clinical data TCGA Cohorte
RiskScore_withclinical_maleOS <- left_join(RiskScore_maleOS, TCGA_HNSC_Master_clinical_data_v1_8_,by = "Patient_ID")
view(RiskScore_withclinical_maleOS)

#risklow als Referenzvariable festlegen
RiskScore_withclinical_maleOS$risk <- factor(RiskScore_withclinical_maleOS$risk, levels = c("low","high"))

#cox PH Model
res.cox <- coxph(Surv(OS_days, OS) ~ risk, data = RiskScore_withclinical_maleOS)
summary(res.cox)


#-------Modell male OS mit Endpunkt DSS-------

res.cox <- coxph(Surv(DSS_days, DSS) ~ risk, data = RiskScore_withclinical_maleOS)
summary(res.cox)


#-------Modell male OS mit Endpunkt PFI-------

res.cox <- coxph(Surv(PFI_days, PFI) ~ risk, data = RiskScore_withclinical_maleOS)
summary(res.cox)




#-------Modell male DSS mit Endpunkt OS-------

#import RiskScore_maleDSS dataset

# join RiskScore and clinical data TCGA Cohorte
RiskScore_withclinical_maleDSS <- left_join(RiskScore_maleDSS, TCGA_HNSC_Master_clinical_data_v1_8_,by = "Patient_ID")
view(RiskScore_withclinical_maleDSS)

#risklow als Referenzvariable festlegen
RiskScore_withclinical_maleDSS$risk <- factor(RiskScore_withclinical_maleDSS$risk, levels = c("low","high"))

#cox PH Model
res.cox <- coxph(Surv(OS_days, OS) ~ risk, data = RiskScore_withclinical_maleDSS)
summary(res.cox)


#-------Modell male DSS mit Endpunkt DSS-------

res.cox <- coxph(Surv(DSS_days, DSS) ~ risk, data = RiskScore_withclinical_maleDSS)
summary(res.cox)


#-------Modell male DSS mit Endpunkt PFI-------

res.cox <- coxph(Surv(PFI_days, PFI) ~ risk, data = RiskScore_withclinical_maleDSS)
summary(res.cox)



#-------Modell male PFI mit Endpunkt OS-------

#import RiskScore_malePFI dataset

# join RiskScore and clinical data TCGA Cohorte
RiskScore_withclinical_malePFI <- left_join(RiskScore_malePFI, TCGA_HNSC_Master_clinical_data_v1_8_,by = "Patient_ID")
view(RiskScore_withclinical_malePFI)

#risklow als Referenzvariable festlegen
RiskScore_withclinical_malePFI$risk <- factor(RiskScore_withclinical_malePFI$risk, levels = c("low","high"))

#cox PH Model
res.cox <- coxph(Surv(OS_days, OS) ~ risk, data = RiskScore_withclinical_malePFI)
summary(res.cox)


#-------Modell male PFI mit Endpunkt DSS-------

res.cox <- coxph(Surv(DSS_days, DSS) ~ risk, data = RiskScore_withclinical_malePFI)
summary(res.cox)


#-------Modell male PFI mit Endpunkt PFI-------

res.cox <- coxph(Surv(PFI_days, PFI) ~ risk, data = RiskScore_withclinical_malePFI)
summary(res.cox)

