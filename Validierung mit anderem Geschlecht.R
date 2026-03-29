#Modell male OS mit Frauen


library("glmnet")
library("readr")
library("survival")
library("maxstat")

outTab <- read.delim("male OS model for female_Berechnung RiskScore Endpunkt PFI.txt", header = TRUE, sep = "\t", dec = ".")
rownames(outTab) <- outTab$Patient_ID
outTab$Patient_ID <- NULL

stat <- maxstat.test(Surv(outTab$PFI_days,outTab$PFI_5y_event)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))
write.table(cbind(id=rownames(outTab),outTab,risk),
            file="male OS Modell mit Frauen_Einteilung_risk_EndpunktPFI.txt",
            sep="\t",
            quote=F,
            row.names=F)


#Modell female DSS mit Männern

outTab <- read.delim("female DSS risk modell for males_Berechnung RiskScore EndpunktPFI.txt", header = TRUE, sep = "\t", dec = ".")
rownames(outTab) <- outTab$Patient_ID
outTab$Patient_ID <- NULL

stat <- maxstat.test(Surv(outTab$PFI_days,outTab$PFI_5y_event)~outTab$RiskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
risk=as.vector(ifelse(outTab$RiskScore>cutoff,"high","low"))
write.table(cbind(id=rownames(outTab),outTab,risk),
            file="female DSS Modell mit Männern_Einteilung_risk_EndpunktPFI.txt",
            sep="\t",
            quote=F,
            row.names=F)
