#install.packages("glmnet")
#install.packages("survival")


library("glmnet")
library("survival")


rt=read.table("FPKM_Überlappende Gene Männer OS DSS PFI 0.005_Endpunkt PFI.txt",header=T,sep="\t", dec = ".")       
#rt$futime=rt$futime/365
rt$PFI_days=rt$PFI_days/365
rownames(rt)<-rt$Patient_ID

x=as.matrix(rt[,c(4:ncol(rt))])
#y=data.matrix(Surv(rt$futime,rt$fustat))
y=data.matrix(Surv(rt$PFI_days,rt$PFI_5y_event))

fit <- glmnet(x, y, family = "cox", maxit = 10000)
plot(fit, xvar = "lambda", label = FALSE, lw=2)

cvfit <- cv.glmnet(x, y, family = "cox", maxit = 10000)
abline(v=log(c(cvfit$lambda.min,cvfit$lambda.1se)),lty="dashed")
plot(cvfit)

coef <- coef(fit, s = cvfit$lambda.min)
index <- which(coef != 0)
actCoef <- coef[index]
lassoGene=row.names(coef)[index]
geneCoef=cbind(Gene=lassoGene,Coef=actCoef)
write.table(geneCoef,file="geneCoef_commongenes_malePFI_HPV_negative_V2.txt",sep="\t",quote=F,row.names=F)

riskScore=predict(cvfit, newx = x, s = "lambda.min",type="response")
#outCol=c("futime","fustat",lassoGene)
outCol=c("PFI_days","PFI_5y_event",lassoGene)
outTab=cbind(rt[,outCol],riskScore=as.vector(riskScore))
write.table(cbind(id=rownames(outTab),outTab),
            file="lassoRisk_commongenes_malePFI_HPV_negative_V2.txt",
            sep="\t",
            quote=F,
            row.names=F)

###################################################best cutoff
library(maxstat)
library(survival)
stat <- maxstat.test(Surv(outTab$PFI_days,outTab$PFI_5y_event)~outTab$riskScore, data = outTab, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
risk=as.vector(ifelse(riskScore>cutoff,"high","low"))
write.table(cbind(id=rownames(outTab),outTab,risk),
            file="MaxstatlassoRisk_commongenes_malePFI_HPV_negative_V2.txt",
            sep="\t",
            quote=F,
            row.names=F)

