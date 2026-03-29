library(survival)
library(ggplot2)
library(survminer)
library(grid)
library(mvtnorm)
library(stats4)
library(modeltools)
library(zoo)
library(strucchange)
library(sandwich)
library(party)
library(maxstat)
library(dplyr)
rt=read.table("clinicalExp_female.txt",header=T,sep="\t")
outTab=data.frame()
for(gene in colnames(rt[,3:ncol(rt)])){
  count_zero<-sum(rt[,gene]==0)
  outTab=rbind(outTab,cbind(gene=gene,zero_num=count_zero))
}
write.table(outTab,file="zero.xls",sep="\t",row.names=F,quote=F)
zero=read.table("zero.xls",header=T,sep="\t")
num<-as.numeric(nrow(rt))/2 
zero<-filter(zero,zero_num >num)
genelist<-zero[,1]
genelist<-as.matrix(genelist)

rt$futime=rt$futime/365.25
rt<-select(rt,-genelist)
outTab=data.frame()
for(gene in colnames(rt[,3:ncol(rt)])){
  stat <- maxstat.test(Surv(futime, fustat)~rt[,gene], data = rt, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
  cutoff<-stat$estimate
  group = rt[,gene]<=cutoff
  sur <- survdiff(Surv(futime, fustat)~group, data = rt)
  pValue=1-pchisq(sur$chisq,df=1)
  pValue=signif(pValue,4)
  pValue=format(pValue, scientific = TRUE)
  n<-as.data.frame(sur$n)
  n1<-n[1,]
  n1<-as.numeric(n1$Freq)
  n2<-n[2,]
  n2<-as.numeric(n2$Freq)
  n=n1/n2
  fit <- survfit(Surv(futime, fustat)~group, data = rt)
  m<-surv_median(fit)
  m1<-m[1,]
  m1<-as.numeric(m1$median)
  m2<-m[2,]
  m2<-as.numeric(m2$median)
  m=m1-m2
  count_zero<-sum(rt[,gene]==0)
  outTab=rbind(outTab,cbind(gene=gene,cutoff=cutoff,Highgroup_num=n1,Lowgroup_num=n2,sample_ratio=n,
                            Highgroup_median=m1,Lowgroup_median=m2,median_difference=m,zero_num=count_zero,LogRank_pValue=pValue))
}
write.table(outTab,file="survival_female.xls",sep="\t",row.names=F,quote=F)



###KM-plot
library(dplyr)
library(survminer)
library(survival)
library(ggplot2)
library(maxstat)

target<-rt$AIMP1

stat <- maxstat.test(Surv(futime, fustat)~target, data = rt, smethod="LogRank",pmethod="exactGauss", abseps=0.01)
cutoff<-stat$estimate
group = ifelse(target<=cutoff,1,0)
group = as.factor(group)
levels(group) = c("High", "Low")
fit <- survfit(Surv(futime, fustat)~group, data = rt)
print(fit)
ggsurvplot(fit, 
           pval = TRUE, 
           xlab = "Years",
           ylab = "Survival probability",
           title = "Overall Survival",
           break.time.by = (1),
           risk.table = TRUE,
           risk.table.col = NULL,
           risk.table.y.text = FALSE,
           xlim = c(0, 10))
