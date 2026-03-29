# somatic mutation analysis with maftools
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = "3.21")
BiocManager::install("maftools", force = TRUE)
BiocManager::install("TCGAbiolinks")

library(maftools)
library(TCGAbiolinks)
library(tidyverse)

gdc_dir <- "C:/Users/maria/OneDrive - stud.uni-heidelberg.de/R/somatic mutation analysis/GDCdata"

remove_nonmutated <- FALSE
# download maf file
query <- GDCquery(
  project = "TCGA-HNSC", 
  data.category = "Simple Nucleotide Variation", 
  access = "open", 
 # legacy = FALSE, 
  data.type = "Masked Somatic Mutation", 
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking")

GDCdownload(query, method = "api", files.per.chunk = 20, directory = gdc_dir)
#maf_TCGA <- GDCprepare(query, directory = "GDCdata")
#maf_TCGA <- maftools::read.maf(maf_TCGA,isTCGA = TRUE)
maf_tbl  <- GDCprepare(query, directory = gdc_dir)
maf_TCGA <- maftools::read.maf(maf_tbl, isTCGA = TRUE)

#--------------
#subset in high and low risk patients
#create character variable of Patient_IDs of high and low risk group
#import excel file: all cases only risk - 
clinical <- read.delim("MaxstatlassoRisk_commongenes_maleOS.txt", header = T, sep = "\t", dec = ".") 
high_risk <- clinical%>%
  filter(risk == "high")
high_risk_maf <- subsetMaf(maf = maf_TCGA, tsb = high_risk[["Patient_ID"]])

low_risk <- clinical%>%
  filter(risk == "low")
low_risk_maf <- subsetMaf(maf = maf_TCGA, tsb = low_risk[["Patient_ID"]])

#Analysis:
#define subgroup which should be analysed
risk_maf <- low_risk_maf
# visualisation
#general visualisation of maf dataset
plotmafSummary(maf = risk_maf, addStat = "median", 
               titvRaw = F)
#oncoplot
oncoplot(maf = risk_maf, legend_height = 8)
#transition & transversion plot
TCGA_titv <- titv(maf = risk_maf, plot = F, useSyn = T)
plotTiTv(res = TCGA_titv)
#Somatic Analysis
#somatic interaction analysis (which genes mutate or don`t mutate with other genes)
somaticInteractions(maf = risk_maf,top = 20, 
                    pvalue = c(0.05,0.1),
                    fontSize = 0.4, 
                    nShiftSymbols = 5)

#comparison of high vs. low risk patients
mutation_comparison <- mafCompare(m1 = low_risk_maf,
                                  m1Name = "low_risk",
                                  m2 = high_risk_maf,
                                  m2Name = "high_risk",
                                  minMut = 5,
                                  useCNV = F)
mutation_comparison

# hier evtl Mut sig Gene filtern

forestPlot(mafCompareRes = mutation_comparison,
           pVal = 0.01,
           geneFontSize = 0.6,
           titleSize = 1.2,
           lineWidth = 1)

differently_mutated_genes <- mutation_comparison$results$Hugo_Symbol[mutation_comparison$results$pval< 0.05]
differently_mutated_genes <- differently_mutated_genes[1:10]

coOncoplot(m1 = low_risk_maf,
           m1Name = "low_risk",
           m2 = high_risk_maf,
           m2Name = "high_risk",
           genes = differently_mutated_genes,
           geneNamefont = 0.6,
           legend_height = 6)

pdf(file = "coBarplot.pdf")
coBarplot(m1 = low_risk_maf,
          m1Name = "low_risk",
          m2 = high_risk_maf,
          m2Name = "high_risk",
          showLegend = T)
dev.off()


# drug gene interactions
dgi_high_risk <- drugInteractions(high_risk_maf)
dgi_low_risk <- drugInteractions(low_risk_maf)


# oncogenic pathways
pathways_high_risk <- OncogenicPathways(high_risk_maf) 
pathways_low_risk <- OncogenicPathways(low_risk_maf)

PlotOncogenicPathways(maf = high_risk_maf, pathways = "TP53")


