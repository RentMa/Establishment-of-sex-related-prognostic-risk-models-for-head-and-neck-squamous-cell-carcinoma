#Heatmap and Clustering supervised


install.packages("ComplexHeatmap")

library(ComplexHeatmap) #Making the Heatmap
library(circlize) #colours
library(RColorBrewer) # colours
library(tidyverse) # data mangement
library(dplyr) #loading data
library(tibble)
#-----FEMALE------
#annotations <- read_delim("heatmap_clinical_female_DSSrisk.txt",
                          "\t", escape_double = FALSE, locale = locale(decimal_mark = "."), trim_ws = TRUE)

#countdata <- read.delim("countdata_female_DSSrisk.txt", header = T, sep = "\t", dec = ".")


#------MALE------

annotations <- read_delim("heatmap_clinical_male_OSrisk.txt",
"\t", escape_double = FALSE, locale = locale(decimal_mark = "."), trim_ws = TRUE)
countdata <- read.delim("countdata_male_OSrisk.txt", header = T, sep = "\t", dec = ".")

#as.character(annotations$pT)
#class(annotations$pT)
gCoef <- read.delim("GeneCoefficiant_male.txt", header = T, sep = "\t", dec = ".")

arrangedata<- annotations%>%
  dplyr::select(Patient_ID,riskScore)

clinical<-annotations
expression <- countdata

expression[,1] <- expression$Tags
rownames(expression)<- expression$Tags

clinical[,1] <- clinical$Patient_ID
rownames(clinical)<- clinical$Patient_ID

expression$Tags<- NULL

colnames(expression) <- gsub("\\.", "-", colnames(expression)) #changes . in expression to - like in clinical
#clinical$Patient_ID <- NULL

#Clustering======

heatmap <- expression
heatmap <- as.matrix.data.frame(heatmap)

# converting to a data frame

#Ln+1 Transformation auf die Daten anwenden

heatmap <- log(heatmap+1)
heatmap <- scale(t(heatmap), center = T, scale = T) #subtracting mean and dividing with SD

#ranking heatmap from low to high riskscore
heatmap <-as.data.frame(heatmap)
heatmap<-tibble::rownames_to_column(heatmap,"Patient_ID")

heatmap<- left_join(heatmap, arrangedata, by="Patient_ID")
heatmap$riskScore<- as.numeric(heatmap$riskScore)
heatmap<- heatmap%>%
  arrange(abs(riskScore))

rownames(heatmap)<- heatmap$Patient_ID
heatmap <-as.data.frame(heatmap)
heatmap<-heatmap%>%
  filter(!is.na(heatmap$riskScore))
heatmap$Patient_ID<-NULL
#heatmap$Patient_ID<- NULL 
heatmap<-heatmap%>%
  filter(!is.na(heatmap$riskScore))
heatmap$riskScore<- NULL 
heatmap <- as.matrix.data.frame(heatmap)

#Annotations========

clinical <- clinical %>% 
  dplyr::select(Patient_ID, risk, pT, pN, Extracapsular_spread, PNI, 
                HPV16, Subsite, OS_5y, 
                riskScore,
  ) %>% # selecting your annotations
  #mutate(DSS_5Y = as.factor(ifelse(DSS_5Y == "z", "No", "Yes"))) %>% # OPTIONAL: Changing some levels
  #OPTIONAL: Renaming
  #dplyr::rename(`Cluster` = Group) %>% #OPTIONAL: Renaming
  as.data.frame(.) #data frame


row.names(clinical) <- clinical$Patient_ID
clinical$Patient_ID <- NULL

clinical$riskScore<- as.numeric(clinical$riskScore)
clinical<-clinical%>%
  arrange(abs(riskScore))

clinical<-clinical%>%
  filter(!is.na(clinical$riskScore))
clinical$riskScore <- NULL

mypal <- brewer.pal(3, "Set1") # making colours
mypal2 <- brewer.pal(9, "Set1")

annocolours <- list(
  risk =c(high=mypal[1], low=mypal[2]),
  Gender= c(Male=mypal[1], Female=mypal[2]),
  HPV16 = c(Positive =mypal[1], Negative= mypal[2], 'z'=mypal2[9]),
  pT= c('T3-4'=mypal[1], 'T1-2'=mypal[2], 'NA'=mypal[3]),
  pN= c('N+'=mypal[1], N0=mypal[2], z=mypal[3]),
  geneCoef= c(positive =mypal[1], negative =mypal[2]),
  Extracapsular_spread= c(Yes =mypal[1], No=mypal[2], z=mypal[3]),
  PNI= c(Yes =mypal[1], No=mypal[2], z=mypal[3]),
  Subsite= c('Oral_cavity'=mypal2[1], Larynx=mypal2[2], Oropharynx=mypal2[3], Hypopharynx=mypal2[5], z =mypal2[6]),
  OS_5y = c(No=mypal[2], Yes=mypal[1], 'z'=mypal[3])
)


gCoef$Tags <- NULL
#Creating annotations
clinical_annotations = HeatmapAnnotation(df = clinical, which = "column", col = annocolours, annotation_name_side = "left")
gene_annotation = HeatmapAnnotation(df = gCoef , which = "row", col = list(geneCoef = c(negative=mypal[2], positive=mypal[1])))



#col_rna = colorRamp2(seq(min(heatmap), max(heatmap), length = 3), c("blue", "#EEEEEE", "red"), space = "LAB", transparency = 0)
#col= colorRamp2(c(min(heatmap, na.rm=T), median(heatmap, na.rm=T), max(heatmap, na.rm=T)), c("blue", "white", "red"))
col_rna = colorRamp2(c(-4, 0, 4), c("blue", "#EEEEEE", "red"), space = "LAB", transparency = 0)
#Heatmap========

HM_rna <- ComplexHeatmap::Heatmap(t(heatmap),
                                  col = col_rna,
                                  name = "Expression",
                                  clustering_distance_rows = "euclidean",
                                  clustering_method_rows = "average",
                                  #cluster_rows = TRUE,
                                  cluster_columns = FALSE,
                                  #clustering_distance_columns = "euclidean",
                                  #clustering_method_columns = "ward.D2",
                                  #column_split = ,
                                  #column_title =  c(""),
                                  #column_title_side = "bottom",
                                  row_split = 2,
                                  #row_split = geneCoef$geneCoef,
                                  row_title = c("",""),
                                  row_title_rot = 0,
                                  show_column_names = FALSE,
                                  show_row_names = TRUE,
                                  show_row_den = FALSE,
                                  row_names_gp = gpar(fontsize=10),
                                  #use_raster = TRUE,
                                  #raster_device = "png",
                                  top_annotation = clinical_annotations,
                                  left_annotation = gene_annotation,
                                  width = unit (12, "cm"),
                                  height = unit (12, "cm"))

#left_annotation = gene_annotation

draw(HM_rna)
dev.print(pdf, "Heatmap_ranked_maleOSrisk_significant_variables_fromcrosstab.pdf", width = 18, height = 18)



