library(openxlsx)
library(readr)
crosstabs <- read_delim("crosstabs.txt",
                        "\t", escape_double = FALSE, na = "NA",
                        trim_ws = TRUE)
sn <- crosstabs
names(sn)

sn.tab <- table(sn$Gender,sn$pN)
sn.tab

round (prop.table(sn.tab,1),2)

chisq.test(sn.tab)

#round (prop.table(sn.tab),2)

#round (prop.table(sn.tab,2),2)

