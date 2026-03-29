# univariate klinische Variablen male OS Endpunkt OS
library(devtools)
library(forestplot)
library(dplyr)
library(ggplot2)




df <- structure(list(mean = c(NA, 0.3627, NA, 1.797, NA, 2.004, NA, 3.5547, NA, 1.6367, NA, 1.8214, NA, 2.196, NA, 5.3421, NA),
                     lower = c(NA, 0.169, NA, 1.184, NA, 1.417, NA, 2.032, NA, 1.061, NA, 1.234, NA, 1.429, NA, 3.614, NA),
                     upper = c(NA, 0.7782, NA, 2.729, NA, 3.416, NA, 6.217, NA, 2.526, NA, 2.689, NA, 3.375, NA, 7.895, NA)),
                .Names = c("mean", "lower", "upper"),
                row.names = c(NA, -17L),
                class = "data.frame")
tabletext <- cbind(c("clinical variables", "HPV16", NA, "pT", NA, "pN", NA, "ECS", NA, "ALI", NA, "marign status", NA, "PNI", NA, "risk", NA),
                   c("feature", "positive", "negative*", "T3-T4", "T1-T2*", "N+", "N0*", "yes", "no*", "yes", "no*", "positive", "negative*", "yes", "no*", "high", "low*"),
                   c("n", "45", "290", "230", "111", "180", "114", "31", "166", "93", "146", "75", "241", "113", "137", "148", "206"),
                   c("p_value", "0.0092", NA, "0.0056", NA, "0.0004", NA, "8.73E-06", NA, "0.026", NA, "0.0026", NA, "0.0003", NA, "<2E-16", NA))

forestplot(labeltext = tabletext,
           mean = df$mean,
           lower = df$lower,
           upper = df$upper,
             is.summary = c(TRUE, rep(FALSE, 18)),
             boxsize = 0.2,
             clip = c(0.1, 100),
             xticks = c(0.1, 1, 10, 100),
             xlog = TRUE,
             xlab = "HR 95% CI",
             vertices = TRUE,
             hrzl_lines = gpar(col = "#444444"),
             col = fpColors(box = "darkblue",
                            line = "darkblue",
                            summary = "royalblue"))

