# forest plot female OS DSS PFI alle Endpunkte

install.packages("forestplot")

library(forestplot)
library(dplyr)
library(ggplot2)


df <- structure(list(mean = c(NA, 5.82, 6.6926, 4.5019, 9.7206, 38.9947, 11.8307, 4.306, 8.0741, 8.3503),
                    lower = c(NA, 3.279, 2.897, 2.349, 5.037, 13.68, 5.687, 2.434, 3.482, 4.143),
                    upper = c(NA, 10.33, 15.46, 8.627, 18.76, 111.1, 24.61, 7.617, 18.72, 16.83)),
                    .Names = c("mean", "lower", "upper"),
                    row.names = c(NA, -10L),
                    class = "data.frame")
tabletext <- cbind(c("risk model", NA, "femaleOS", NA, NA, "femaleDSS", NA, NA, "femalePFI", NA),
                   c("endpoint", "OS", "DSS", "PFI", "OS", "DSS", "PFI", "OS", "DSS", "PFI"),
                   c("p_value", "1.77E-09", "8.57E-06", "5.79E-06", "1.20E-11", "7.06E-12", "3.84E-11", "5.26E-07", "1.14E-06", "2.96E-09"),
                   c("n", "L*81/H43", "L*75/H35", "L*78/H38", "L*85/H25", "L*85/H25", "L*85/H25", "L*78/H38", "L*75/H35", "L*78/H38"))

forestplot::forestplot(labeltext = tabletext,
             mean = df$mean,
             lower = df$lower,
             upper = df$upper,
             is.summary = c(TRUE, rep(FALSE, 9), TRUE),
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
             
                            
                    
                    
                    
