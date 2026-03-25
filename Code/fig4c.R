library(tidyverse)
library(ggplot2)

load(file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/ec_spestratified_met.RData")
gdata::keep(results4, sure=T)

results4$name[results4$name=="Deoxycholic acid glycine conjugate"] <- "Glycodeoxycholic acid"

library(stringr)
data1 <- data.frame(group=str_sub(results4$name, -3, -1),
                    y=results4$name,
                    x=results4$beta_t2d) %>% 
  mutate(order=case_when(group=="TAG" ~ 2,
                         group=="DAG" ~ 1,
                         TRUE ~ 0)) %>%
  arrange(order,x)
data2 <- data.frame(y=results4$name,
                    x=results4$coef)
data1$group <- ifelse(data1$x>0, "t2d_pos", "t2d_neg")
data2$group <- ifelse(data2$x>0, "ec_pos", "ec_neg")
data1$group2 <- "T2D risk"
data2$group2 <- "Enzyme"
dataall <- rbind(data1[,c(2,3,1,5)], data2) %>% mutate(y=factor(y, levels=data1$y))

gpcol <- c("#d01c8bcc", "#4dac26cc", "#ca0020cc","#0571b0cc")
names(gpcol) <- c("t2d_pos", "t2d_neg", "ec_pos", "ec_neg")

gpcol2 <- c("#d01c8b", "#4dac26")
names(gpcol2) <- c("T2D risk", "Enzyme")

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/ec_spestratified_met_plot.pdf", 
    width = 7.5, height = 13, onefile = F) # Open a new pdf file
dataall %>% ggplot(aes(x, y)) +
  geom_errorbarh(aes(xmin = 0, xmax = x, color = group2),
                 height = 0, linewidth = 1.5,
                 position = position_dodge(width = .3)) +
  geom_point(aes(color = group2), size = 5,
             position = position_dodge(width = .3)) +
  geom_vline(xintercept = 0, linetype="dashed", linewidth = 1.2) +
  scale_x_continuous(limits=c(-0.5, 0.67), breaks = seq(-0.4,0.6,0.2)) +
  scale_color_manual(values = gpcol2) +
  labs(x = "Coefficients",
       y = "",
       color = "") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1.8),
        axis.title = element_text(colour = "black", size=17),
        axis.text = element_text(colour = "black", size=17),
        legend.text = element_text(colour = "black", size=16),
        legend.position = "top",
        plot.margin = unit(c(1,0.2,0.2,0.2), "cm"))
dev.off() # Close the file
