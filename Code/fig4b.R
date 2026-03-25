library(tidyverse)
library(ggplot2)

load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_ec_spestratified_v2.RData")
gdata::keep(metadata, enzy_stratified3, sure=T)

identical(metadata$UID, colnames(enzy_stratified3))
enzy_stratified3 <- data.frame(t(enzy_stratified3))
identical(metadata$UID, rownames(enzy_stratified3))
metadata$ec <- enzy_stratified3$EC1.3.99.4_s__Faecalibacterium_prausnitzii

LOG <- function(x) {
  y <- replace(x, x == 0, min(x[x>0]) / 2)
  return(log10(y))
}

# phyto-ec
aa <- data.frame(x=metadata[, "bsit_avg_sd"],
                 y=metadata$ec)
colnames(aa) <- c("phyto", "spe")
aa$logspe <- LOG(aa$spe)
aa$spe2 <- ifelse(aa$spe==0, "Absent", "Present")

pp0 <- ggplot(aes(x=spe2, y=phyto), data=aa) +
  geom_boxplot(fill="#F39B7F", width=0.3, 
               outlier.fill = "#F39B7F33", outlier.shape = 21) +
  labs(y="b-Sitosterol",
       title = "b-Sitosterol &\nEC1.3.99.4 (F. prausnitzii)") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=12),
        axis.title.x = element_blank(),
        axis.text.y = element_text(colour = "black", size=12),
        axis.text.x = element_text(colour = "black", angle=30, 
                                   vjust=0.5, hjust=0.5, size=12),
        plot.title = element_text(colour = "black", size=16, hjust = 0))
pp1 <- ggplot(aes(x=phyto, y=logspe), data=aa[aa$spe2=="Present",]) +
  geom_point(fill="#C04F15", shape=21, alpha=0.3) +
  geom_smooth(col="#C04F15", method="lm", se=F) +
  labs(x="b-Sitosterol",
       y="Log10 relative abundance\namong present") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=12),
        axis.text = element_text(colour = "black", size=12))

# ec-score
aaa <- data.frame(x=metadata$ec,
                 y=metadata$score_t2d)
colnames(aaa) <- c("ec", "score")
aaa$logec <- LOG(aaa$ec)
aaa$ec2 <- ifelse(aaa$ec==0, "Absent", "Present")

pp00 <- ggplot(aes(x=ec2, y=score), data=aaa) +
  geom_boxplot(fill="#F39B7F", width=0.3, 
               outlier.fill = "#F39B7F33", outlier.shape = 21) +
  labs(y="T2D metabolomic score",
       title = "EC1.3.99.4 (F. prausnitzii) &\nT2D metabolomic score") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=12),
        axis.title.x = element_blank(),
        axis.text.y = element_text(colour = "black", size=12),
        axis.text.x = element_text(colour = "black", angle=30, 
                                   vjust=0.5, hjust=0.5, size=12),
        plot.title = element_text(colour = "black", size=16, hjust = 0))
pp11 <- ggplot(aes(x=logec, y=score), data=aaa[aaa$ec2=="Present",]) +
  geom_point(fill="#C04F15", shape=21, alpha=0.3) +
  geom_smooth(col="#C04F15", method="lm", se=F) +
  labs(x="Log10 relative abundance\namong present",
       y="") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=12),
        axis.text = element_text(colour = "black", size=12),
        axis.text.y = element_blank())

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_ec_bio.pdf", 
    width = 8.4, height = 4.2, onefile = F) # Open a new pdf file
egg::ggarrange(pp0, pp1, pp00, pp11,
               ncol = 4, widths = c(1,3,1,3)) 
dev.off() # Close the file