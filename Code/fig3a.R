# only among those with both mgx and mbx
library(tidyverse)

load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/1.preprocess/pool_dt_spe_met_2stdy_1203.RData")

phyto <- c("phytoster", "stig", "camp", "bsit")
phyto_avg_sd <- paste0(phyto, "_avg_sd")

colSums(is.na(metadata_pool[, c("hscrp", "ldlc", "hdlc", "tg")]))
metadata_pool$log_ratio <- log(metadata_pool$tg/metadata_pool$hdlc)
metadata_pool$log_hscrp <- log(metadata_pool$hscrp)
metadata_pool$log_ldlc <- log(metadata_pool$ldlc)
metadata_pool$act[is.na(metadata_pool$act)] <- median(metadata_pool$act, na.rm=T)
metadata_pool$alco[is.na(metadata_pool$alco)] <- median(metadata_pool$alco, na.rm=T)

cor(metadata_pool[, phyto_avg_sd], 
    metadata_pool[, c("score_t2d",
                      "log_ratio", "log_hscrp", "log_ldlc")])

bio <- c("score_t2d", 
         "log_ratio", "log_hscrp", "log_ldlc")
res_r <- data.frame(phyto=rep(phyto, each=4),
                    bio=rep(bio, 4),
                    r=NA,
                    p=NA)

for(i in 1:4) {
  for (j in 1:4) {
    x=metadata_pool %>% pull(phyto_avg_sd[i])
    y=metadata_pool %>% pull(bio[j])
    temp <- cor.test(x, y)
    res_r[4*(i-1) + j, "r"]=temp$estimate
    res_r[4*(i-1) + j, "p"]=temp$p.value
  }
}

res_r$r <- as.numeric(res_r$r)
res_r$p <- as.numeric(res_r$p)

save.image("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_bio.RData")

library(ggplot2)
p1 <- metadata_pool %>% ggplot(aes(x=phytoster_avg_sd, y=score_t2d)) +
  geom_point(fill="#00A087", shape=21, alpha=0.3) +
  geom_smooth(method = "lm", color="#3B7D23", se=F) +
  labs(x="Total phytosterol",
       y="T2D metabolomic score") +
  scale_y_continuous(limits=c(-2.4, 3.2), breaks=c(seq(-2,3,1))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=15),
        axis.text = element_text(colour = "black", size=15)) +
  annotate("text", x = 2.2, y = 3, label = "Pearson r = -0.32",
           size=5, color="red")

p2 <- metadata_pool %>% ggplot(aes(x=bsit_avg_sd, y=score_t2d)) +
  geom_point(fill="#F39B7F", shape=21, alpha=0.3) +
  geom_smooth(method = "lm", color="#C04F15", se=F) +
  labs(x="b-Sitosterol",
       y="") +
  scale_y_continuous(limits=c(-2.4, 3.2), breaks=c(seq(-2,3,1))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=15),
        axis.text = element_text(colour = "black", size=15),
        axis.text.y = element_blank()) +
  annotate("text", x = 2.4, y = 3, label = "Pearson r = -0.33",
           size=5, color="red")

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_bio.pdf", 
    width = 7, height = 3.5, onefile = F) # Open a new pdf file
egg::ggarrange(p1, p2, nrow = 1)
dev.off()

p3 <- metadata_pool %>% ggplot(aes(x=camp_avg_sd, y=score_t2d)) +
  geom_point(fill="#4DBBD5", shape=21, alpha=0.3) +
  geom_smooth(method = "lm", color="#215F9A", se=F) +
  labs(x="Campsterol",
       y="T2D metabolomic score") +
  scale_y_continuous(limits=c(-2.4, 3.2), breaks=c(seq(-2,3,1))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=15),
        axis.text = element_text(colour = "black", size=15)) +
  annotate("text", x = 2.2, y = 3, label = "Pearson r = -0.29",
           size=5, color="red")

p4 <- metadata_pool %>% ggplot(aes(x=stig_avg_sd, y=score_t2d)) +
  geom_point(fill="#E64B35", shape=21, alpha=0.3) +
  geom_smooth(method = "lm", color="#E61835", se=F) +
  labs(x="Stigmasterol",
       y="") +
  scale_y_continuous(limits=c(-2.4, 3.2), breaks=c(seq(-2,3,1))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=15),
        axis.text = element_text(colour = "black", size=15),
        axis.text.y = element_blank()) +
  annotate("text", x = 2.4, y = 3, label = "Pearson r = -0.15",
           size=5, color="red")

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_bio_suppl.pdf", 
    width = 7, height = 3.5, onefile = F) # Open a new pdf file
egg::ggarrange(p3, p4, nrow = 1)
dev.off()
