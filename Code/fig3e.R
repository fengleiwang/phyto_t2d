# scale species
# only among those with both mgx and mbx
library(tidyverse)
library(glmnet)

setwd("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/")
load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/1.preprocess/pool_dt_spe_met_2stdy_1203.RData")
gdata::keep(metadata_pool, species_adj_pool, sure=T)

species_adj_pool <- data.frame(t(species_adj_pool))
identical(rownames(species_adj_pool), metadata_pool$id)

hist(metadata_pool$bsit_avg_sd)
record_bsit = data.frame(idleft=metadata_pool$id,
                         NoMetabs=NA)

allspe <- colnames(species_adj_pool)
spe_coef_bsit = data.frame(spe=c("intercept", allspe))
score_bsit <- data.frame()

data_all <- cbind(metadata_pool, species_adj_pool)

data_all[data_all$study=="MLVS", 95:433] <- scale(data_all[data_all$study=="MLVS", 95:433])
data_all[data_all$study=="MBS", 95:433] <- scale(data_all[data_all$study=="MBS", 95:433])

for (i in 1:465) { 
  train=data_all[-i, ]
  
  Training_CV = cv.glmnet(as.matrix(train[, allspe]), 
                          train$bsit_avg_sd, 
                          nfolds=10, alpha=0.5, 
                          family="gaussian")
  lambda_min_10F = Training_CV$lambda.min
  
  Training_M = glmnet(as.matrix(train[, allspe]), 
                      train$bsit_avg_sd, 
                      alpha=0.5,
                      family="gaussian")
  cmin = coef(Training_M, s=lambda_min_10F)
  
  coefmin = data.frame(cmin[which(cmin[,1]!=0),])
  names(coefmin) = "coef"
  spe_coef_bsit[, ncol(spe_coef_bsit)+1]=cmin[,1]
  names(spe_coef_bsit)[ncol(spe_coef_bsit)] = paste("rep", i,sep='')
  
  test=data_all[i, ]
  test[, ncol(test)+1] = as.numeric(predict(Training_M, 
                                            as.matrix(test[, allspe]), 
                                            type="response", 
                                            s=lambda_min_10F)[,1]) - coefmin$coef[1]
  names(test)[ncol(test)] = "bsit_score"
  score_bsit <- rbind(score_bsit, test)
}
cor(score_bsit$bsit_score, score_bsit$bsit_avg_sd) # 0.3688
cor(score_bsit$bsit_score, score_bsit$score_t2d) # -0.2163

library(ggplot2)
score_bsit %>% ggplot(aes(x=bsit_score, y=score_t2d)) +
  geom_point() +
  geom_smooth(col="red", method="lm", se=F)
spe_coef_bsit$coef <- rowMeans(spe_coef_bsit[, 2:466])
spe_coef_bsit$n <- rowSums(spe_coef_bsit[, 2:466]!=0)
spe_coef_bsit <- spe_coef_bsit[, c(1,467,468)]
save(spe_coef_bsit, file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spescore_coef.RData")

save.image("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905//phyto_spescore.RData")

score_bsit$bsit_score_dec <- ntile(score_bsit$bsit_score, n=10)

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spescore.pdf", 
    width = 3.8, height = 4, onefile = T) # Open a new pdf file
score_bsit %>% ggplot(aes(x=factor(bsit_score_dec), y=score_t2d)) +
  geom_smooth(col="#C04F15", method="lm", se=F, aes(group=1)) +
  geom_boxplot(fill="#F39B7F", width=0.5, alpha = 0.7,
               outlier.fill = "#F39B7F33", outlier.shape = 21) +
  scale_y_continuous(limits=c(-2.4, 3.2), breaks=c(seq(-2,3,1))) +
  labs(x="Microbial score for b-Sitosterol\n(Deciles)",
       y="T2D metabolomic score") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=15),
        axis.text = element_text(colour = "black", size=15)) +
  annotate("text", x = 3.6, y = 3.15, label = "Pearson r = -0.22",
           size=5, color="red")
dev.off()

### demo
pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spescore_demo.pdf", 
    width = 3.8, height = 4, onefile = T) # Open a new pdf file
score_bsit %>% ggplot(aes(x=factor(bsit_score_dec), y=score_t2d)) +
  geom_smooth(col="#C04F15", method="lm", se=F, aes(group=1)) +
  geom_boxplot(fill="#F39B7F", width=0.5, alpha = 0.7,
               outlier.fill = "#F39B7F33", outlier.shape = 21) +
  scale_y_continuous(limits=c(-2.4, 3.2), breaks=c(seq(-2,3,1))) +
  labs(x="",
       y="") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 2),
        axis.title = element_blank(),
        axis.text = element_blank())
dev.off()

# spescore-phyto
pp <- score_bsit %>% ggplot(aes(x=bsit_score, y=bsit_avg_sd)) +
  geom_point(fill="#F39B7F", shape=21, alpha=0.3) +
  geom_smooth(method = "lm", color="#C04F15", se=F) +
  labs(x="Microbial score for b-sitosterol",
       y="b-sitosterol intake") +
  # scale_y_continuous(limits=c(-2.4, 3.2), breaks=c(seq(-2,3,1))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=15),
        axis.text = element_text(colour = "black", size=15)) +
  annotate("text", x = -1.1, y = 4, label = "Pearson r = 0.37",
           size=4.5, color="red")

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spescore_cor.pdf", 
    width = 3.6, height = 3.5, onefile = T) # Open a new pdf file
pp
dev.off()
