library(tidyverse)
library(readxl)

load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spescore.RData")
coef <- spe_coef_bsit[-1, ]
gdata::keep(coef, sure=T)

load("/n/holylabs/LABS/dwang_lab/Lab/T2D_meta/2.pool/pool_species_0506.RData")

# metadata_ped <- read_excel("/n/holylabs/LABS/dwang_lab/Lab/T2D_meta/1.preprocess/metadata/Pedersen_ST9.xlsx")
# metadata_ped <- metadata_ped %>% filter(Status %in% c("HC275", "MMC372", "UMCC222"))
# metadata1 <- metadata %>% filter(study != "Fromentin_2022 (DEU_DNK_FRA)")
# metadata2 <- metadata %>% filter(study == "Fromentin_2022 (DEU_DNK_FRA)" & randid %in% metadata_ped$ID)
# metadata <- rbind(metadata1, metadata2)

metadata <- metadata %>% filter(study != "NHSII (USA)" & status_new != "Pre")
species_zero <- species_zero[, metadata$randid]

tempspe <- species_zero[rownames(species_zero) %in% coef$spe, ]
setequal(rownames(tempspe), coef$spe) # TRUE
coef$spe <- factor(coef$spe, levels = rownames(tempspe))
coef <- coef %>% arrange(spe)

identical(rownames(tempspe), as.character(coef$spe)) # TRUE

score <- data.frame(randid=colnames(tempspe))
score$score <- colSums(tempspe*coef$coef)

metadata <- merge(metadata, score, by="randid")
metadata <- metadata %>% mutate(metf=case_when(metformin==1 ~ "Yes",
                                               metformin==0 ~ "No",
                                               study=="SOL (USA)" & is.na(metformin) ~ "No",
                                               TRUE ~ "Missing"))
repdata <- metadata %>% filter(status_new != "Pre") %>% 
  mutate(T2D=ifelse(status_new=="T2D", 1, 0)) %>% 
  group_by(study) %>%
  mutate(score_sd = scale(score)) %>%
  ungroup()

repdata %>%
  group_by(study) %>%
  summarise(mean = mean(score_sd), sd = sd(score_sd))

##############################
stdy <- unique(repdata$study)[c(1:6,8)]

library(meta)
results <- data.frame(study=stdy,
                      beta=NA,
                      se=NA,
                      or=NA,
                      lci=NA,
                      uci=NA,
                      p=NA)

for (i in 1:7) {
  tempdata=repdata[repdata$study==stdy[i], ]
  
  if (i %in% c(1,5,6)) {
    mod=glm(as.formula(paste0("T2D~score_sd+age+sex+bmi")),
            data=tempdata, family = "binomial")
  } else {
    mod=glm(as.formula(paste0("T2D~score_sd+age+sex+bmi+metf")),
            data=tempdata, family = "binomial")
  }
  
  summ=summary(mod)
  
  results$beta[i] <- summ$coefficients[2,1]
  results$se[i] <- summ$coefficients[2,2]
  results$p[i] <- summ$coefficients[2,4]
  
  results$or[i] <- exp(summ$coefficients[2,1])
  results$lci[i] <- exp(confint.default(mod)[2,1])
  results$uci[i] <- exp(confint.default(mod)[2,2])
}

zzz <- metagen(beta,
               se,
               studlab = study,
               method.tau = "DL",
               sm="MD",
               data=results)

zzz2 <- metagen(beta,
               se,
               studlab = study,
               method.tau = "DL",
               sm="MD",
               data=results[c(1:3,5:7),])

zzz3 <- metagen(beta,
                se,
                studlab = study,
                method.tau = "DL",
                sm="MD",
                data=results[c(1,2,4),])

results[8, "study"] <- "pooled"
results[8, "beta"] <- zzz$TE.fixed
results[8, "se"] <- zzz$seTE.fixed
results[8, "p"] <- zzz$pval.fixed

results[8, "or"] <- exp(zzz$TE.fixed)
results[8, "lci"] <- exp(zzz$TE.fixed-1.96*zzz$seTE.fixed)
results[8, "uci"] <- exp(zzz$TE.fixed+1.96*zzz$seTE.fixed)

results[9, "study"] <- "pooled_noSOL"
results[9, "beta"] <- zzz2$TE.fixed
results[9, "se"] <- zzz2$seTE.fixed
results[9, "p"] <- zzz2$pval.fixed

results[9, "or"] <- exp(zzz2$TE.fixed)
results[9, "lci"] <- exp(zzz2$TE.fixed-1.96*zzz2$seTE.fixed)
results[9, "uci"] <- exp(zzz2$TE.fixed+1.96*zzz2$seTE.fixed)

results[10, "study"] <- "pooledv2"
results[10, "beta"] <- zzz3$TE.fixed
results[10, "se"] <- zzz3$seTE.fixed
results[10, "p"] <- zzz3$pval.fixed

results[10, "or"] <- exp(zzz3$TE.fixed)
results[10, "lci"] <- exp(zzz3$TE.fixed-1.96*zzz2$seTE.fixed)
results[10, "uci"] <- exp(zzz3$TE.fixed+1.96*zzz2$seTE.fixed)

save.image(file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spescore_rep2.RData")

library(ggplot2)
results <- results %>% 
  mutate(study=case_when(study=="DIRECT-PLUS (ISR)" ~ 'DIRECT-PLUS',
                         study=="Fromentin_2022 (DEU_DNK_FRA)" ~ 'Fromentin_2022',
                         study=="SOL (USA)" ~ 'HCHS/SOL',
                         study=="Wu_2020a (SWE)" ~ 'Wu_2020a',
                         study=="Wu_2020b (SWE)" ~ 'Wu_2020b',
                         study=="Zhong_2019 (CHN)" ~ 'Zhong_2019',
                         study=="Qin_2012 (CHN)" ~ 'Qin_2012',
                         study=="pooled" ~ 'Pooled'),
         study=factor(study, levels=rev(c("DIRECT-PLUS", "Fromentin_2022", "HCHS/SOL",'Qin_2012',
                                          "Wu_2020a", "Wu_2020b", "Zhong_2019", "Pooled"))),
         col=ifelse(study=="Pooled", "Pooled", "Other"),
         wt=1/(se*se))
results$wt <- ifelse(results$study=="Pooled", 245, results$wt)
stdycol <- c("#C04F15", "red")
names(stdycol) <- c("Other", "Pooled")

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spescore_rep.pdf", 
    width = 4.8, height = 3.8, onefile = T) # Open a new pdf file
results %>% ggplot(aes(x=or, y=study, xmin=lci, xmax=uci)) +
  geom_vline(xintercept = 1, linetype="dashed", linewidth = 0.9) +
  geom_errorbar(width=0.25, linewidth=0.9) +
  geom_point(shape=ifelse(results$study=="Pooled", 18, 15), 
             aes(color=col, size=wt),
             position=position_dodge(width=0.8)) +
  scale_color_manual(values = stdycol) +
  scale_x_continuous(limits = c(0.3, 1.6), breaks=c(0.4,0.7,1,1.3,1.6)) +
  scale_size_continuous(range = c(1, 6.6)) +
  labs(x="Odds Ratio (95% CI)\nP-heterogeneity=0.87",
       y="") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.title = element_text(colour = "black", size=15),
        axis.text.y = element_text(colour = "black", size=15),
        axis.text.x = element_text(colour = "black", size=15),
        legend.position = "none")
dev.off()

### demo
pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spescore_rep_demo.pdf", 
    width = 3.8, height = 4, onefile = T) # Open a new pdf file
results %>% ggplot(aes(x=or, y=study, xmin=lci, xmax=uci)) +
  geom_vline(xintercept = 1, linetype="dashed", linewidth = 0.9) +
  geom_errorbar(width=0.25, linewidth=0.9) +
  geom_point(shape=ifelse(results$study=="Pooled", 18, 15), 
             aes(color=col, size=wt),
             position=position_dodge(width=0.8)) +
  scale_color_manual(values = stdycol) +
  scale_x_continuous(limits = c(0.3, 1.6), breaks=c(0.4,0.7,1,1.3,1.6)) +
  scale_size_continuous(range = c(1, 6.6)) +
  labs(x="",
       y="") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 2),
        axis.title = element_blank(),
        axis.text = element_blank(),
        legend.position = "none")
dev.off()