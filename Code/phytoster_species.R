# only among those with both mgx and mbx
library(tidyverse)
library(MMUPHin)

setwd("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/")

load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/1.preprocess/pool_dt_spe_2stdy_1203.RData")

phyto <- c("phytoster", "stig", "camp", "bsit")
phyto_sd <- paste0(phyto, "_avg_sd")

summary(colSums(is.na(metadata[, c("age", "bmi", "calor_avg", "aofib_avg", phyto_sd)])))

##############################################################################
#                 run lm_meta for the main dataset
##############################################################################
identical(colnames(species_adj), rownames(metadata)) # TRUE
meta_phyto_sd <- list()
meta_results_sd <- list()

for (i in 1:length(phyto_sd)) {
  meta_phyto_sd[[i]] <- lm_meta(feature_abd = as.matrix(species_adj),
                                 batch = "study",
                                 exposure = phyto_sd[i],
                                 covariates = c("age", "bmi", "aofib_avg", "calor_avg"),
                                 covariates_random = 'id',
                                 data = metadata,
                                 control = list(verbose = T,
                                                rma_method = "FE",
                                                transform = "LOG",
                                                normalization = "none",
                                                output = paste0("./phyto_spe/", phyto_sd[i])))
  meta_results_sd[[i]] <- meta_phyto_sd[[i]]$meta_fits
  
}

speresults_sd <- bind_rows(meta_results_sd)
speresults_sd$feature <- gsub("s__", "", speresults_sd$feature)

sum(speresults_sd$qval.fdr<0.25) # 102

table(speresults_sd[speresults_sd$qval.fdr<0.25, ]$exposure)
# bsit_avg_sd      camp_avg_sd phytoster_avg_sd      stig_avg_sd 
# 48                5               47                2 

save.image(file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spe_v1.RData")

gdata::keep(speresults_sd, sure=T)
load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/spe_bio.RData")

length(intersect(speresults_sd[speresults_sd$qval.fdr<0.25,]$feature,
                 score_t2d_results[score_t2d_results$qval.fdr<0.25,]$feature)) # 27
length(intersect(speresults_sd[speresults_sd$qval.fdr<0.25,]$feature,
                 ratio_results[ratio_results$qval.fdr<0.25,]$feature)) # 14
length(intersect(speresults_sd[speresults_sd$qval.fdr<0.25,]$feature,
                 crp_results[crp_results$qval.fdr<0.25,]$feature)) # 0
length(intersect(speresults_sd[speresults_sd$qval.fdr<0.25,]$feature,
                 ldlc_results[ldlc_results$qval.fdr<0.25,]$feature)) # 0

aa <- merge(speresults_sd[speresults_sd$qval.fdr<0.25, c(1:5,15)],
            score_t2d_results_fdr[score_t2d_results_fdr$qval.fdr<0.25, c(1, 3:5,15)],
            by = "feature")
bb <- aa %>% filter(coef.x*coef.y < 0) %>% arrange(exposure, desc(coef.x)) %>% 
  mutate(exposure=case_when(exposure=="phytoster_avg_sd" ~ "Total phytosterol",
                            exposure=="bsit_avg_sd" ~ "b-Sitosterol",
                            exposure=="camp_avg_sd" ~ "Campesterol",
                            exposure=="stig_avg_sd" ~ "Stigmasterol"),
         exposure=factor(exposure,
                         levels=c("Total phytosterol", "b-Sitosterol", "Campesterol", "Stigmasterol"))) %>% 
  arrange(exposure, desc(coef.x))

a <- merge(speresults_sd[speresults_sd$qval.fdr<0.25, c(1:5,15)],
           ratio_results_fdr[ratio_results_fdr$qval.fdr<0.25, c(1, 3:5,15)],
           by = "feature")
b <- a %>% filter(coef.x*coef.y < 0) %>% arrange(exposure, desc(coef.x)) %>% 
  mutate(exposure=case_when(exposure=="phytoster_avg_sd" ~ "Total phytosterol",
                            exposure=="bsit_avg_sd" ~ "b-Sitosterol",
                            exposure=="camp_avg_sd" ~ "Campesterol",
                            exposure=="stig_avg_sd" ~ "Stigmasterol"),
         exposure=factor(exposure,
                         levels=c("Total phytosterol", "b-Sitosterol", "Campesterol", "Stigmasterol"))) %>% 
  arrange(exposure, desc(coef.x))

save.image(file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spe_v2.RData")

tableSx <- merge(speresults_sd[, c(1:5,15)],
            score_t2d_results[, c(1, 3:5,15)],
            by = "feature") %>%
  mutate(feature=gsub("_", " ", feature),
         exposure=case_when(exposure=="phytoster_avg_sd" ~ "Total phytosterol",
                            exposure=="bsit_avg_sd" ~ "b-Sitosterol",
                            exposure=="camp_avg_sd" ~ "Campesterol",
                            exposure=="stig_avg_sd" ~ "Stigmasterol"),
         exposure=factor(exposure,
                         levels=c("Total phytosterol", "b-Sitosterol", "Campesterol", "Stigmasterol")),
         pval.x=case_when(pval.x<0.001 ~ "<0.001",
                          pval.x>=0.001 & pval.x<0.01 ~ format(round(pval.x, 3), 3),
                          TRUE ~ format(round(pval.x, 2), 2)),
         qval.fdr.x=case_when(qval.fdr.x<0.001 ~ "<0.001",
                              qval.fdr.x>=0.001 & qval.fdr.x<0.01 ~ format(round(qval.fdr.x, 3), 3),
                          TRUE ~ format(round(qval.fdr.x, 2), 2)),
         pval.y=case_when(pval.y<0.001 ~ "<0.001",
                          pval.y>=0.001 & pval.y<0.01 ~ format(round(pval.y, 3), 3),
                          TRUE ~ format(round(pval.y, 2), 2)),
         qval.fdr.y=case_when(qval.fdr.y<0.001 ~ "<0.001",
                              qval.fdr.y>=0.001 & qval.fdr.y<0.01 ~ format(round(qval.fdr.y, 3), 3),
                              TRUE ~ format(round(qval.fdr.y, 2), 2))
  ) %>% arrange(exposure, feature)
write.csv(tableSx, file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/tableS4.csv",
          row.names = F)
