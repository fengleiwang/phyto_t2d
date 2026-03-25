# only among those with both mgx and mbx
library(tidyverse)

setwd("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0508/")
load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/1.preprocess/pool_dt_spe_met_2stdy_1203.RData")
gdata::keep(metadata_pool, species_adj_pool, sure=T)

phyto <- c("phytoster", "stig", "camp", "bsit")
phyto_sd <- paste0(phyto, "_avg_sd")

summary(colSums(is.na(metadata_pool[, c("age", "bmi", "calor_avg", "aofib_avg", phyto_sd)])))

metadata_mbs <- metadata_pool %>% filter(study=="MBS")
metadata_mlvs <- metadata_pool %>% filter(study=="MLVS")
species_mbs <- species_adj_pool[, metadata_mbs$id]
species_mlvs <- species_adj_pool[, metadata_mlvs$id]

# residual of age and bmi
species_mbs_resid <- data.frame(t(species_mbs))
species_mlvs_resid <- data.frame(t(species_mlvs))
identical(rownames(species_mbs_resid), metadata_mbs$id)
identical(rownames(species_mlvs_resid), metadata_mlvs$id)

for(i in 1:339) {
  temp <- metadata_mbs[, c("age", "bmi")]
  temp$y <- species_mbs_resid[, i]
  mod <- lm(y ~., data=temp)
  species_mbs_resid[, i] <- resid(mod)
  
  temp <- metadata_mlvs[, c("age", "bmi")]
  temp$y <- species_mlvs_resid[, i]
  mod <- lm(y ~., data=temp)
  species_mlvs_resid[, i] <- resid(mod)
}

dat_mbs <- cbind(metadata_mbs, species_mbs_resid)
dat_mlvs <- cbind(metadata_mlvs, species_mlvs_resid)

library(foreach)
library(doParallel)

# Determine the number of available cores
num_cores <- detectCores()-1
cl <- makeCluster(num_cores)

# Register the parallel backend
registerDoParallel(cl)

re_rf_spe_mbs <- list()
for (z in 1:100) {
  temp <- foreach(i = 32:35,
                  .combine = bind_rows,
                  .packages = c("randomForest", "tibble", "vip",
                                "dplyr", "cvTools")) %dopar%
    {
      dat_t <- data.frame(dat_mbs[, c(i, 96:434)])
      n.folds <- 5
      set.seed(sample(1:10000, 1))
      
      folds <- cvFolds(nrow(dat_t), K = n.folds)
      c.res <- tibble(
        actual_values = numeric(),
        predictions = numeric()
      )
      
      # Cross-validation loop
      for (j in 1:n.folds) {
        train_data <- dat_t[-folds$subsets[folds$which == j], ]
        test_data <- dat_t[folds$subsets[folds$which == j], ]
        num_trees <- 150
        mets <- colnames(dat_t)[1]
        rf_formula <- as.formula(paste0(mets, "~."))
        rf_model <- randomForest(rf_formula, data = train_data, ntree = num_trees)
        predictions <- predict(rf_model, newdata = test_data)
        actual_values <- test_data[, mets]
        
        c.res <- bind_rows(c.res, tibble(
          actual_values = actual_values,
          predictions = predictions
        ))
      }
      
      rho <- cor(c.res$actual_values, c.res$predictions, method = "spearman")
      pea <- cor(c.res$actual_values, c.res$predictions, method = "pearson")
      rsq <- metric_rsquared(c.res$actual_values, c.res$predictions)
      
      # # Bootstrapping
      # num_bootstraps <- 1000
      # boot_rsq <- numeric(num_bootstraps)
      # boot_pea <- numeric(num_bootstraps)
      # set.seed(222)
      # 
      # for (k in 1:num_bootstraps) {
      #   dat_boot <- c.res[sample(x = nrow(c.res), size = nrow(c.res), replace = TRUE), ]
      #   boot_rsq[[k]] <- metric_rsquared(dat_boot$actual_values, dat_boot$predictions)
      #   boot_pea[[k]] <- cor(dat_boot$actual_values, dat_boot$predictions, method = "pearson")
      # }
      # 
      # mean_r_squared <- mean(boot_rsq)
      # se_r_squared <- sd(boot_rsq)
      # mean_pea <- mean(boot_pea)
      # se_pea <- sd(boot_pea)
      
      # Return data row for this iteration
      tibble(
        phyto = colnames(dat_mbs)[i],
        Rho = rho,
        r=pea,
        R2 = rsq
        # R2_mean = mean_r_squared,
        # R2_se = se_r_squared,
        # pea_mean = mean_pea,
        # pea_se = se_pea
      )
    }
  temp$iter <- z
  re_rf_spe_mbs[[z]] <- temp
}
re_rf_spe_mbs <- bind_rows(re_rf_spe_mbs)

re_rf_spe_mlvs <- list()
for (z in 1:100) {
  temp <- foreach(i = 32:35,
                  .combine = bind_rows,
                  .packages = c("randomForest", "tibble", "vip",
                                "dplyr", "cvTools")) %dopar%
    {
      dat_t <- data.frame(dat_mlvs[, c(i, 96:434)])
      n.folds <- 5
      set.seed(sample(1:10000, 1))
      
      folds <- cvFolds(nrow(dat_t), K = n.folds)
      c.res <- tibble(
        actual_values = numeric(),
        predictions = numeric()
      )
      
      # Cross-validation loop
      for (j in 1:n.folds) {
        train_data <- dat_t[-folds$subsets[folds$which == j], ]
        test_data <- dat_t[folds$subsets[folds$which == j], ]
        num_trees <- 150
        mets <- colnames(dat_t)[1]
        rf_formula <- as.formula(paste0(mets, "~."))
        rf_model <- randomForest(rf_formula, data = train_data, ntree = num_trees)
        predictions <- predict(rf_model, newdata = test_data)
        actual_values <- test_data[, mets]
        
        c.res <- bind_rows(c.res, tibble(
          actual_values = actual_values,
          predictions = predictions
        ))
      }
      
      rho <- cor(c.res$actual_values, c.res$predictions, method = "spearman")
      pea <- cor(c.res$actual_values, c.res$predictions, method = "pearson")
      rsq <- metric_rsquared(c.res$actual_values, c.res$predictions)
      
      # # Bootstrapping
      # num_bootstraps <- 1000
      # boot_rsq <- numeric(num_bootstraps)
      # boot_pea <- numeric(num_bootstraps)
      # set.seed(222)
      # 
      # for (k in 1:num_bootstraps) {
      #   dat_boot <- c.res[sample(x = nrow(c.res), size = nrow(c.res), replace = TRUE), ]
      #   boot_rsq[[k]] <- metric_rsquared(dat_boot$actual_values, dat_boot$predictions)
      #   boot_pea[[k]] <- cor(dat_boot$actual_values, dat_boot$predictions, method = "pearson")
      # }
      # 
      # mean_r_squared <- mean(boot_rsq)
      # se_r_squared <- sd(boot_rsq)
      # mean_pea <- mean(boot_pea)
      # se_pea <- sd(boot_pea)
      
      # Return data row for this iteration
      tibble(
        phyto = colnames(dat_mlvs)[i],
        Rho = rho,
        r=pea,
        R2 = rsq
        # R2_mean = mean_r_squared,
        # R2_se = se_r_squared,
        # pea_mean = mean_pea,
        # pea_se = se_pea
      )
    }
  temp$iter <- z
  re_rf_spe_mlvs[[z]] <- temp
}
re_rf_spe_mlvs <- bind_rows(re_rf_spe_mlvs)
stopCluster(cl)

re_rf_spe_all <- rbind(re_rf_spe_mbs, re_rf_spe_mlvs)
re_rf_spe_all <- re_rf_spe_all %>% group_by(phyto, iter) %>% summarise_all(mean)
re_rf_spe_mlvs$study <- "MLVS"
re_rf_spe_mbs$study <- "MBS"
re_rf_spe_all$study <- "Average"

stdycol <- c("#E64B3577", "#4DBBD577", "#00A08777")
names(stdycol) <- c("Average", "MBS", "MLVS")
  
data_all <- bind_rows(list(re_rf_spe_all,
                           re_rf_spe_mbs,
                           re_rf_spe_mlvs))

data_all <- data_all %>% 
  mutate(phyto=case_when(phyto=="phytoster_avg_sd" ~ "Total phytosterol",
                         phyto=="bsit_avg_sd" ~ "b-Sitosterol",
                         phyto=="camp_avg_sd" ~ "Campesterol",
                         phyto=="stig_avg_sd" ~ "Stigmasterol"),
         phyto=factor(phyto, levels=c("Total phytosterol", "b-Sitosterol",
                                      "Campesterol", "Stigmasterol")),
         R2=r*r*100)

save.image(file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0508/phyto_spe_RF.RData")

library(ggplot2)
pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0508/phyto_spe_RF.pdf", 
    width = 7, height = 3.5, onefile = T) # Open a new pdf file
data_all %>% ggplot(aes(x=phyto, y=r, fill=study)) +
  geom_violin(width=0.8, position = position_dodge(width = 0.6)) +
  geom_boxplot(width=0.2, color="black", alpha=0.3, 
               outlier.shape = NA,
               position = position_dodge(width = 0.6)) +
  labs(y="Pearson correlation\ncoefficient",
       x="",
       fill="") +
  scale_fill_manual(values=stdycol) +
  theme_bw() + 
  theme(axis.text = element_text(size = 14, color="black"),
        axis.title.y = element_text(size = 14, color="black"),
        legend.text = element_text(size = 13, color="black")) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(.2, "cm"),
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        axis.line = element_blank(),
        legend.position = c(0.85, 0.8))
dev.off()
