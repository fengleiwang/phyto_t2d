library(tidyverse)
library(dplyr)

nhs1 <- read.csv("/udd/nhfwa/phyto/202509/biomarker/data_nh_bio.csv", header = T)
nhs2 <- read.csv("/udd/nhfwa/phyto/202509/biomarker/data_n2_bio.csv", header = T)
hpfs <- read.csv("/udd/nhfwa/phyto/202509/biomarker/data_hp_bio.csv", header = T)

nhs1$cohort="nh" 
nhs2$cohort="n2"
hpfs$cohort="hp"

pool=bind_rows(nhs1, nhs2)
pool=bind_rows(pool, hpfs)

check1 <- data.frame(table(pool$endpoint))
check2 <- data.frame(table(pool[pool$caco==1,]$endpoint))
identical(check1$Var1, check2$Var1)
check2$total <- check1$Freq
check2$per <- check2$Freq/check1$Freq

# Kidney function and Cognitive and Physical decline in Older women, PMID: 18261857
# HSS: hormone stability study, <100
# Alcohol Use And Heart Disease (each participant is a cvd case, so caco=1 for entire dataset)
# "cvd" is a project studying CVD in diabetes
# "pts" is a project studying CVD in ptsd, PMID: 28778657

pool$dbbase2 <- ifelse(pool$age_diab<pool$age_blddraw, 1, NA)
pool <- pool %>% filter(canbase==0 & hrtbase==0 & strbase==0 & dbbase==0 & is.na(dbbase2)) %>% 
  filter(!(endpoint %in% c("pts", "dt", "kid") & caco==0)) %>%
  filter(!(endpoint %in% c("alc", "hss", "cvd")))

##############################################
#       phyto-biomarker associations
##############################################
pool$hp <- ifelse(pool$cohort=="hp",1,0)
pool$n2 <- ifelse(pool$cohort=="n2",1,0)

pool$pmhc2 <- ifelse(pool$pmhc %in% c(2,5), 1, 0)
pool$pmhc3 <- ifelse(pool$pmhc==3, 1, 0)
pool$pmhc4 <- ifelse(pool$pmhc==4, 1, 0)
pool$pmhc9 <- ifelse(pool$pmhc==9, 1, 0)

phyto <- c("phytoster_avg", "stig_avg", "camp_avg", "bsit_avg")

bio <- c("adj_lncpep", "adj_lna1c", "adj_lnchol",  "adj_lnldl", # "adj_lnhdl", "adj_lntrig", 
         "adj_lnratio", "adj_lncrp", "adj_lnadipo", "adj_lnleptin") 

results <- list()

for(k in 1:length(phyto)) {
  tempres <- data.frame(phyto=phyto[k],
                        bio=bio,
                        n=NA,
                        beta=NA,
                        lci=NA,
                        uci=NA,
                        p=NA,
                        b2=NA,
                        b2_lci=NA,
                        b2_uci=NA,
                        b3=NA,
                        b3_lci=NA,
                        b3_uci=NA,
                        b4=NA,
                        b4_lci=NA,
                        b4_uci=NA,
                        b5=NA,
                        b5_lci=NA,
                        b5_uci=NA,
                        b5_p=NA,
                        pmed=NA)
  for (i in 1:length(bio)) {
    aaa <- phyto[k]
    tempdata <- pool[!is.na(pool[, aaa]),]
    tempdata <- tempdata[!is.na(tempdata[,bio[i]]),]
    
    tempdata$quin <- cut(tempdata[, aaa], 
                         breaks = quantile(tempdata[, aaa], probs = seq(0, 1, 0.2), na.rm = TRUE), 
                         include.lowest = TRUE, 
                         labels = FALSE)
    tempmed <- tempdata %>% group_by(quin) %>% summarize(med=median(get(aaa)))
    tempdata <- merge(tempdata, tempmed, by="quin", all = T)
    
    tempmod1 <- lm(paste0(bio[i],"~",aaa,
                          "+age_blddraw+fast+caco+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"), 
                   data=tempdata)
    tempsum1 <- summary(tempmod1)
    tempres[i, "n"] <- dim(tempdata)[1]
    tempres[i, "beta"] <- (exp(tempsum1$coefficients[2,1])-1)*100
    tempres[i, "lci"] <- (exp(confint(tempmod1)[2,1])-1)*100
    tempres[i, "uci"] <- (exp(confint(tempmod1)[2,2])-1)*100
    tempres[i, "p"] <- tempsum1$coefficients[2,4]
    
    tempdata$quin <- as.factor(tempdata$quin)
    tempmod2 <- lm(paste0(bio[i],"~quin",
                          "+age_blddraw+fast+caco+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"), 
                   data=tempdata)
    tempsum2 <- summary(tempmod2)
    tempres[i, "b2"] <- (exp(tempsum2$coefficients[2,1])-1)*100
    tempres[i, "b2_lci"] <- (exp(confint(tempmod2)[2,1])-1)*100
    tempres[i, "b2_uci"] <- (exp(confint(tempmod2)[2,2])-1)*100
    tempres[i, "b3"] <- (exp(tempsum2$coefficients[3,1])-1)*100
    tempres[i, "b3_lci"] <- (exp(confint(tempmod2)[3,1])-1)*100
    tempres[i, "b3_uci"] <- (exp(confint(tempmod2)[3,2])-1)*100
    tempres[i, "b4"] <- (exp(tempsum2$coefficients[4,1])-1)*100
    tempres[i, "b4_lci"] <- (exp(confint(tempmod2)[4,1])-1)*100
    tempres[i, "b4_uci"] <- (exp(confint(tempmod2)[4,2])-1)*100
    tempres[i, "b5"] <- (exp(tempsum2$coefficients[5,1])-1)*100
    tempres[i, "b5_lci"] <- (exp(confint(tempmod2)[5,1])-1)*100
    tempres[i, "b5_uci"] <- (exp(confint(tempmod2)[5,2])-1)*100
    tempres[i, "b5_p"] <- tempsum2$coefficients[5,4]
    
    tempmod3 <- lm(paste0(bio[i],"~med",
                          "+age_blddraw+fast+caco+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"), 
                   data=tempdata)
    tempsum3 <- summary(tempmod3)
    tempres[i, "pmed"] <- tempsum3$coefficients[2,4]
  }
  tempres <-  tempres %>% 
    mutate(p_fdr=p.adjust(p, method="fdr", n=nrow(tempres)),
           p5_fdr=p.adjust(b5_p, method="fdr", n=nrow(tempres)),
           pmed_fdr=p.adjust(pmed, method="fdr", n=nrow(tempres)))
  results[[k]] <- tempres
}

results_all <- bind_rows(results)
View(results_all[results_all$p<0.05, ])
View(results_all[results_all$p_fdr<0.05, ])

save.image(file="/udd/nhfwa/phyto/202509/biomarker/biomarker.RData")
