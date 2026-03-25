library(tidyverse)
load("/udd/nhfwa/phyto/202509/metabolomics/datapool.RData")
pool <- cbind(pool[, c(1:73, 544:566)], z)
gdata::keep(pool, f_278, sure=T)

##############################################
#       phyto-metabolite associations
##############################################
pool$hp <- ifelse(pool$cohort=="hp",1,0)
pool$n2 <- ifelse(pool$cohort=="n2",1,0)

pool$pmhc2 <- ifelse(pool$pmhc %in% c(2,5), 1, 0)
pool$pmhc3 <- ifelse(pool$pmhc==3, 1, 0)
pool$pmhc4 <- ifelse(pool$pmhc==4, 1, 0)
pool$pmhc9 <- ifelse(pool$pmhc==9, 1, 0)

phyto <- c("phytoster_avg", "stig_avg", "camp_avg", "bsit_avg")

results <- list()
for(k in 1:length(phyto)) {
  tempres <- data.frame(phyto=phyto[k],
                        met=f_278$met,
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
  for (i in 1:length(f_278$met)) {
    aaa <- phyto[k]
    tempdata <- pool
    
    tempdata$quin <- cut(tempdata[, aaa],
                         breaks = quantile(tempdata[, aaa], probs = seq(0, 1, 0.2), na.rm = TRUE),
                         include.lowest = TRUE,
                         labels = FALSE)
    tempmed <- tempdata %>% group_by(quin) %>% summarize(med=median(get(aaa)))
    tempdata <- merge(tempdata, tempmed, by="quin", all = T)
    
    tempdata[, aaa] <- tempdata[, aaa]
    tempmod1 <- lm(paste0(f_278$met[i],"~",aaa,
                          "+ageyr+fast+caco+endpoint+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+asp+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"),
                   data=tempdata)
    tempsum1 <- summary(tempmod1)
    tempres[i, "n"] <- dim(tempdata)[1]
    tempres[i, "beta"] <- tempsum1$coefficients[2,1]
    tempres[i, "lci"] <- confint(tempmod1)[2,1]
    tempres[i, "uci"] <- confint(tempmod1)[2,2]
    tempres[i, "p"] <- tempsum1$coefficients[2,4]
    
    tempdata$quin <- as.factor(tempdata$quin)
    tempmod2 <- lm(paste0(f_278$met[i],"~quin",
                          "+ageyr+fast+caco+endpoint+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+asp+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"),
                   data=tempdata)
    tempsum2 <- summary(tempmod2)
    tempres[i, "b2"] <- tempsum2$coefficients[2,1]
    tempres[i, "b2_lci"] <- confint(tempmod2)[2,1]
    tempres[i, "b2_uci"] <- confint(tempmod2)[2,2]
    tempres[i, "b3"] <- tempsum2$coefficients[3,1]
    tempres[i, "b3_lci"] <- confint(tempmod2)[3,1]
    tempres[i, "b3_uci"] <- confint(tempmod2)[3,2]
    tempres[i, "b4"] <- tempsum2$coefficients[4,1]
    tempres[i, "b4_lci"] <- confint(tempmod2)[4,1]
    tempres[i, "b4_uci"] <- confint(tempmod2)[4,2]
    tempres[i, "b5"] <- tempsum2$coefficients[5,1]
    tempres[i, "b5_lci"] <- confint(tempmod2)[5,1]
    tempres[i, "b5_uci"] <- confint(tempmod2)[5,2]
    tempres[i, "b5_p"] <- tempsum2$coefficients[5,4]
    
    tempmod3 <- lm(paste0(f_278$met[i],"~med",
                          "+ageyr+fast+caco+endpoint+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+asp+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"),
                   data=tempdata)
    tempsum3 <- summary(tempmod3)
    tempres[i, "pmed"] <- tempsum3$coefficients[2,4]
    
  }
  results[[k]] <- tempres %>%
    mutate(p_fdr=p.adjust(p, method="fdr", n=nrow(tempres)),
           p5_fdr=p.adjust(b5_p, method="fdr", n=nrow(tempres)),
           pmed_fdr=p.adjust(pmed, method="fdr", n=nrow(tempres)))
}

results_all <- bind_rows(results)
metname <- read_csv(file="/udd/nhfwa/phyto/202509/metabolomics/metname278_updated.csv")
results_all <- merge(metname[, c("met", "name")], results_all, by="met")

save.image(file="/udd/nhfwa/phyto/202509/metabolomics/phytoster_met.RData")
