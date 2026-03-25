library(tidyverse)
library(survival)

##############################################
#           T2D signature
##############################################
db2path <- dir(path="/udd/nhfwa/phyto/202509/metabolomics/score_t2d/", pattern = ".RData")
load(paste0("/udd/nhfwa/phyto/202509/metabolomics/score_t2d/", db2path[1]))

db2score <- bind_rows(score)
db2_metcoef <- met_coef_db2
cindex <- record_db2[!is.na(record_db2$NoMetabs),]

for (i in 2:5) {
  load(paste0("/udd/nhfwa/phyto/202509/metabolomics/score_t2d/", db2path[i]))
  temp <- bind_rows(score)
  db2score <- rbind(db2score, temp)
  db2_metcoef <- cbind(db2_metcoef, met_coef_db2[, 2:201])
  cindex <- rbind(cindex, record_db2[!is.na(record_db2$NoMetabs),])
  gdata::keep(all, db2score, db2_metcoef, cindex, db2path, sure=T)
}
colnames(db2score)[2] <- "db2score"
mean(cindex$Cindex) # 0.7936

sum(rowSums(db2_metcoef[, 2:1001]!=0)==1000) # 27
sum(rowSums(db2_metcoef[, 2:1001]!=0)>950) # 35
sum(rowSums(db2_metcoef[, 2:1001]!=0)>900) # 40
sum(rowSums(db2_metcoef[, 2:1001]!=0)>800) # 49

db2_metcoef[db2_metcoef==0] <- NA
db2_metcoef$nonzero <- rowSums(!is.na(db2_metcoef[, 2:1001]))
db2_metcoef$coef <- rowMeans(db2_metcoef[, 2:1001], na.rm = T)
write.csv(db2_metcoef[, c("HMDB", "coef")], 
          file="/udd/nhfwa/phyto/202509/metabolomics/score_t2d_coef.csv", row.names = F)
record_db2 <- cindex
all_t2d <- merge(all, db2score, by="newid")

gdata::keep(all_t2d, db2_metcoef, record_db2, sure=T)

save.image("/udd/nhfwa/phyto/202509/metabolomics/phytoster_metscores_v1.RData")

##############################################
#         check the signature
##############################################
colSums(is.na(all_t2d[, c("white", "fast", "mv", "hbpbase", "cholbase", 
                          "pmhc", "smk2", "smk3", "ahei_avg", "aheiv2_avg",
                          "alc2", "alc3", "alc4", "bmigp2", "bmigp3", "bmigp4",
                          "act2", "act3", "act4", "act5", "dbfh", "cvdfh", 
                          "calorn_avg", "ahei_noal", "caco", "cohort", "endpoint", "ageyr")]))

all_t2d$pmhc2 <- ifelse(all_t2d$pmhc %in% c(2,5), 1, 0)
all_t2d$pmhc3 <- ifelse(all_t2d$pmhc==3, 1, 0)
all_t2d$pmhc4 <- ifelse(all_t2d$pmhc==4, 1, 0)
all_t2d$pmhc9 <- ifelse(all_t2d$pmhc==9, 1, 0)
all_t2d$db2score_std <- scale(all_t2d$db2score)
all_t2d$ahei_noal[is.na(all_t2d$ahei_noal)] <- median(all_t2d$ahei_noal, na.rm=T)
all_t2d$fast[all_t2d$fast==""] <- "fasting >= 8 hrs"
all_t2d$fast <- ifelse(all_t2d$fast=="fasting >= 8 hrs", 1, 0)

summary(coxph(Surv(tdb2, db2case) ~  db2score_std + ageyr + white + fast + mv + 
                hbpbase + cholbase + pmhc2 + pmhc3 + pmhc4 + smk2 + smk3 + 
                alc2 + alc3 + alc4 + bmigp2 + bmigp3 + bmigp4 + 
                act2 + act3 + act4 + act5 + dbfh +
                calorn_avg + ahei_avg + 
                strata(caco, cohort, endpoint), # no need to include pmhc9 (hp)
              data = all_t2d))
# HR per 1 SD: 2.32 (2.14, 2.51), 828 events

# write.csv(all_t2d[, c("tdb2", "db2case", "db2score_std", "db2score", "ageyr", "white", 
#                    "fast", "mv", "hbpbase", "cholbase", "pmhc2", "pmhc3", "pmhc4", 
#                    "smk2", "smk3", "alc2", "alc3", "alc4", "bmigp2", "bmigp3", "bmigp4",
#                    "act2", "act3", "act4", "act5", "dbfh", 
#                    "calorn_avg", "ahei_avg", "caco", "cohort", "endpoint" )],
#           "/udd/nhfwa/phyto/202509/metabolomics/score_t2d_spline.csv", na="", row.names = F)

##############################################
#       phyto-met score associations
##############################################
phyto <- c("phytoster_avg", "stig_avg", "camp_avg", "bsit_avg")
all_t2d$n2 <- ifelse(all_t2d$cohort=="n2",1,0)

results_score <- list()
metscore <- c("db2score_std")

for(k in 1:length(phyto)) {
  tempres <- data.frame(phyto=phyto[k],
                        score=metscore,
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
  for (i in 1) {
    aaa <- phyto[k]
    tempdata <- all_t2d
    
    tempdata$quin <- cut(tempdata[, aaa],
                         breaks = quantile(tempdata[, aaa], probs = seq(0, 1, 0.2), na.rm = TRUE),
                         include.lowest = TRUE,
                         labels = FALSE)
    tempmed <- tempdata %>% group_by(quin) %>% summarize(med=median(get(aaa)))
    tempdata <- merge(tempdata, tempmed, by="quin", all = T)
    
    tempmod1 <- lm(paste0(metscore[i],"~",aaa,
                          "+ageyr+fast+caco+endpoint+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"),
                   data=tempdata)
    tempsum1 <- summary(tempmod1)
    tempres[i, "n"] <- dim(tempdata)[1]
    tempres[i, "beta"] <- tempsum1$coefficients[2,1]
    tempres[i, "lci"] <- confint(tempmod1)[2,1]
    tempres[i, "uci"] <- confint(tempmod1)[2,2]
    tempres[i, "p"] <- tempsum1$coefficients[2,4]
    
    tempdata$quin <- as.factor(tempdata$quin)
    tempmod2 <- lm(paste0(metscore[i],"~quin",
                          "+ageyr+fast+caco+endpoint+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"),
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
    
    tempmod3 <- lm(paste0(metscore[i],"~med",
                          "+ageyr+fast+caco+endpoint+n2+white+pmhc2+pmhc3+pmhc4+pmhc9+
                          hbpbase+cholbase+bmigp2+bmigp3+bmigp4+alc2+alc3+alc4+act2+act3+act4+act5+
                          mv+smk2+smk3+calorn_avg+gln_avg+psn_avg+transn_avg"),
                   data=tempdata)
    tempsum3 <- summary(tempmod3)
    tempres[i, "pmed"] <- tempsum3$coefficients[2,4]
  }
  results_score[[k]] <- tempres
}

results_score_all <- bind_rows(results_score)
save.image(file="/udd/nhfwa/phyto/202509/metabolomics/phytoster_metscores_v2.RData")
