library(tidyverse)

load("/udd/nhfwa/phyto/202509/metabolomics/phytoster_metscores_v1.RData")
gdata::keep(db2_metcoef, sure=T)

load("~/phyto/202509/metabolomics/met_t2d_results.RData")
load("/udd/nhfwa/phyto/202509/metabolomics/phytoster_met.RData")
gdata::keep(db2_metcoef, met_t2d, results_all, sure=T)
save(met_t2d, results_all, file="/udd/nhfwa/phyto/202509/metabolomics/phyto_met_t2d.Rdata")

met1 <- unique(results_all %>% filter(p_fdr<0.05) %>% pull(met)) # phyto-related metabolties
met2 <- met_t2d %>% filter(fdr_t2d<0.05) %>% pull(met) # t2d-related metabolties
met_t2d2 <- met_t2d %>% filter(met %in% intersect(met1, met2))
results_all2 <- results_all %>% filter(met %in% intersect(met1, met2))
results_all2 <- merge(results_all2, met_t2d2[, c("met", "beta_t2d")], by="met")
met1and2 <- unique(results_all2 %>% filter(p_fdr<0.05 & beta*beta_t2d<0) %>% pull(met))

met3 <- db2_metcoef %>% filter(nonzero>800) %>% pull(HMDB)
length(union(met1and2, met3))
met109 <- union(met1and2, met3)
# met109 <- union(intersect(met1, met2), met3)
# metXX <- Reduce(intersect, list(met1, met2, met3))

met_t2d_all <- met_t2d
met_t2d <- met_t2d %>% filter(met %in% met109)
db2_coef <- db2_metcoef %>% filter(nonzero>800)

results_phyto <- results_all %>% filter(met %in% met109) %>% 
  mutate(beta=ifelse(p_fdr<0.05, beta, NA))
results_phyto %>% group_by(phyto) %>% summarise(n=sum(!is.na(beta)))

results_all <- results_all %>%
  mutate(phyto=case_when(phyto=="phytoster_avg" ~ "Total phytosterol",
                         phyto=="bsit_avg" ~ "b-Sitosterol",
                         phyto=="camp_avg" ~ "Campesterol",
                         phyto=="stig_avg" ~ "Stigmasterol"),
         phyto=factor(phyto, levels=c("Total phytosterol", "b-Sitosterol",
                                      "Campesterol", "Stigmasterol")))
tableSx <- merge(results_all[, c("met", "name", "phyto", "beta", "p", "p_fdr")],
                 met_t2d_all[, c("met", "HR_t2d", "p_t2d", "fdr_t2d")],
                 by="met")
tableSx <- merge(tableSx, db2_metcoef[, c("HMDB", "nonzero", "coef")],
                 by.x="met", by.y="HMDB") %>% arrange(phyto, beta)
tableSx <- tableSx %>% mutate(
  p=case_when(p<0.001 ~ "<0.001",
              p>=0.001 & p<0.01 ~ format(round(p, 3), 3),
              TRUE ~ format(round(p, 2), 2)),
  p_fdr=case_when(p_fdr<0.001 ~ "<0.001",
                  p_fdr>=0.001 & p_fdr<0.01 ~ format(round(p_fdr, 3), 3),
                  TRUE ~ format(round(p_fdr, 2), 2)),
  p_t2d=case_when(p_t2d<0.001 ~ "<0.001",
                  p_t2d>=0.001 & p_t2d<0.01 ~ format(round(p_t2d, 3), 3),
                  TRUE ~ format(round(p_t2d, 2), 2)),
  fdr_t2d=case_when(fdr_t2d<0.001 ~ "<0.001",
                    fdr_t2d>=0.001 & fdr_t2d<0.01 ~ format(round(fdr_t2d, 3), 3),
                    TRUE ~ format(round(fdr_t2d, 2), 2))
)
write.csv(tableSx, "/udd/nhfwa/phyto/202509/metabolomics/tableSx.csv", na="", row.names = F)
gdata::keep(met_t2d, db2_coef, results_phyto, sure=T)

library(readr)
metname <- read_csv("/udd/nhfwa/phyto/202509/metabolomics/metname278_updated.csv")
results_phyto <- merge(results_phyto[,-2], metname[, c("met", "name", "group")])
phyto_met <- reshape(results_phyto[, c("name", "phyto", "beta")], 
                     idvar = "name", timevar = "phyto", direction = "wide")
phyto_met <- merge(phyto_met, metname[, c("name", "group")], by="name")
phyto_met <- phyto_met[, c(1,4,2,5,3,6)] %>% arrange(group, name)
colnames(phyto_met) <- c("name", "Total phytosterol", "b-Sitosterol", 
                         "Campesterol", "Stigmasterol", "group")
met_t2d_coef <- merge(met_t2d[, 1:3], 
                      db2_coef[, c("HMDB", "coef")],
                      by.x="met", by.y="HMDB",
                      all.x = T) 
met_t2d_coef <- merge(met_t2d_coef[,-2], metname[, c("met", "name", "group")], by="met") %>% 
  arrange(group, name)
identical(phyto_met$name, met_t2d_coef$name) # TRUE

ppdata <- cbind(phyto_met, met_t2d_coef[, 2:3])
ppdata$group <- ifelse(ppdata$beta_t2d>0, 0, 1)

library(ComplexHeatmap)
library(circlize)
library(gridBase)
library(RColorBrewer)
library(scales)
library(pals)
library(ggsci)

dat.q.r <- ppdata[, 1:5] %>% 
  column_to_rownames(var = "name")
dat.q.r.mat <- as.matrix(dat.q.r)

# phyto - met
summary(phyto_met)
phyto_met$`Total phytosterol`[phyto_met$`Total phytosterol`>0.2] <- 0.2
phyto_met$`b-Sitosterol`[phyto_met$`b-Sitosterol`>0.2] <- 0.2
phyto_met$`Stigmasterol`[phyto_met$`Stigmasterol`>0.2] <- 0.2
my_pal1 <- rev(brewer.pal(n=11,name="RdBu"))
breaklist1 <- seq(-0.2,0.2,by=0.001)
col_pal1 <- colorRampPalette(my_pal1)(length(breaklist1))
col_fun1 = colorRamp2(breaklist1, col_pal1)

# met - T2D
summary(ppdata$beta_t2d)
sum(ppdata$beta_t2d>0.6) # 1
sum(ppdata$beta_t2d<(-0.4)) # 1
ppdata$beta_t2d[ppdata$beta_t2d>0.6] <- 0.6
ppdata$beta_t2d[ppdata$beta_t2d<(-0.4)] <- (-0.4)
my_pal2 <- rev(brewer.pal(n=11, name="PiYG"))
breaklist2 <- seq(-0.4,0.6,by=0.001)

# log(0.6)/log(0.5) = 0.74, 60% red, 40% blue
col_pal2 <- rev(colorRampPalette(brewer.pal(n=11, name="PiYG"), bias=0.74)(length(breaklist2)))
col_fun2 = colorRamp2(breaklist2, col_pal2)

# metscore - coef
summary(ppdata$coef)
sum(ppdata$coef>0.2, na.rm=T) # 1
sum(ppdata$coef<(-0.2), na.rm=T) # 1
ppdata$coef[ppdata$coef>0.2] <- 0.2
ppdata$coef[ppdata$coef<(-0.2)] <- (-0.2)
my_pal3 <- rev(brewer.pal(n=11,name="PuOr"))
breaklist3 <- seq(-0.2,0.2,by=0.001)
col_pal3 <- colorRampPalette(my_pal3)(length(breaklist3))
col_fun3 = colorRamp2(breaklist3, col_pal3)

split_group <- as.character(ppdata$group)
gaps <- c(3,30)

# dat.q.r.mat[is.na(dat.q.r.mat)] <- 0

pdf("/udd/nhfwa/phyto/202509/metabolomics/fig2c.pdf",width = 9.6, height = 9.6)
circos.clear()
circos.par(gap.after = gaps, start.degree=240)
circos.heatmap.initialize(dat.q.r.mat, split = split_group,cluster = FALSE)
circos.heatmap(dat.q.r.mat,
               col = col_fun1,
               split = split,
               # show.sector.labels = TRUE,
               cluster = FALSE,
               # dend.side = "inside",
               rownames.side = "outside",
               rownames.cex = 0.8,
               track.height = 0.2,
               na.col = "grey93",
               bg.border="grey27",
               bg.lwd = 1,
               bg.lty = 1)
circos.track(track.index = get.current.track.index(),
             panel.fun = function(x, y) {
               if(CELL_META$sector.numeric.index == 2) { # position to put colnames (the last sector)
                 cn = rev(colnames(dat.q.r.mat)[1:4])
                 n = length(cn)
                 circos.text(
                   rep(CELL_META$cell.xlim[2], n) + convert_x(2, "mm"),
                   1:n-0.5, cn, cex = 0.8, adj = c(1, 0.5),
                   facing = "outside") 
               }}, bg.border = NA)
set_track_gap(mm_h(0.7))
circos.heatmap(ppdata$coef,
               col = col_fun3,
               cell.lty = 0,
               track.height=0.05,
               na.col = "grey93",
               bg.border="grey27",
               bg.lwd = 1,
               bg.lty = 1)
set_track_gap(mm_h(1.4))
circos.heatmap(ppdata$beta,
               col = col_fun2,
               track.height=0.05,
               na.col = "grey93",
               bg.border="grey27",
               bg.lwd = 1,
               bg.lty = 1)
dev.off()

pdf("/udd/nhfwa/phyto/202509/metabolomics/fig2c_lgd1.pdf",width = 3, height = 1.5)
draw(Legend(title = "Phytosterol-metabolite", 
            legend_width = unit(3.5, "cm"),
            title_gp = gpar(fontsize = 10, fontface = "plain"),
            title_position = "topcenter", direction = "horizontal", 
            col_fun = col_fun1, at = c(-0.2, 0, 0.2)))
dev.off()

pdf("/udd/nhfwa/phyto/202509/metabolomics/fig2c_lgd2.pdf",width = 3, height = 1.5)
draw(Legend(title = "Metabolite-T2D", 
            legend_width = unit(3.5, "cm"),
            title_gp = gpar(fontsize = 10, fontface = "plain"),
            title_position = "topcenter", direction = "horizontal", 
            col_fun = col_fun2, at = c(-0.4, 0, 0.6)))
dev.off()

pdf("/udd/nhfwa/phyto/202509/metabolomics/fig2c_lgd3.pdf",width = 3, height = 1.5)
draw(Legend(title = "T2D score weight", 
            legend_width = unit(3.5, "cm"),
            title_gp = gpar(fontsize = 10, fontface = "plain"),
            title_position = "topcenter", direction = "horizontal", 
            col_fun = col_fun3, at = c(-0.2, 0, 0.2)))
dev.off()
