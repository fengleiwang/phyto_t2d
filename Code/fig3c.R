library(tidyverse)
library(ggplot2)
library(scales)
library(ComplexHeatmap)
library(circlize)

load(file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spe_v1.RData")
spe <- unique(speresults_sd %>% filter(qval.fdr<0.25) %>% pull(feature))

heatplot <- speresults_sd %>% filter(feature %in% spe) %>% 
  mutate(exposure=case_when(exposure=="phytoster_avg_sd" ~ "Total phytosterol",
                            exposure=="bsit_avg_sd" ~ "b-Sitosterol",
                            exposure=="camp_avg_sd" ~ "Campesterol",
                            exposure=="stig_avg_sd" ~ "Stigmasterol"),
         exposure=factor(exposure, levels=c("Total phytosterol", "b-Sitosterol",
                                            "Campesterol", "Stigmasterol")))

sum(heatplot$coef>1.5) # 3
sum(heatplot$coef<(-1.5)) # 1
heatplot$coef[heatplot$coef>1.5] <- 1.5
heatplot$coef[heatplot$coef<(-1.5)] <- (-1.5)

col_fun = colorRamp2(c(-1.5, 0, 1.5), c("#0571b0", "white", "#ca0020"))

colnames(taxa)[8] <- "feature"
taxa$feature <- gsub("s__", "", taxa$feature)
heatplot <- merge(taxa[, c("feature", "X2", "X6", "taxonomy")], heatplot, by="feature", all.y=T)
heatplot$X2 <- gsub("p__", "", heatplot$X2)
heatplot$X6 <- gsub("g__", "", heatplot$X6)
heatplot <- heatplot %>% arrange(exposure)

hh <- reshape(heatplot[, c("feature", "exposure", "coef")], 
              idvar = "feature", timevar = "exposure", direction = "wide")
rownames(hh) <- gsub("_", " ", hh$feature)
hh <- hh[,-1]
colnames(hh) <- gsub("coef.", "", colnames(hh))

hhp <- reshape(heatplot[, c("feature", "exposure", "qval.fdr")], 
               idvar = "feature", timevar = "exposure", direction = "wide")
rownames(hhp) <- gsub("_", " ", hhp$feature)
hhp <- hhp[,-1]
colnames(hhp) <- gsub("qval.fdr.", "", colnames(hhp))

spe_phylum <- heatplot[heatplot$exposure=="Total phytosterol", c("feature", 'X2')] %>%
  mutate(feature=gsub("_", " ", feature),
         feature=factor(feature, levels=rownames(hh))) %>% arrange(feature)
identical(rownames(hh), as.character(spe_phylum$feature)) # TRUE

spe_gp = columnAnnotation(phylum = spe_phylum$X2,
                       show_annotation_name = F,
                       col = list(phylum = c("Actinobacteria" = "#1BAD4C",
                                             "Bacteroidetes" = "#F03B20",
                                             "Candidatus_Melainabacteria" = "#7E6148",
                                             "Firmicutes" = "#282274",
                                             "Proteobacteria" = "#A7AC36")),
                       annotation_legend_param = list(phylum = list(
                         title = "Phylum",
                         title_gp = gpar(col = "black", fontsize = 16),
                         labels_gp = gpar(col = "black", fontsize = 16),
                         title_position = "topleft"
                       )))
hh <- t(hh)
hhp <- t(hhp)

heat1 <- Heatmap(as.matrix(hh), 
                 col = col_fun,
                 # row_dend_side = "right",
                 column_dend_height = unit(3, "cm"),
                 column_dend_gp = gpar(lwd=2),
                 column_names_gp = gpar(fontface = "italic", fontsize = 16),
                 column_names_max_height = unit(25, "cm"), 
                 row_labels = c(
                   "Total phytosterol", "b-Sitosterol", "Campesterol", "Stigmasterol"),
                 row_names_side = "right",
                 row_names_gp = gpar(fontsize = 16),
                 row_names_rot = -30,
                 row_title = NULL,
                 row_gap = unit(3, "mm"),
                 border = TRUE,
                 border_gp = gpar(col = "black", lwd = 2),
                 cluster_rows = FALSE,
                 cell_fun = function(j, i, x, y, w, h, fill){
                   if(hhp[i, j] < 0.25) {
                     grid.text("*", x, y, vjust = 0.8,
                               gp = gpar(fontsize = 21))
                   }},
                 show_heatmap_legend = F)

lgd1 = Legend(title = "Phytosterol-species\n association", 
              col_fun = col_fun,
              at=c(-1.5,0,1.5),
              labels = c("-1.5", "0", "1.5"),
              legend_height = unit(2, "cm"),
              legend_width = unit(4, "cm"),
              grid_height = unit(0.7, "cm"),
              title_gp = gpar(col = "black", fontsize = 16),
              labels_gp = gpar(col = "black", fontsize = 16),
              direction = "horizontal", 
              title_position = "topcenter")

gdata::keep(spe_gp, heat1, lgd1, spe_phylum, spe, sure=T)

load(file="/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/spe_bio.RData")

t2dscore <- score_t2d_results %>% filter(feature %in% spe)
sum(t2dscore$coef>0.6) # 0
sum(t2dscore$coef<(-0.6)) # 4
# t2dscore$coef[t2dscore$coef>0.1] <- 0.1
t2dscore$coef[t2dscore$coef<(-0.6)] <- (-0.6)

col_fun = colorRamp2(c(-0.6, 0, 0.6), c("#4dac26", "white", "#d01c8b"))

t2dscore$lab <- gsub("_", " ", t2dscore$feature)
t2dscore$lab <- factor(t2dscore$lab, levels=spe_phylum$feature)
t2dscore <- t2dscore %>% arrange(lab)

hh <- data.frame(t2dscore[, c("coef")])
colnames(hh) <- "score"
rownames(hh) <- t2dscore$lab

hhp <- data.frame(t2dscore[, c("qval.fdr")])
colnames(hhp) <- "score"
rownames(hhp) <- t2dscore$lab

hh <- t(hh)
hhp <- t(hhp)
heat2 <- Heatmap(as.matrix(hh), 
                 col = col_fun,
                 cluster_rows = FALSE,
                 column_names_gp = gpar(fontface = "italic", fontsize = 16),
                 column_names_max_height = unit(25, "cm"), 
                 row_labels = c(
                   "T2D metabolomic score"),
                 row_names_side = "right",
                 row_names_gp = gpar(fontsize = 16),
                 row_names_rot = -30,
                 row_title = NULL,
                 row_gap = unit(3, "mm"),
                 border = TRUE,
                 border_gp = gpar(col = "black", lwd = 2),
                 cluster_columns = FALSE,
                 cell_fun = function(j, i, x, y, w, h, fill){
                   if(hhp[i, j] < 0.25) {
                     grid.text("*", x, y, vjust = 0.8,
                               gp = gpar(fontsize = 21))
                   }},
                 show_heatmap_legend = F,
                 bottom_annotation = spe_gp)

lgd2 = Legend(title = "Species-T2D metabolomic\nscore association", 
              col_fun = col_fun,
              at=c(-0.6,0,0.6),
              labels = c("-0.6", "0", "0.6"),
              legend_height = unit(2, "cm"),
              legend_width = unit(4, "cm"),
              grid_height = unit(0.7, "cm"),
              title_gp = gpar(col = "black", fontsize = 16),
              labels_gp = gpar(col = "black", fontsize = 16),
              direction = "horizontal", 
              title_position = "topcenter")

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spe_bio.pdf", 
    width = 22, height = 8.1, onefile = F) # Open a new pdf file
draw(heat1 %v% heat2, heatmap_legend_list = list(lgd1,lgd2),
     padding = unit(c(5, 5, 10, 25), "mm"))
dev.off() # Close the file
