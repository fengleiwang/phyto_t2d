library(tidyverse)

load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/1.preprocess/pool_dt_ec_2stdy_1203.RData")
aa <- enzy_stratified %>% filter(enzy=="EC1.3.99.4") %>%
  mutate(species=gsub("s__", "", species),
         SGB=gsub("t__", "", SGB))

# stratified by species
bb <- aa[, c(2, 4:1510)] %>% group_by(species) %>% summarise_all(sum)
setequal(colnames(bb)[2:1508], metadata$UID)

bbsum <- data.frame(UID=colnames(bb[, -1]),
                    sum=colSums(bb[, -1]))
bbsum <- bbsum %>% filter(sum>0)
bb <- bb[, c("species", bbsum$UID)]
identical(colnames(bb[, 2:ncol(bb)]), bbsum$UID) # TRUE

for (i in 2:ncol(bb)){
  bb[, i] <- bb[, i]/bbsum$sum[i-1]
}
summary(colSums(bb[, -1]))
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 1       1       1       1       1       1 

bb_long <- bb %>%
  pivot_longer(
    cols = bbsum$UID, 
    names_to = c("UID"),  
    values_to = "por"   
  )

cc <- bb_long %>% group_by(species) %>% summarise(mean=mean(por)) %>% arrange(desc(mean))
dd <- bb %>% filter(species %in% cc$species[1:5])
dd[6, "species"] <- "Other"
for (i in 2:ncol(dd)){
  dd[6, i] <- 1-sum(dd[-6, i])
}
summary(colSums(dd[, -1]))
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 1       1       1       1       1       1 
dd_long <- dd %>%
  pivot_longer(
    cols = bbsum$UID, 
    names_to = c("UID"),  
    values_to = "por"   
  )

metadata_dd <- metadata %>% filter(UID %in% bbsum$UID)
metadata_dd <- merge(metadata_dd, bb_long[bb_long$species=="Faecalibacterium_prausnitzii", ], by="UID")
metadata_dd <- metadata_dd %>% arrange(study, desc(por))

dd_long <- dd_long %>% mutate(species=gsub("_", " ", species))
specol <- c("#00A087", "#3C5488", "#4DBBD5",
            "#F39B7F", "#E64B35", "grey")
names(specol) <- unique(dd_long$species)

library(ggplot2)
pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0416/check_ec_spe.pdf", 
    width = 6, height = 6, onefile = T) # Open a new pdf file
dd_long %>% mutate(UID=factor(UID, levels=metadata_dd$UID)) %>% 
  ggplot(aes(x=UID, y=por*100)) +
  geom_bar(aes(fill=species), stat = "identity", position="stack") +
  scale_fill_manual(values=specol) +
  labs(x="",
       y="Relative abundance (%)",
       fill="") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.line = element_blank(),
        axis.title = element_text(colour = "black", size=20),
        axis.text = element_text(colour = "black", size=20),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.text = element_text(colour = "black", size=12, face = "italic"),
        legend.position = "top") +
  guides(fill = guide_legend(nrow = 3))
dev.off() # Close the file
