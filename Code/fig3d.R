# only among those with both mgx and mbx
library(tidyverse)
library(ggplot2)

setwd("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/")
load("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/phyto_spe_v2.RData")
identical(colnames(species_adj), rownames(metadata)) # TRUE
species_adj <- data.frame(t(species_adj))
gdata::keep(bb, metadata, species_adj, sure=T)

species <- c("Streptococcus_parasanguinis", "Clostridium_symbiosum", 
            "Faecalibacterium_prausnitzii", "Blautia_luti", "Faecalibacillus_intestinalis")

spelab <- c("S. parasanguinis (FDR = 0.001)", "C. symbiosum (FDR = 0.04)",
            "F. prausnitzii (FDR = 0.23)", "B. luti (FDR = 0.04)", "F. intestinalis (FDR=0.04)")

LOG <- function(x) {
  y <- replace(x, x == 0, min(x[x>0]) / 2)
  return(log10(y))
}

pp0 <- list()
pp1 <- list()
for (i in 1:length(species)) {
  aa <- data.frame(x=metadata[, "bsit_avg_sd"],
                   y=species_adj[, paste0("s__", species[i])])
  colnames(aa) <- c("phyto", "spe")
  aa$logspe <- LOG(aa$spe)
  aa$spe2 <- ifelse(aa$spe==0, "Absent", "Present")
  
  pp0[[i]] <- ggplot(aes(y=spe2, x=phyto), data=aa) +
    geom_boxplot(fill="#F39B7F", width=0.3, 
                 outlier.fill = "#F39B7F33", outlier.shape = 21) +
    labs(title = spelab[i]) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(linewidth = 1),
          axis.title = element_blank(),
          axis.text.y = element_text(colour = "black", size=13),
          axis.text.x = element_blank(),
          # axis.text.x = element_text(colour = "black", angle=30, 
          #                            vjust=0.5, hjust=0.5, size=12),
          plot.title = element_text(colour = "black", size=14, 
                                    hjust = 0, face = "italic"))
  
  pp1[[i]] <- ggplot(aes(x=phyto, y=logspe), data=aa[aa$spe2=="Present",]) +
    geom_point(fill="#C04F15", shape=21, alpha=0.3) +
    geom_smooth(col="#C04F15", method="lm", se=F) +
    labs(x="b-Sitosterol",
         y="Log10 relative abundance\namong present") +
    theme_bw() +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(linewidth = 1),
          axis.title = element_text(colour = "black", size=13),
          axis.text = element_text(colour = "black", size=13),
          plot.margin = unit(c(0.1,0.5,0.1,0), "cm"))
}

pdf("/n/holylabs/LABS/dwang_lab/Users/flwang/phyto/2.analysis/0905/callout.pdf", 
    width = 7.2, height = 9, onefile = F) # Open a new pdf file
egg::ggarrange(pp0[[4]], pp0[[3]], 
               pp1[[4]], pp1[[3]], 
               
               pp0[[1]], pp0[[2]], 
               pp1[[1]], pp1[[2]],
               ncol = 2, nrow = 4,
               heights = c(1,4,1,4)) 
dev.off() # Close the file
