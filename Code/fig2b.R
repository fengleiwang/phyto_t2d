library(tidyverse)
library(ggplot2)

load(file="/udd/nhfwa/phyto/202509/metabolomics/phytoster_metscores_v2.RData")
t2dscore <- results_score_all %>% filter(score=="db2score_std")
gdata::keep(t2dscore, sure=T)

#######################################
#           T2D score
#######################################
t2d <- reshape(t2dscore, direction='long', 
               varying=colnames(t2dscore)[8:19],
               timevar="quin",
               times=c('b2', 'b3', "b4", "b5"),
               v.names=c('beta', 'lci', "uci"),
               idvar='phyto') %>% 
  dplyr::select(c("phyto", "quin", "beta", "lci", "uci")) %>% 
  mutate(type=case_when(phyto=="phytoster_avg" ~ "Total phytosterol",
                        phyto=="bsit_avg" ~ "b-Sitosterol",
                        phyto=="camp_avg" ~ "Campesterol",
                        phyto=="stig_avg" ~ "Stigmasterol"),
         type=factor(type, 
                     levels=c("Total phytosterol", 
                              "b-Sitosterol", 
                              "Campesterol", 
                              "Stigmasterol")),
         quin=gsub("b", "", quin),
         quin=paste0("Q", quin))
rownames(t2d) <- NULL
t2d_q1 <- t2d[t2d$quin=="Q2",] %>% mutate(quin="Q1 (ref)",
                                          beta=0, lci=NA, uci=NA)
t2d <- rbind(t2d_q1, t2d) %>% 
  mutate(quin=factor(quin, 
                     levels=c("Q1 (ref)", "Q2", "Q3", "Q4", "Q5")))

phytocol <- c("#00A087", "#F39B7F", "#4DBBD5", "#E64B35") # paletteer_d("ggsci::nrc_npg")
names(phytocol) <- c("Total phytosterol", "b-Sitosterol", "Campesterol", "Stigmasterol")

p3 <- ggplot(data=t2d, aes(y=beta, x=quin, ymin=lci, ymax=uci, fill=type, color=type)) +
  geom_hline(yintercept = 0, linetype="dashed", linewidth = 1) +
  geom_errorbar(width=0.4, linewidth=1.4, position=position_dodge(width=0.7)) +
  geom_point(shape=23, size=5,
             position=position_dodge(width=0.7)) +
  scale_color_manual(values = phytocol) +
  scale_fill_manual(values = phytocol) +
  ggtitle("")+
  xlab("Quintiles of phytosterol intake") +
  scale_y_continuous(breaks=c(-0.3,-0.2,-0.1,0,0.1), limits=c(-0.3, 0.1)) +
  ylab("Standardized \nT2D metabolomic score") +
  theme_bw() +  # use a white background
  theme(panel.border = element_rect(linewidth = 2),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  theme(axis.ticks = element_line(colour = "black", linewidth = 1),
        axis.ticks.length = unit(.2, "cm"),
        plot.title = element_text(size = 20, hjust = 0, color="black"),
        axis.title = element_text(size = 16),
        axis.text.x = element_text(size = 16, vjust=-0.5, color="black"), 
        axis.text.y = element_text(size = 16, hjust=1, color="black"),
        legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 16))

pdf("/udd/nhfwa/phyto/202509/metabolomics/fig2b.pdf", 
    width = 12, height = 4, onefile = F) # Open a new pdf file
p3
dev.off() # Close the file
