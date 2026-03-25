library(tidyverse)

load(file="/udd/nhfwa/phyto/202509/biomarker/biomarker.RData")

#### figure 2a
fig2a <- results_all %>% mutate(type=case_when(phyto=="phytoster_avg" ~ "Total phytosterol",
                                               phyto=="bsit_avg" ~ "b-Sitosterol",
                                               phyto=="camp_avg" ~ "Campesterol",
                                               phyto=="stig_avg" ~ "Stigmasterol"),
                                group=case_when(bio=="adj_lna1c" ~ "HbA1c",
                                                bio=="adj_lnadipo" ~ "Adiponectin",
                                                bio=="adj_lnchol" ~ "Total cholesterol",
                                                bio=="adj_lncpep" ~ "C-peptide",
                                                bio=="adj_lncrp" ~ "CRP",
                                                bio=="adj_lnhdl" ~ "HDL-C",
                                                bio=="adj_lnldl" ~ "LDL-C",
                                                bio=="adj_lnleptin" ~ "Leptin",
                                                bio=="adj_lnratio" ~ "TAG/HDL-C ratio",
                                                bio=="adj_lntrig" ~ "TAG"),
                                bio_group=case_when(bio %in% c("adj_lncrp",
                                                               "adj_lnadipo",
                                                               "adj_lnleptin") ~ "Inflammation",
                                                    bio %in% c("adj_lnchol",
                                                               "adj_lnhdl",
                                                               "adj_lnldl",
                                                               bio=="adj_lntrig") ~ "Lipids",
                                                    TRUE ~ "Glycemia/Insulinemia")) %>% 
  group_by(type) %>% 
  mutate(fdr=p.adjust(p, method="fdr", n=length(p)))
View(fig2a[fig2a$fdr<0.05,])

fig2a$group <- factor(fig2a$group,
                      levels = rev(c("Adiponectin", "CRP", "Leptin",
                                     "C-peptide", "TAG/HDL-C ratio", "HbA1c", 
                                     "LDL-C", "Total cholesterol")))
fig2a$type <- factor(fig2a$type,
                     levels=rev(c("Total phytosterol", "b-Sitosterol", "Campesterol", "Stigmasterol")))

library(ggplot2)
library(ggpubr)
library(grid)

options(bitmapType='cairo')
# fig2a %>% mutate(grp = paste(group, type),
#                  x = 0) %>%
#   pivot_longer(c(x, beta), names_to = "Start_End", values_to = "x") %>%
#   ggplot(., aes(x = group , y = x, group = grp)) +
#   geom_line(arrow = arrow(length=unit(0.30,"cm"),
#                           ends="last", type = "closed"),
#             position = position_dodge(0.5)) +
#   coord_flip()

fig2a <- fig2a %>% arrange(group, type) %>% 
  mutate(grp=paste0(group, "_", type))
fig2a$grp <- factor(fig2a$grp, levels=fig2a$grp)

fig2a <- fig2a %>% 
  mutate(star=ifelse(fdr<0.05, "*", ""),
         xx=case_when(fdr<0.05 & beta>0 ~ uci+1.5,
                      fdr<0.05 & beta<0 ~ lci-1.6,
                      TRUE ~ beta))

phytocol <- c("#00A087", "#F39B7F", "#4DBBD5", "#E64B35") # paletteer_d("ggsci::nrc_npg")
names(phytocol) <- c("Total phytosterol", "b-Sitosterol", "Campesterol", "Stigmasterol")

p2a <- ggplot(fig2a, aes(x=beta, y=group, xmin=lci, xmax=uci, fill=type)) +
  geom_vline(xintercept=0, linetype="dashed", linewidth=1) +
  geom_hline(yintercept = 2.5, linewidth=0.8) +
  geom_hline(yintercept = 5.5, linewidth=0.8) +
  geom_col(width = 0.7, color="black", position = "dodge") +
  geom_errorbar(width=0.3, linewidth=1, position=position_dodge(width=0.7)) +
  geom_text(aes(x=xx, label = star), position = position_dodge(0.7), color="red", size=9) +
  labs(x="% Difference", y="") +
  scale_fill_manual(values=phytocol) +
  scale_x_continuous(limits=c(-15,10), breaks=c(-15,-10,-5,0,5,10)) +
  theme_bw() +  # use a white background
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5)) +
  theme(axis.ticks = element_line(size=1),
        axis.ticks.length = unit(.2, "cm"),
        axis.text.x = element_text(size = 18, color="black"), 
        axis.text.y = element_text(size = 16, hjust=1, color="black"),
        axis.title = element_text(size = 18, color="black"), 
        strip.text.x = element_text(size = 16, angle = 0),
        strip.background = element_blank(),
        legend.position = "none")

pdf("/udd/nhfwa/phyto/202509/biomarker/fig2a.pdf", 
    width = 6, height = 12, onefile = F) # Open a new pdf file
p2a
dev.off() # Close the file

fig2a$type <- factor(fig2a$type,
                     levels=c("Total phytosterol", "b-Sitosterol", "Campesterol", "Stigmasterol"))
p2a_lgd <- ggplot(fig2a, aes(x=beta, y=group, xmin=lci, xmax=uci, fill=type)) +
  geom_vline(xintercept=0, linetype="dashed", linewidth=1) +
  geom_hline(yintercept = 2.5, linewidth=1) +
  geom_hline(yintercept = 5.5, linewidth=1) +
  geom_col(width = 0.7, color="black", position = "dodge") +
  geom_errorbar(width=0.3, linewidth=1, position=position_dodge(width=0.7)) +
  geom_text(aes(x=xx, label = star), position = position_dodge(0.7), color="red", size=9) +
  labs(x="% Difference", y="") +
  scale_fill_manual(values=phytocol) +
  scale_x_continuous(limits=c(-15,10), breaks=c(-15,-10,-5,0,5,10)) +
  theme(strip.background = element_blank(),
        legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 16)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))
pdf("/udd/nhfwa/phyto/202509/biomarker/fig2a_legend.pdf",
    width = 4, height = 5, onefile = F) # Open a new pdf file
grid::grid.draw(ggpubr::get_legend(p2a_lgd))
dev.off() # Close the file
