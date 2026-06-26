
################

# Figure 1A
# TCGA Molecular Features and TP53 Status in High-Risk Endometrial Carcinoma

################

rm(list = ls())   # clear environment

library(ggplot2)
library(cowplot)
library(scales)
library(reshape2)
library(readODS)
library(ComplexHeatmap)
library(cluster)
library(patchwork)
library(dplyr)
library(readxl)
library(RColorBrewer)
library(circlize)

###################################

#### Prepare the metadata #########

###################################

endoseq.full = read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx", 
                          sheet = "S2A",
                          skip = 1) %>%
  as.data.frame()

#Reclassify TP53 as follows:
#TP53, wildtype, mutant and anything labeled with a nonsysnonymousSNV as nsSNV
endoseq.full$TP53_Classified <- endoseq.full$TP53_MutationStatus
endoseq.full$TP53_Classified[which(grepl("NonsynonymousSNV", 
                                         endoseq.full$TP53_MutationCategory))] <- "nsSNV"

#Order endoseq.full within groups by the muts/mb so that it appears ordered in the plots
endoseq.full<- endoseq.full[order(endoseq.full$`Muts/Mb`, decreasing = T),]

dim(endoseq.full)
#[1] 274 69

endoseq = endoseq.full

#Assign the molecular subtypes to numerical groups to order in the plots
endoseq <- endoseq %>%
  mutate(`Tree cluster` = case_when(`POLE_PATHOGENIC POLE EDM_POLE-score (Castillo-Leonetal)` == "TRUE" ~ "1",
                                           `MSI(Hypermutated)_MSISensor&MANTIS` == "TRUE" ~ "2",
                                           `Copy-numberLow`  == "TRUE" ~ "3",
                                           `Copy-numberHigh`  == "TRUE" ~ "4"))

table(endoseq$`Tree cluster`)
#1   2   3   4 
#14  46  62 152 

endoseq$`Tree cluster` <- factor(endoseq$`Tree cluster`,
                                 levels = c(1, 2, 3, 4))

# fix the order using factor levels so plotting doesn't reorder
endoseq = endoseq[order(endoseq$`Tree cluster`),]
endoseq$Sample = factor(as.factor(endoseq$Sample_ID), levels =endoseq$Sample_ID)

#########################################################333
# --- SUBSTITUTION
#
df.sub = melt( endoseq[,c("Sample","CA","CG","CT","TA","TC","TG")], c("Sample") )
colnames(df.sub) = c("Sample","Substitution","percent")
df.sub$percent = as.numeric(df.sub$percent)

p.substitution = ggplot(df.sub, aes(fill=Substitution, y=percent, x=Sample)) + 
  geom_bar(position="fill", stat="identity", width=1, show.legend=TRUE) +
  scale_fill_manual(values=c("#4275BD", "#8CC3E7", "#CCE3FF","#FFE78C","#F7965A","#DE3029")) +
  scale_y_continuous(labels = scales::percent,
                     breaks=c(0,0.2,0.4,0.6,0.8,1.0),
                     expand=c(0,0)) +
  theme(axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.title.x=element_blank(),
        axis.text.y=element_text(size=25,face="plain",color="black"),
        axis.title.y=element_text(size=33,face="plain",color="black"),
        axis.ticks.y=element_line(size=1.2),
        axis.ticks.length.y=unit(0.25,"cm"),
        legend.position = "bottom",
        legend.text = element_text(size = 20),
        legend.title = element_text(size = 20),
        legend.key = element_rect(color = "black"),
        axis.line.y=element_line(size=1.2,color="black"),
        plot.margin=unit(c(20,20,20,20),"pt")) +
  geom_vline(xintercept = c(14.5, 60.5, 122.5), linetype = "dashed", size = 0.8, color = "black") + 
  labs(y="Substitution\nFrequency")
p.substitution



########################################################
# --- MUTATIONS & CN CLUSTER
#
#Extract mutation clusters and rename to final name in plot
mutations = endoseq[,c("Sample", 
                       "MSI(Hypermutated)_MSISensor&MANTIS",
                       "POLE_PATHOGENIC POLE EDM_POLE-score (Castillo-Leonetal)",
                       "PTEN_Mutation_status",
                       "TP53_Classified",
                       "CellType")]

colnames(mutations) <- c("Sample",
                         "MSI",
                         "POLE EDM",
                         "PTEN",
                         "TP53",
                         "Histology")

#Clean up the POLE TRUE/FALSE/NA calls
mutations$`POLE EDM` <- ifelse(mutations$`POLE EDM` == "TRUE", "TRUE", "FALSE")

mutationMelt <- reshape2::melt(mutations, id.vars = "Sample")

#Stacked tiles where each line of metadata needs a new color scale defined
p.mutations = 
  ggplot() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "Histology") %>%
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_manual(values = c("Clearcell" = "#E6E6FA", "Endometrioid" = "#CC79A7", "Mixed" = "#009E73", "Serous" = "#56B4E9"),
                    name = "Histology",
                    guide = guide_legend(ncol = 2)) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "TP53") %>%
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_manual(values = c("MUTANT" = "#403369FF", "nsSNV" = "hotpink3", "WILDTYPE" = "white"),
                    name = "TP53",
                    guide = guide_legend(ncol = 2)) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "PTEN") %>%
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_manual(values = c("MUTANT" = "#403369FF", "WILDTYPE" = "white"),
                    name = "PTEN") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "POLE EDM") %>%
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_manual(values = c("TRUE" = "#403369FF", "FALSE" = "white"),
                    breaks = c("TRUE"),
                    name = "POLE EDM") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "MSI") %>%
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_manual(values = c("FALSE" = "white", "TRUE" = "forestgreen"),
                    labels = c("MSS", "MSI"),
                    name = "MSI") +
  ggnewscale::new_scale_fill() +
  theme_classic() +
  theme(axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.title.x=element_blank(),
        axis.ticks.y=element_blank(),
        axis.line = element_blank(),
        axis.title.y=element_text(size=33,face="plain",color="black"),
        axis.text.y=element_text(size=25,face="italic",color="black"),
        plot.margin=unit(c(0,0,20,0),"pt"),
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.key = element_rect(color = "black"),
        legend.text = element_text(size = 20),
        legend.title = element_text(size = 20)) +
  geom_vline(xintercept = c(14.5, 60.5, 122.5), linetype = "dashed", size = 0.8, color = "black") + #establish vertical breaks based on tree cluster size
  labs(y="Mutations\n")



p.mutations


# --- TUMOR MUTATIONAL BURDEN
#
df.tmb = endoseq[,c("Sample", "Tree cluster", "Muts/Mb")]
colnames(df.tmb) = c("Sample","Tree","Muts")
table(df.tmb$Tree)
#1   2   3   4 
#14  46  62 152 
#0  14  60  122 274 - cummulative breaks for tree cluster size

df.tmb$Tree = as.factor(df.tmb$Tree)
df.tmb$Muts = as.numeric(df.tmb$Muts)
tree.breaks = c(0, 14, 60, 122, 274) #cummulative breaks for tree cluster
p.tmb = ggplot( df.tmb, aes(x=Sample, y=Muts, color=Tree) ) +
  geom_point(show.legend=FALSE, size = 3) +
  scale_y_continuous(trans=log10_trans(),
                     breaks=c(1,5,50,500),
                     expand=c(0,0)) +
  scale_color_manual(values=c("blue","green","orange","red")) +
  theme(axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_text(size=33,face="plain",color="black"),
        axis.text.y=element_text(size=25,face="italic",color="black"),
        axis.ticks.y=element_line(size=1.2),
        axis.ticks.length.y=unit(0.25,"cm"),
        axis.line.y=element_line(size=1.2,color="black")) +
  geom_segment(aes(x = 14.5, xend = 14.5, y = 0, yend = 550), color = "black", size = 0.8, linetype = "dashed") +
  geom_segment(aes(x = 60.5, xend = 60.5, y = 0, yend = 550), color = "black", size = 0.8, linetype = "dashed") +
  geom_segment(aes(x = 122.5, xend = 122.5, y = 0, yend = 550), color = "black", size = 0.8, linetype = "dashed") +
  labs(y="Mutations per Mb\n(log)") + 
  #Annotate with tree cluster sizes
  annotate("text",x=1+14/2,  y=2,hjust=0.5,vjust=0,fontface="italic",label="n=14", size = 9) + 
  annotate("text",x=14+46/2, y=2,hjust=0.5,vjust=0,fontface="italic",label="n=46", size = 9) + 
  annotate("text",x=60+62/2,y=2,hjust=0.5,vjust=0,fontface="italic",label="n=62", size = 9) + 
  annotate("text",x=122+152/2,y=2,hjust=0.5,vjust=0,fontface="italic",label="n=152", size = 9) + 
  
  #1   2   3   4 
  #14  46  62 152 
  #0  14  60  122 274
  #cummulative rectangles to label each group
  annotate("rect",xmin=1,  xmax=14, ymin=680,ymax=2000,color="black",fill="#eeeeee") +
  annotate("rect",xmin=15, xmax=60,ymin=680,ymax=2000,color="black",fill="#eeeeee") +
  annotate("rect",xmin=61,xmax=122,ymin=680,ymax=2000,color="black",fill="#eeeeee") +
  annotate("rect",xmin=123,xmax=274,ymin=680,ymax=2000,color="black",fill="#eeeeee") +
  annotate("text",x=1+6.5,  y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=8.5,color="black",label="POLE") +
  annotate("text",x=15+22, y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=10,color="black",label="MSI") +
  annotate("text",x=61+31,y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=10,color="black",label="Copy-number low") +
  annotate("text",x=123+76,y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=10,color="black",label="Copy-number high") 


p.tmb

# x-axis alignment of multiple plots
ps = list(p.tmb, 
          p.substitution + guides(fill = "none"), 
          p.mutations)
plot_grid(plotlist=ps, ncol=1, align="v")

#Generate extra-wide figure layout
export::graph2png(x = plot_grid(plotlist=ps, ncol=1, align="v"),
                  file = "OutputFigures/Figure1A.png",
                  dpi = 350,
                  height = 23,
                  width = 25)

#Get legends to plot with image
#Space added in legend name to prevent the "s" from running into the legend boxes
legend.substitution <- GGally::grab_legend(p.substitution + 
                                             labs(fill = "Nucleotide Substitutions "))

legend.substitution

export::graph2png(x = legend.substitution,
                  file = "OutputFigures/Figure1A_SubstitutionLegend.png",
                  dpi = 350)
