
################

# Figure 2B
# CART Analysis in High-Risk Endometrial Carcinoma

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

#Read in metadata
endoseq.full <- read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx",
                          sheet = "S2A",
                          skip = 1) %>%
  as.data.frame()

#Get GRP# from the CART GRP Title
#Reclassify TP53 and BRCA1 as follows:
#BRCA1 as wildtype, mutant and pathogenic, 
#TP53, wildtype, mutant and anything labeled with a nonsysnonymousSNV as nsSNV
#Create a harmonized copy-number category column
#Then order by decreasing Muts/Mb to order the plot
endoseq.full <- endoseq.full %>%
  mutate(GRPFinalNum = as.numeric(gsub("GRP|\\_.*", "", CART_GRP)),
         BRCA1_Classified = ifelse(grepl("Pathogenic",
                                         BRCA1_CLNSIG),
                                   "PATHOGENIC",
                                   BRCA1_MutationStatus),
         TP53_Classified = ifelse(grepl("NonsynonymousSNV", TP53_MutationCategory),
                                  "nsSNV",
                                  TP53_MutationStatus),
         Cnv.Grp = ifelse(`Copy-numberHigh` == TRUE,
                          "High",
                          "Low")) %>%
  arrange(desc(`Muts/Mb`))

#final metadata
endoseq <- endoseq.full

#Enforce plotting order by GRP
endoseq$`Tree cluster` <- factor(as.factor(endoseq$GRPFinalNum), 
                                 levels = c(1,2,3,4,5,6))

endoseq = endoseq[order(endoseq$`Tree cluster`),]

#Set factors for sample to maintain plotting order
endoseq$Sample = factor(as.factor(endoseq$Sample_ID), levels =endoseq$Sample_ID)

#enforce factor for cnv.grp
endoseq$Cnv.Grp = factor(as.factor(endoseq$Cnv.Grp), levels = c("Low", "High"))

#########################################################333
# --- SUBSTITUTION
#
df.sub = melt( endoseq[,c("Sample","CA","CG","CT","TA","TC","TG")], c("Sample") )
colnames(df.sub) = c("Sample","Substitution","percent")
df.sub$percent = as.numeric(df.sub$percent)

#Stackekd barplot of percent substitution
p.substitution = ggplot(df.sub, aes(fill=Substitution, y=percent, x=Sample)) + 
  geom_bar(position="fill", stat="identity", width=1, show.legend=TRUE) +
  scale_fill_manual(values=c("#4275BD", "#8CC3E7", "#CCE3FF","#FFE78C","#F7965A","#DE3029")) +
  scale_y_continuous(labels = scales::percent,
                     breaks=c(0,0.2,0.4,0.6,0.8,1.0),
                     expand=c(0,0)) +
  theme(axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_text(size=33,face="plain",color="black"),
        axis.text.y=element_text(size=25,face="italic",color="black"),
        axis.ticks.y=element_line(size=1.2),
        axis.ticks.length.y=unit(0.25,"cm"),
        legend.position = "bottom",
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.key = element_rect(color = "black"),
        axis.line.y=element_line(size=1.2,color="black"),
        plot.margin=unit(c(20,20,20,20),"pt")) +
  geom_vline(xintercept = c(56.5, 98.5, 152.5, 176.5, 259.6), linetype = "dashed", size = 0.8, color = "black") + #xintercept to match vertical GRP break-up lines
  labs(y="Substitution\nFrequency")
p.substitution



#########################################################333
# --- MUTATIONS & CN CLUSTER
#

#Select mutation metadata columns & rename
mutations = endoseq[,c("Sample", 
                       "MSI(Hypermutated)_MSISensor&MANTIS",
                       "POLE_PATHOGENIC POLE EDM_POLE-score (Castillo-Leonetal)",
                       "PTEN_Mutation_status",
                       "TP53_Classified",
                       "BRCA1_Classified",
                       "ARID1A_MutationStatus",
                       "CTNNB1_Mutation_status",
                       "L1CAM_Mutation_status",
                       "Cnv.Grp", 
                       "HRD-sum",
                       "CellType")]
colnames(mutations) <- c("Sample",
                         "MSI",
                         "POLE EDM",
                         "PTEN",
                         "TP53",
                         "BRCA1",
                         "ARID1A",
                         "CTNNB1", 
                         "L1CAM",
                         "CN cluster",
                         "HRD-sum",
                         "Histology")
#Formatting for POLE mutations
mutations$`POLE EDM` <- ifelse(mutations$`POLE EDM` == "TRUE", "TRUE", "FALSE")

#Build the mutation plot
#Each tile is built per metadata from bottom to top
#Color scales are re-made for each tile plot
mutationMelt <- reshape2::melt(mutations, id.vars = "Sample")

p.mutations = 
  ggplot() +
  geom_tile(data = mutationMelt %>% #Histology Plot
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
              filter(variable == "HRD-sum") %>% #HRD Plot
              mutate(value = as.numeric(as.character(value))) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_gradient(low = "white", high = "black",
                      name = "HRD-sum") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "CN cluster") %>% #Copy Number plot
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_manual(values = c("Low" = "lightblue", "High" = "navy"),
                    name = "CN cluster") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "L1CAM") %>% #L1CAM mutation plot; sets legend for all mutation plots
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_manual(values = c("MUTANT" = "#403369FF", "WILDTYPE" = "white"),
                    name = "PTEN/ARID1A/\nCTNNB1/L1CAM") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "CTNNB1") %>% #CTNNB1 mutation plot
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample, 
                y = variable,
                fill = value),
            width = 1,
            show.legend = FALSE) +
  scale_fill_manual(values = c("MUTANT" = "#403369FF", "WILDTYPE" = "white")) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "ARID1A") %>% #ARID1A mutation plot
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1,
            show.legend = FALSE) +
  scale_fill_manual(values = c("MUTANT" = "#403369FF", "WILDTYPE" = "white")) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "BRCA1") %>% #BRCA1 mutation plot
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1) +
  scale_fill_manual(values = c("MUTANT" = "#403369FF", "PATHOGENIC" = "darkorange", "WILDTYPE" = "white"),
                    name = "BRCA1",
                    guide = guide_legend(ncol = 2)) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "TP53") %>% #TP53 mutation plot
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
              filter(variable == "PTEN") %>% #PTEN mutation plot
              mutate(value = as.factor(value)) %>%
              droplevels,
            aes(x = Sample,
                y = variable,
                fill = value),
            width = 1,
            show.legend = FALSE) +
  scale_fill_manual(values = c("MUTANT" = "#403369FF", "WILDTYPE" = "white")) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = mutationMelt %>%
              filter(variable == "POLE EDM") %>% #POLE EDM mutation plot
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
              filter(variable == "MSI") %>% #MSI Mutation Plot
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
  theme_classic() + #build out the rest of the plot settings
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
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.key = element_rect(color = "black")) +
  geom_vline(xintercept = c(56.5, 98.5, 152.5, 176.5, 259.5), linetype = "dashed", size = 0.8, color = "black") + #vertical GRP lines
  labs(y="Mutations\n")



p.mutations



# --- TUMOR MUTATIONAL BURDEN
#
df.tmb = endoseq[,c("Sample", "Tree cluster", "Muts/Mb")]
colnames(df.tmb) = c("Sample","Tree","Muts")
table(df.tmb$Tree)
#1  2  3  4  5  6 
#56 42 54 24 83 15 


df.tmb$Tree = as.factor(df.tmb$Tree)
df.tmb$Muts = as.numeric(df.tmb$Muts)
tree.breaks = c(0, 56, 98, 152, 176, 259, 274) #Set cummulative breaks for the CART groups
p.tmb = ggplot( df.tmb, aes(x=Sample, y=Muts, color=Tree) ) +
  geom_point(show.legend=FALSE) +
  scale_y_continuous(trans=log10_trans(),
                     breaks=c(1,5,50,500),
                     expand=c(0,0)) +
  scale_color_manual(values=c("red","black","green","purple","orange","blue")) +
  theme(axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.title.x=element_blank(),
        axis.title.y=element_text(size=33,face="plain",color="black"),
        axis.text.y=element_text(size=25,face="italic",color="black"),
        axis.ticks.y=element_line(size=1.2),
        axis.ticks.length.y=unit(0.25,"cm"),
        axis.line.y=element_line(size=1.2,color="black")) +
  #Set segments for each CART group
  geom_segment(aes(x = 56.5, xend = 56.5, y = 0, yend = 550), color = "black", size = 0.8, linetype = "dashed") +
  geom_segment(aes(x = 98.5, xend = 98.5, y = 0, yend = 550), color = "black", size = 0.8, linetype = "dashed") +
  geom_segment(aes(x = 152.5, xend = 152.5, y = 0, yend = 550), color = "black", size = 0.8, linetype = "dashed") +
  geom_segment(aes(x = 176.5, xend = 176.5, y = 0, yend = 550), color = "black", size = 0.8, linetype = "dashed") + 
  geom_segment(aes(x = 259.5, xend = 259.5, y = 0, yend = 550), color = "black", size = 0.8, linetype = "dashed") + 
  labs(y="Mutations per Mb\n(log)") + 
  
  #Annotate the CART GRP name and group size for each segment
  annotate("text",x=1+28,  y=2,hjust=0.5,vjust=0,fontface="italic",label="n=56", size = 9) +
  annotate("text",x=1+28,  y=525,hjust=0.5,vjust=0,fontface="bold",label="Grp1", size = 7, color = "red") +
  annotate("text",x=57+21, y=2,hjust=0.5,vjust=0,fontface="italic",label="n=42", size = 9) + 
  annotate("text",x=57+21,  y=525,hjust=0.5,vjust=0,fontface="bold",label="Grp2", size = 7, color = "black") +
  annotate("text",x=99+27,y=2,hjust=0.5,vjust=0,fontface="italic",label="n=54", size = 9) + 
  annotate("text",x=99+27,y=525,hjust=0.5,vjust=0,fontface="bold",label="Grp3", size = 7, color = "green") +
  annotate("text",x=153+12,y=2,hjust=0.5,vjust=0,fontface="italic",label="n=24", size = 9) + 
  annotate("text",x=153+12,y=525,hjust=0.5,vjust=0,fontface="bold",label="Grp4", size = 7, color = "purple") + 
  annotate("text",x=177+37,y=2,hjust=0.5,vjust=0,fontface="italic",label="n=83", size = 9) + 
  annotate("text",x=177+37,y=525,hjust=0.5,vjust=0,fontface="bold",label="Grp5", size = 7, color = "orange") + 
  annotate("text",x=260+8, y=2,hjust=0.5,vjust=0,fontface="italic",label="n=15", size = 9) + 
  annotate("text",x=260+8,  y=525,hjust=0.5,vjust=0,fontface="bold",label="Grp6", size = 7, color = "blue") +
  
  #Annotate title rectangles for each segment- spans the width of samples in the CART group
  annotate("rect",xmin=2,  xmax=56, ymin=690,ymax=2000,color="black",fill="red") +
  annotate("rect",xmin=57, xmax=98,ymin=690,ymax=2000,color="black",fill="black") +
  annotate("rect",xmin=99,xmax=152,ymin=690,ymax=2000,color="black",fill="green") +
  annotate("rect",xmin=153,xmax=176,ymin=690,ymax=2000,color="black",fill="purple") +
  annotate("rect",xmin=177,xmax=259,ymin=690,ymax=2000,color="black",fill="orange") +
  annotate("rect",xmin=260,xmax=274,ymin=690,ymax=2000,color="black",fill="blue") +
  annotate("text",x=1+28,  y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=7,color="white",label="SBS6 < 0.1") +
  annotate("text",x=57+21, y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=7,color="white",label="SBS6 ≥ 0.1") +
  annotate("text",x=99+27,y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=7,color="black",label="Age ≥ 70") +
  annotate("text",x=153+11.5,y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=7,color="white",label="CNV High") + 
  annotate("text",x=177+40,y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=7,color="white",label="CNV Low or Med") +
  annotate("text",x=260+7, y=1200,hjust=0.5,vjust=0.5,fontface="bold",size=5,color="white",label="SBS10a\n≥ 0.1") +
  
  #Add the stage split as an annotation
  annotate("rect",xmin=2, xmax=98, ymin=2300,ymax=7000,color="black",fill="#eeeeee") +
  annotate("rect",xmin=99,xmax=274,ymin=2300,ymax=7000,color="black",fill="#eeeeee") +
  annotate("text",x=1+47,  y=4300,hjust=0.5,vjust=0.5,fontface="bold",size=8,color="black",label="Stage III") +
  annotate("text",x=99+87,y=4300,hjust=0.5,vjust=0.5,fontface="bold",size=8,color="black",label="Stage I or II")

p.tmb

# x-axis alignment of multiple plots
ps = list(p.tmb, 
          p.substitution + guides(fill = "none"), 
          p.mutations)
plot_grid(plotlist=ps, ncol=1, align="v")

#Write out the high-resolution image
export::graph2png(x = plot_grid(plotlist=ps, ncol=1, align="v"),
                  file = "OutputFigures/Figure2B.png",
                  dpi = 350,
                  height = 23,
                  width = 25)

#Get legends to plot with image
#Space added to prevent "s" with running over the boxes
legend.substitution <- GGally::grab_legend(p.substitution + 
                                             labs(fill = "Nucleotide Substitutions "))

legend.substitution

export::graph2png(x = legend.substitution,
                  file = "OutputFigures/Figure2B_SubstitutionLegend.png",
                  dpi = 350)

legend.mutation <- GGally::grab_legend(p.mutations)
legend.mutation

export::graph2png(x = legend.mutation,
                  file = "OutputFigures/Figure2B_MutationLegend.png",
                  dpi = 350,
                  width = 40)

## Check

all.equal(levels(df.tmb$Sample), levels(df.sub$Sample))
all.equal(levels(df.sub$Sample), levels(mutationMelt$Sample))

