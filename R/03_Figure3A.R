################

# Figure 3A
# Copy-Number Variation (CNV) Signatures in High-Risk Endometrial Carcinoma

################

rm(list = ls())   # clear environment

library(gplots)
library(cluster)
library(circlize)
library(RColorBrewer)
library(readxl)
library(ComplexHeatmap)
library(cluster)
library(dplyr)
library(readr)


# --- READ ANNOTATIONS AND DESCRIPTIVE ANALYSIS ---

variantAnalysis <- read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx",
                              sheet = "S2A",
                              skip = 1) %>%
  as.data.frame()

variantAnalysis <- variantAnalysis[order(variantAnalysis$Sample_ID),]

variantAnalysis <- variantAnalysis[order(variantAnalysis$`CNClustering(6)`, decreasing = F),]

variantAnalysis$CARTGroups_Final <- as.numeric(gsub("GRP|\\_.*",
                                                     "",
                                                     variantAnalysis$CART_GRP))

# --- PREP THE METADATA FOR PLOTTING ---

#Model % CN change 

variantAnalysis$`% CN change` <- paste0(round(variantAnalysis$CNV_Change * 100, 1), "%")

rownames(variantAnalysis) <- variantAnalysis$Sample_ID


# --- READ RAW CLUSTERING FROM cnvChromo.pl ---
cnRaw_w <- read.table("SupplementalData/CNcluster.b1.b2.b3.b4.csv",
                      sep = ",",
                      row.names = 1,
                      header = TRUE)

#Subset to the final n274 analysis samples
dim(cnRaw_w)
#[1] 285 316
cnRaw_w <- cnRaw_w[variantAnalysis$Sample_ID,]

endoseq.samples = rownames(cnRaw_w)

# Histology metadata
endoseq.CellType = variantAnalysis[endoseq.samples,
                                   which(colnames(variantAnalysis) == "CellType")]
names(endoseq.CellType) = endoseq.samples

# % CN change
endoseq.CNchange = variantAnalysis[endoseq.samples,
                                   which(colnames(variantAnalysis) == "% CN change")]
endoseq.CNchange = parse_number(endoseq.CNchange)/100
names(endoseq.CNchange) = endoseq.samples

# TMB Total Mutations
endoseq.TMB.total = variantAnalysis[endoseq.samples,
                                    which(colnames(variantAnalysis) == "Muts/Mb")]
endoseq.TMB.total = as.numeric(endoseq.TMB.total)
names(endoseq.TMB.total) = endoseq.samples

# TMB NonSilent Mutations
endoseq.TMB.nonsilent = variantAnalysis[endoseq.samples,
                                        which(colnames(variantAnalysis) == "NonSilent/Mb")]
endoseq.TMB.nonsilent = as.numeric(endoseq.TMB.nonsilent)
names(endoseq.TMB.nonsilent) = endoseq.samples

#CART Groups
endoseq.CART = variantAnalysis[endoseq.samples,
                               which(colnames(variantAnalysis) == "CARTGroups_Final")]
endoseq.CART = factor(as.factor(endoseq.CART),
                      levels = c(1, 2, 3, 4, 5, 6), 
                      labels = c("GRP1",
                                 "GRP2",
                                 "GRP3",
                                 "GRP4",
                                 "GRP5",
                                 "GRP6"))
names(endoseq.CART) = endoseq.samples

# --- SCNA (Somatic Copy Number Alteration) CLUSTERING ---
rowsep=c(25,50,70,90,109,127,143,158,172,186,200,214,226,237,248,258,267,276,282,289,294,300)
chrNum = rep( c(as.character(seq(1,22)),"X"),
              c(c(rowsep,316) - c(0,rowsep)) )
chrNum = factor( as.factor(chrNum), levels=c(as.character(seq(1,22)),"X") )

# --- SETUP CHROMOSOME SIZES (and ANNOTATION SIZES) ---
chrSize = data.frame( matrix( c(
  "1","248956422",
  "2","242193529",
  "3","198295559",
  "4","190214555",
  "5","181538259",
  "6","170805979",
  "7","159345973",
  "8","145138636",
  "9","138394717",
  "10","133797422",
  "11","135086622",
  "12","133275309",
  "13","114364328",
  "14","107043718",
  "15","101991189",
  "16","90338345",
  "17","83257441",
  "18","80373285",
  "19","58617616",
  "20","64444167",
  "21","46709983",
  "22","50818468",
  "X","156040895"
), nrow=23, ncol=2, byrow=TRUE))
colnames(chrSize) = c("chr","size")
rownames(chrSize) = chrSize[,"chr"]
chrSize[,"size.anno"] = c(c(rowsep,316) - c(0,rowsep))  # add number of rows for each chr in the heatmap
chrSize[,"start.anno"] = 1+c(0,rowsep)                  # add starting line in the heatmap
chrSize$size = as.numeric(chrSize$size)
chrSize$size.anno = as.numeric(chrSize$size.anno)
chrSize$start.anno = as.numeric(chrSize$start.anno)


# compute distances and cluster
cn_w = t(cnRaw_w)
distance.col.endoseq = daisy(t(cn_w), metric="gower")
cluster.col.endoseq  = hclust(distance.col.endoseq, method = "ward.D")

col_dend.endoseq = as.dendrogram(cluster.col.endoseq)

#Column Annotations
column_ha.endoseq = HeatmapAnnotation(
  annotation_name_gp= gpar(fontsize = 10),
  "% CN change" = anno_barplot( endoseq.CNchange, 
                                axis_param=list(side="left"), 
                                baseline="min", 
                                bar_width=0.5, 
                                gp=gpar(col="azure4",fill="azure4")),
  "TMB Total" = anno_barplot( endoseq.TMB.total, 
                              axis_param=list(side="left"), 
                              baseline="min", 
                              bar_width=0.5, 
                              gp=gpar(col="royalblue4",fill="royalblue4")),
  "Histology"=endoseq.CellType,
  "CART Group" = endoseq.CART, 
  annotation_legend_param = list(
    Histology = list(direction = "horizontal", ncol = 2),
    `CART Group` = list(direction = "horizontal", ncol = 3)
  ),
  col=list("Histology"=c("Endometrioid"="#CC79A7",
                         "Serous"="#56B4E9",
                         "Mixed"="#009E73",
                         "Clearcell"="#E6E6FA"),
           "CART Group" = c( "GRP1"  = "red",
                             "GRP2" ="black",
                             "GRP3" = "green",
                             "GRP4" = "purple",
                             "GRP5" = "orange",
                             "GRP6" = "blue"))
  
)

endoseq.SCNAsplit = variantAnalysis[endoseq.samples, "CNClustering(6)"]
names(endoseq.SCNAsplit) = endoseq.samples

ht_opt$TITLE_PADDING = unit(1,"mm")
ht.endoseq = Heatmap(
  as.matrix(cn_w),
  name = "Copy Number",
  col=colorRampPalette(colors = c("#3956a5","white","#ef1c20"))(15),
  cluster_columns = FALSE,
  show_column_names=FALSE,
  column_split = endoseq.SCNAsplit,
  column_title_gp = gpar(fontsize=8, fontface="bold", 
                         border=c(rep(c("azure3","azure2"),3)), 
                         fill=c(rep(c("azure3","azure2"),3))),  
  cluster_rows = FALSE,
  show_row_dend=FALSE,
  show_row_names=FALSE,
  row_split = chrNum,
  row_title_rot = 0,
  row_title_gp = gpar(fontsize=8, fontface="bold", 
                      border=c(rep(c("azure3","azure2"),11),"azure3"), 
                      fill=c(rep(c("azure3","azure2"),11),"azure3")),
  
  top_annotation = column_ha.endoseq,
  use_raster=TRUE,
  heatmap_legend_param = list(direction = "horizontal")
)


ht.endoseq = draw(ht.endoseq,
                  annotation_legend_side = "bottom",
                  heatmap_legend_side = "bottom",
                  merge_legend = TRUE)

#High resolution export output of figure
#Note that whether copy number legend appears in the same line or offset 
#from the other legends depends on the r plotting window
#where export grabs the image to blow up into high resolution
# Note that the image must be exported; otherwise, plot zoom may distort image.
export::graph2png(x = ht.endoseq,
                  file = "OutputFigures/Figure3A.png",
                  dpi = 350,
                  width = 10,
                  height = 11)

#Check
all.equal(colnames(cn_w), names(endoseq.CNchange))
all.equal(colnames(cn_w), names(endoseq.TMB.total))
all.equal(colnames(cn_w), names(endoseq.CellType))
all.equal(colnames(cn_w), rownames(cnRaw_w))
all.equal(colnames(cn_w), names(endoseq.CART))
all.equal(colnames(cn_w), names(endoseq.SCNAsplit))

table(variantAnalysis$CARTGroups_Final)
table(endoseq.CART)
table(variantAnalysis$CART_GRP)
