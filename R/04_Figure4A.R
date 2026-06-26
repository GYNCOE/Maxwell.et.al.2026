
################

# Figure 4A
# Unsupervised Proteomic Analysis of High-Risk Endometrial Carcinoma

################

library(ConsensusClusterPlus)
library(dplyr)
library(readxl)
library(pheatmap)
library(export)
library(matrixStats)

source("00_functions_consensusclustering.R")

#Read in the metadata
S2 <- read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx",
                 sheet = "S2A",
                 skip = 1) %>%
  as.data.frame() 

#Read in the proteomics matrix
endoseq <- read.csv("SupplementalData/2025-05-12_EndoSeq_n274_Independent_normalized_emPAI_ProteinMedianCentered_annotated.csv",
                    check.names = F, stringsAsFactors = F)
rownames(endoseq) <- paste0(endoseq$Gene, ";", endoseq$Accession)
endoseq$Accession <- NULL
endoseq$Protein <- NULL
endoseq$Gene <- NULL

#Establish the color list for the heatmap
EndoSeq_Colors <- list("Histology" = c("Serous" = "#56B4E9", 
                                       "Mixed" = "#009E73", 
                                       "Endometrioid" = "#CC79A7", 
                                       "Clearcell" = "#E6E6FA"),
                       "Consensus Cluster" = c("Cluster 1"= "#E41A1C", 
                                               "Cluster 2"= "#377EB8", 
                                               "Cluster 3"= "#4DAF4A", 
                                               "Cluster 4"= "#984EA3", 
                                               "Cluster 5"= "#FF7F00"),
                       "PFS Status" = c("Event" = "navy",
                                        "No Event" = "lightgrey"))

#Run CCP for the entire cohort
#Top 25% by MAD will be generated
#Output will be written to the working directory
#Outputs reviewed to select final number of clusters
CCP274 <- runCCP_emPAIEndoseq(endoseq,
                              "EndoseqCCP_n274")

#Check the dimensions of the matrix used for CCP
dim(CCP274$MatCCPInput)

#Prepare the metadata for plotting
AllCCPResults <- CCP274$CCP
CCPMetadata <- S2 %>%
  as.data.frame() %>%
  `rownames<-`(.[,"Sample_ID"]) %>%
  mutate(Histology = CellType) %>%
  dplyr::select(Histology)
CCPMetadata <- CCPMetadata[order(match(rownames(CCPMetadata), colnames(endoseq))),,drop = F]

#Check that column names of matrix, rownames of metadata, and
#CCP results are all in the same order for plotting

all.equal(colnames(endoseq), rownames(CCPMetadata))
all.equal(names(AllCCPResults[[4]]$consensusClass), colnames(endoseq))

#Plot the heatmap
ccp_heatmap_with_metadata(AllCCPResults,
                          CCPMetadata,
                          metadata_palettes = EndoSeq_Colors,
                          ccp_palette = NULL,
                          k = 4,
                          title = NA)

#Export high-resolution image
export::graph2png(x = NULL,
                  file = "OutputFigures/Figure4A.png",
                  dpi = 350,
                  width = 10,
                  height = 10)
