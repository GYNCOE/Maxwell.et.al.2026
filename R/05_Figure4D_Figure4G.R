################

# Figure 4D & 4G
# Semi-Supervised Clustering in High Grade Endometrioid Endometrial vs. Uterine Serous Carcinoma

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
                                        "No Event" = "lightgrey"),
                       "EEC_PFS_Cluster" = c("Cluster 1" = "red",
                                             "Cluster 2" = "blue"),
                       "USC_PFS_Cluster" = c("Cluster 1" = "red",
                                             "Cluster 2" = "blue"))

#####################

#Figure 4D: HG-EEC

#####################

#Subset to the Significant PFS Features and HG-EEC samples
EECSurvivalFeatures <- read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx",
                                  sheet = "S7A",
                                  skip = 1) %>%
  as.data.frame()

Endo274PFS_EEC <- endoseq[which(gsub(".*\\;", "", rownames(endoseq)) %in% EECSurvivalFeatures$Accession),
                          which(colnames(endoseq) %in% S2$`Sample_ID`[which(S2$CellType == "Endometrioid")])]

dim(Endo274PFS_EEC)
#[1] 220 108

#Run the survival CCP
#Outputs written to the working directory
Endo274PFS_EEC_CCP <- runCCP_emPAIEndoseq_PFSCandidates(Endo274PFS_EEC,
                                                        "EECn108Cases_EECCandidates")

#Check the dimensions of the matrix used for CCP
dim(Endo274PFS_EEC_CCP$MatCCPInput)
#[1] 220 108

#Prep the metadata for plotting
PFS_EECCCP274 <- Endo274PFS_EEC_CCP$CCP
PFS_EEC274Meta <- S2 %>%
  filter(Sample_ID %in% colnames(Endo274PFS_EEC)) %>%
  as.data.frame() %>%
  `rownames<-`(.[,"Sample_ID"]) %>%
  dplyr::select(EEC_PFS_PC_Cluster) #using an identical metadata line to show it matches the published supplemental data
  #dplyr::select(pfstat) %>%
  #dplyr::rename("PFS Status" = "pfstat")

#Ensure that all order is matched between metadata and plotting matrix
PFS_EEC274Meta <- PFS_EEC274Meta[order(match(rownames(PFS_EEC274Meta), colnames(Endo274PFS_EEC))), , drop = F]

all.equal(colnames(Endo274PFS_EEC), rownames(PFS_EEC274Meta))
all.equal(names(PFS_EECCCP274[[2]]$consensusClass), colnames(Endo274PFS_EEC))

#Plot 
ccp_heatmap_with_metadata(PFS_EECCCP274,
                          PFS_EEC274Meta,
                          metadata_palettes = EndoSeq_Colors,
                          ccp_palette = NULL,
                          k = 2,
                          title = NA)


export::graph2png(x = NULL,
                  file = "OutputFigures/Figure4D.png",
                  dpi = 350,
                  width = 12,
                  height = 10)

#####################

#Figure 4G: USC

#####################

#Read in supplemental data for select features
USCSurvivalFeatures <- read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx",
                                  sheet = "S8A",
                                  skip = 1) %>%
  as.data.frame()


Endo274PFS_USC <- endoseq[which(gsub(".*\\;", "", rownames(endoseq)) %in% USCSurvivalFeatures$Accession),
                          which(colnames(endoseq) %in% S2$`Sample_ID`[which(S2$CellType == "Serous")])]

dim(Endo274PFS_USC)
#[1] 246 117

#Run survival CCP
#Output written to working directory
Endo274PFS_USC_CCP <- runCCP_emPAIEndoseq_PFSCandidates(Endo274PFS_USC,
                                                        "USCn117Cases_USCCandidates")

#Confirm dimensions of used matrix
dim(Endo274PFS_USC_CCP$MatCCPInput)
#[1] 246 117

PFS_USCCCP274 <- Endo274PFS_USC_CCP$CCP
PFS_USC274Meta <- S2 %>%
  filter(Sample_ID %in% colnames(Endo274PFS_USC)) %>%
  as.data.frame() %>%
  `rownames<-`(.[,"Sample_ID"]) %>%
  #dplyr::select(pfstat) %>%
  #dplyr::rename("PFS Status" = pfstat) %>%
  dplyr::select(USC_PFS_PC_Cluster) %>% #using an identical metadata line to show it matches the published supplemental data
  as.data.frame()

#Check that data and metadata are ordered the same
PFS_USC274Meta <- PFS_USC274Meta[order(match(rownames(PFS_USC274Meta), colnames(Endo274PFS_USC))), , drop = F]

all.equal(colnames(Endo274PFS_USC), rownames(PFS_USC274Meta))
all.equal(names(PFS_USCCCP274[[2]]$consensusClass), colnames(Endo274PFS_USC))

#Plot
ccp_heatmap_with_metadata(PFS_USCCCP274,
                          PFS_USC274Meta,
                          metadata_palettes = EndoSeq_Colors,
                          ccp_palette = NULL,
                          k = 2,
                          title = NA)

#Output image
export::graph2png(x = NULL,
                  file = "OutputFigures/Figure4G.png",
                  dpi = 350,
                  width = 12,
                  height = 10)