################

# Figure 4D & 4E
# Unsupervised Proteomic Analysis of High-Risk Endometrial Carcinoma

################

library(tidyverse)
library(readxl)
source("00_functions_volcanoplot.R")

# Prepare input data

S4D <- read_excel("SupplementalData/Supplementary Tables S2-S10_121225NWB.xlsx",
                 sheet = "S3") %>%
  as.data.frame() %>%
  rename("logFC HG-EEC VS E.Normal" = "logFC_endometrioidVSenriched_normal")

# Run function ----------------------------------------------------------------
make_volcano(
  # Path to limma results, make sure check.names = FALSE
  limma_results = S4D,
  # Make sure names match. Code will take what's left and right of VS in
  #  'logFC <condition1> VS <condition2>'
  color_palette = list(
    `Up in E.Normal` = "royalblue",
    `Up in HG-EEC` = "red3",
    `Not changed` = "grey70"
  ),
  # Numeric p value cutoff
  p_cut = 0.05,
  # Pvalue type/column name in matrix
  p_type = "adj.P.Val",
  # If not wanted, use NULL
  #title = "",
  logFC_cut = 0.585,
  # Save plot?
  save_plot = TRUE,
  save_options = list(
    save_where = "OutputFigures/Figure4D.png",
    height = 4,
    width = 4,
    res = 300
  )
)

##########################

##########################
# Prepare input data

S4E <- read_excel("SupplementalData/Supplementary Tables S2-S10_121225NWB.xlsx",
                  sheet = "S4") %>%
  as.data.frame() %>%
  rename("logFC Serous VS E.Normal" = "logFC_serousVSenriched_normal")

# Run function ----------------------------------------------------------------
make_volcano(
  # Path to limma results, make sure check.names = FALSE
  limma_results = S4E,
  # Make sure names match. Code will take what's left and right of VS in
  #  'logFC <condition1> VS <condition2>'
  color_palette = list(
    `Up in E.Normal` = "royalblue",
    `Up in Serous` = "springgreen4",
    `Not changed` = "grey70"
  ),
  # Numeric p value cutoff
  p_cut = 0.05,
  # Pvalue type/column name in matrix
  p_type = "adj.P.Val",
  # If not wanted, use NULL
  #title = "",
  logFC_cut = 0.585,
  # Save plot?
  save_plot = TRUE,
  save_options = list(
    save_where = "OutputFigures/Figure4E.png",
    height = 4,
    width = 4,
    res = 300
  )
)

