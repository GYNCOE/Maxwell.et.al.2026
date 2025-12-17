################

# Figure S3A
# Differential Proteomic Analysis in High-Grade Endometrioid Endometrial vs. 
# Uterine Serous Carcinoma

################

library(tidyverse)
library(readxl)
source("00_functions_volcanoplot.R")

# Prepare input data

S5 <- read_excel("SupplementalData/Supplementary Tables S2-S10_121225NWB.xlsx",
                 sheet = "S5") %>%
  as.data.frame() %>%
  rename("logFC Serous VS HG-EEC" = "logFC_serousVSendometrioid")

# Run function ----------------------------------------------------------------
make_volcano(
  # Path to limma results, make sure check.names = FALSE
  limma_results = S5,
  # Make sure names match. Code will take what's left and right of VS in
  #  'logFC <condition1> VS <condition2>'
  color_palette = list(
    `Up in HG-EEC` = "royalblue",
    `Up in Serous` = "red3",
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
    save_where = "OutputFigures/FigureS3A.png",
    height = 4,
    width = 4,
    res = 300
  )
)
