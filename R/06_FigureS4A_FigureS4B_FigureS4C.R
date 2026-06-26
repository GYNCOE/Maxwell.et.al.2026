################

# Figure S4A & S4B
# Unsupervised Proteomic Analysis of High-Risk Endometrial Carcinoma

################

library(tidyverse)
library(readxl)
source("00_functions_volcanoplot.R")

# Prepare input data

S4A <- read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx",
                 sheet = "S3",
                 skip = 1) %>%
  as.data.frame() %>%
  rename("logFC G3-EEC VS E.Normal" = "logFC_endometrioidVSenriched_normal")

# Run function ----------------------------------------------------------------
make_volcano(
  # Path to limma results, make sure check.names = FALSE
  limma_results = S4A,
  # Make sure names match. Code will take what's left and right of VS in
  #  'logFC <condition1> VS <condition2>'
  color_palette = list(
    `Up in E.Normal` = "royalblue",
    `Up in G3-EEC` = "red3",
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
    save_where = "OutputFigures/FigureS4A.png",
    height = 4,
    width = 4,
    res = 300
  )
)

##########################

##########################
# Prepare input data

S4B <- read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx",
                  sheet = "S4",
                  skip = 1) %>%
  as.data.frame() %>%
  rename("logFC USC VS E.Normal" = "logFC_serousVSenriched_normal")

# Run function ----------------------------------------------------------------
make_volcano(
  # Path to limma results, make sure check.names = FALSE
  limma_results = S4B,
  # Make sure names match. Code will take what's left and right of VS in
  #  'logFC <condition1> VS <condition2>'
  color_palette = list(
    `Up in E.Normal` = "royalblue",
    `Up in USC` = "springgreen4",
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
    save_where = "OutputFigures/FigureS4B.png",
    height = 4,
    width = 4,
    res = 300
  )
)

################

# Figure S4C
# Differential Proteomic Analysis in High-Grade Endometrioid Endometrial vs. 
# Uterine Serous Carcinoma

################

# Prepare input data

S4C <- read_excel("SupplementalData/2026-06-19 Supplementary Tables S1-S10.xlsx",
                 sheet = "S5",
                 skip = 1) %>%
  as.data.frame() %>%
  rename("logFC USC VS G3-EEC" = "logFC_serousVSendometrioid")

# Run function ----------------------------------------------------------------
make_volcano(
  # Path to limma results, make sure check.names = FALSE
  limma_results = S4C,
  # Make sure names match. Code will take what's left and right of VS in
  #  'logFC <condition1> VS <condition2>'
  color_palette = list(
    `Up in G3-EEC` = "royalblue",
    `Up in USC` = "red3",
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
    save_where = "OutputFigures/FigureS4C.png",
    height = 4,
    width = 4,
    res = 300
  )
)

