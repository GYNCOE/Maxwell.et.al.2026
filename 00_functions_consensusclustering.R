


################################################################################
###################        CCP Functions           #############################
################################################################################


###########

#' @description Recreate ConsensusClusterPlus (CCP) heatmaps but with metadata.
#' CCP heatmaps don't preserve column/row names and thus is born this function.
#' This function uses the exact same clustering/distance algorithm as CCP and
#' plots additional metdata.
#'
#' @params ccp_output -- list; results from ConsensusClusterPlus() function.
#'
#' @params metadata -- dataframe; dataframe of metadata. Rownames MUST be a
#' superset of names(ccp_output[["consensusClass"]])
#'
#' @params metadata_palettes -- named list; must pass a list of vectors, where
#' the class of each vector is "colors" (IMPORTANT!). The name of each vector
#' in this list must be a column name in metadata -- only these will appear on
#' plot. For each represented column in metadata, there must a name of each
#' element in the corresponding vector of metadata_palettes.
#' For example, if mtcars was our metadata and you want to plot "cyl" and
#' "gear" as metadata, then:
#' # create vector of class "colors" for cylinder
#' cylinder <- paletteer::paletter_d(
#'     palette = "ggthemes::colorblind",
#'     n = length(mtcars$cyl)
#' )
#' # make sure all mtcars$cyl values are represented in names()
#' names(cylinder) <- unique(mtcars$cyl)
#' # do the same for gears
#' gear <- paletteer::paletter_d(
#'     palette = "ggsci::default_jama",
#'     n = length(mtcars$gear)
#' )
#' names(gear) <- unique(mtcars$gear)
#' # create metadata_palettes with names matching metadata columns of interest
#' metadata_palettes <- list(
#'     "cyl" = cylinder,
#'     "gear" = gear
#' )
#'
#' @params ccp_palette; named list; same as metadata_palettes but for CCP 
#' clusters. If NULL, function will create palette for you using
#' palette = "ggthemr::light"
#'
#' @params k -- integer; which CCP number of clusters to plot
#' 
#' @params title -- string; title to show on plot, if desired
#' 
#' @param save_plot boolean; whether or not to save plot as png. default FALSE
#' 
#' @param save_options named list; parameters for saving plot. default
#' list(save_where = "results/heatmap.png", height = 6, width = 4, res = 500)
#'
#' @param save_ccp_flat string; file path to which CCP results excel file is
#' saved. Pass NULL if not desired. Default NULL
#' 
#' @returns pheatmap
ccp_heatmap_with_metadata <- function(
    ccp_output = NULL,
    metadata = NULL,
    metadata_palettes = NULL,
    ccp_palette = NULL,
    k = 3,
    title = NULL,
    save_plot = FALSE,
    save_options = list(
      save_where = "results/heatmap.png",
      height = 8,
      width = 8,
      res = 500
    ),
    save_ccp_flat = NULL
) {
  ccp_clusters <- ccp_output[[k]][["consensusClass"]]
  sample_names <- names(ccp_clusters)
  # ccp matrix with row and column names
  ccp_mtx <- ccp_output[[k]][["consensusMatrix"]] %>%
    `rownames<-`(., sample_names) %>%
    `colnames<-`(., sample_names)
  # make sure that all ccp samples are represented in metadata
  if (
    !all( sample_names %in% row.names(metadata) )
  ) {
    stop(
      "All sample names from CCP must be in rownames of metadata"
    )
  } else {
    metadata$CaseID <- row.names(metadata)
  }
  # merge metadata with ccp cluster designations
  metadata <- ccp_clusters %>%
    as.data.frame() %>%
    `colnames<-`(., c("Consensus Cluster")) %>%
    mutate(
      `Consensus Cluster` = sub("^", "Cluster ", `Consensus Cluster`),
      CaseID = row.names(.)
    ) %>%
    left_join(., metadata, by = "CaseID") %>%
    `rownames<-`(., .$CaseID) %>%
    dplyr::select(
      any_of(
        c("Consensus Cluster", names(metadata_palettes))
      )
    )
  # make sure all metadata are represented in metadata_palettes. If so,
  # subset each metadata_palette to elements in metadata.
  metadata_palettes <- mapply(
    function(plot_column, metadata_palette) {
      if (!all(
        metadata[[plot_column]] %in% names(metadata_palette)
      )) {
        stop("Not all metadata in plot_columns represented in metadata_color_palette")
      }
      metadata_palette[
        names(metadata_palette) %in% metadata[[plot_column]]
      ] %>%
        return(.)
    },
    names(metadata_palettes),
    metadata_palettes,
    SIMPLIFY = FALSE
  )
  if ( length( ccp_clusters %>% unique() ) > 9 ) {
    stop("Too many clusters (>9), must change color palette or use fewer clusters")
  }
  if (is.null(ccp_palette)) {
    ccp_palette <- paletteer::paletteer_d(
      palette = "ggthemr::light",
      n = length( ccp_clusters %>% unique() )
    )
    names(ccp_palette) <- paste("Cluster", seq_along(ccp_palette))
  }
  meta_names <- c(names(metadata_palettes), "Consensus Cluster")
  # crazy that append doesn't preserve the class() of each element
  metadata_palettes[[ length(metadata_palettes) + 1 ]] <- ccp_palette
  names(metadata_palettes) <- meta_names
  hc = hclust(as.dist(1 - ccp_mtx), method = "average")
  heatmap_palette <- paletteer::paletteer_c(
    palette = "ggthemes::Classic Blue",
    n = 30
  ) %>% as.vector()
  heatmap <- pheatmap::pheatmap(
    mat = ccp_mtx,
    cluster_rows = hc,
    cluster_cols = hc,
    cellwidth = 2,
    cellheight = 300 / nrow(ccp_mtx),
    border_color = NA,
    color = heatmap_palette,
    treeheight_row = 0,
    treeheight_col = 30,
    cutree_cols = k,
    cutree_rows = k,
    show_rownames = FALSE,
    show_colnames = FALSE,
    labels_col = sub("\\..*", "", colnames(ccp_mtx)),
    angle_col = 90,
    main = title,
    legend = TRUE,
    annotation_col = metadata, 
    annotation_names_col = FALSE,
    annotation_colors = metadata_palettes
  )
  if (!is.null(save_ccp_flat)) {
    wb_workbook() %>%
      wb_add_worksheet(sheet = "CCP matrix") %>%
      wb_add_data(
        x = ccp_mtx,
        row_names = TRUE
      ) %>%
      wb_add_worksheet(sheet = "CCP clusters") %>%
      wb_add_data(
        x = ccp_clusters %>%
          as.data.frame() %>%
          `colnames<-`(., c("CCP Cluster")) %>%
          mutate(Sample = row.names(.)) %>%
          dplyr::select(Sample, "CCP Cluster"),
        row_names = FALSE
      ) %>%
      wb_save(file = save_ccp_flat)
  }
  if (save_plot) {
    dir.create(
      path = dirname(save_options[["save_where"]]),
      recursive = TRUE,
      showWarnings = FALSE
    )
    png(
      file = save_options[["save_where"]],
      height = save_options[["height"]],
      width = save_options[["width"]],
      res = save_options[["res"]],
      unit = "in"
    )
    print(heatmap)
    dev.off()
  }
  return(heatmap)
}


#----------------------------------------------------------------

runCCP_emPAIEndoseq <- function(
    inputMatrix = NULL,
    titleName = NULL){
  
  #emPAI matrix is already row-median centered, 
  #that step is removed from the standard CCP processing
  
  #Calculate MAD
  #Take top 25% by MAD
  #Run CCP
  #Select K
  
  
  #Generate a CCP output for all files
  mat <- inputMatrix
  #Set the mad threshold for proteome/transcriptome matrices
  madres <- rowMads(as.matrix(mat), na.rm = TRUE)
  madresmat <- cbind(MAD = madres, mat)
  madresmat <- madresmat[order(-madresmat$MAD), ]
  
  cutoff <- round(.25*nrow(mat), 0)
  
  madresmat2 <- madresmat[1:cutoff, -1]
  
  madresmat3 <- madresmat2# --- emPAI matrix is already median centered
  
  title <- titleName
  
  results <- ConsensusClusterPlus(as.matrix(madresmat3),maxK=10, reps=1000, pItem=0.8, pFeature=1, title=title,clusterAlg="hc", distance="pearson", seed=378, plot="png", writeTable = TRUE)
  
  title <- paste0(titleName, "_ICL")
  icl = calcICL(results,title=title,plot="png", writeTable = TRUE)
  
  return(list("CCP" = results,
              "MatCCPInput" = madresmat2))
  
}

runCCP_emPAIEndoseq_PFSCandidates <- function(
    inputMatrix = NULL,
    titleName = NULL){
  
  #The emPAI matrix is already 
  #row-median centered, that step is removed from the standard CCP processing
  
  #Generate a CCP output for all files
  mat <- inputMatrix
  
  madresmat3 <- mat #--- emPAI matrix is already median centered
  
  title <- titleName
  
  results <- ConsensusClusterPlus(as.matrix(madresmat3),maxK=10, reps=1000, pItem=0.8, pFeature=1, title=title,clusterAlg="hc", distance="pearson", seed=378, plot="png", writeTable = TRUE)
  
  title <- paste0(titleName, "_ICL")
  icl = calcICL(results,title=title,plot="png", writeTable = TRUE)
  
  return(list("CCP" = results,
              "MatCCPInput" = madresmat3))
  
}