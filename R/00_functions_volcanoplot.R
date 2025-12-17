make_volcano <- function(
    limma_results = NULL,
    color_palette = NULL,
    p_cut = "0.05",
    logFC_cut = "0.585",
    p_type = "P.Value",
    title = NULL,
    save_plot = FALSE,
    save_options = list(
      save_where = "results/volcano.png",
      height = 5,
      width = 5,
      res = 500
    )
) {
  data <- limma_results %>%
    rename_at(
      vars(starts_with("Gene")),
      funs(sub(".*", "Gene", .))
    )
  # make label of what vs what from logFC column name
  labels <- colnames(data) %>%
    grep("logFC", ., value = TRUE) %>%
    
    sub("logFC ", "", .) %>%
    gsub("\\(", "", .) %>%
    gsub("\\)", "", .) %>%
    str_split_1(string = ., pattern = " VS ")
  colnames(data)[grepl("logFC", colnames(data))] <- "X"
  # create a vector of top 5 significant elevated and decreased proteins from
  # limma data
  if (!p_type %in% colnames(data)) {
    stop(paste(p_type, "not a column in limma_results"))
  }
  top_genes <- data[
    data[[p_type]] < p_cut,
  ] %>% arrange(`X`)
  top_genes$top <- FALSE
  top_genes_pos <- top_genes %>% filter(`X` >= 0) %>% arrange(desc(`X`))
  top_genes_neg <- top_genes %>% filter(`X` < 0)
  top_genes_pos$top[1:min(nrow(top_genes_pos), 5)] <- TRUE
  top_genes_neg$top[1:min(nrow(top_genes_neg), 5)] <- TRUE
  top_genes <- c(
    top_genes_neg$`Gene`[top_genes_neg$`top` == TRUE],
    top_genes_pos$`Gene`[top_genes_pos$`top` == TRUE]
  )
  # number of significant proteins in each category
  sig_data <- data %>%
    filter(!!sym(p_type) < p_cut, abs(X) >= logFC_cut)
  
  ntop <- sig_data %>% filter(X >= 0) %>% nrow()
  nbottom <- sig_data %>% filter(X < 0) %>% nrow()
  nnot <- nrow(data) - (ntop + nbottom)
  # use top 5 significant vector to label top genes in limma set, will use later
  # for labelling volcano plot
  data <- data %>%
    mutate(
      top = ifelse(
        `Gene` %in% top_genes,
        `Gene`,
        ""
      )
    )
  # better labelling for significant/not-significant proteins
  data$status <- sapply(
    1:nrow(data), function(r) {
      pval_pass <- data[r, p_type] < p_cut
      logfc_pass <- abs(data[r, "X"]) >= logFC_cut
      if (pval_pass && logfc_pass) {
        if (data[r, "X"] >= 0) {
          paste0("Up in ", labels[1], " (", ntop, ")")
        } else {
          paste0("Up in ", labels[2], " (", nbottom, ")")
        }
      } else {
        paste0("Not changed", " (", nnot, ")")
      }
    }
  )
  data <- data %>% arrange(`status`)
  data$P <- data[[p_type]]
  p_type <- ifelse(
    p_type == "adj.P.Val",
    "adjusted p-value",
    "p-value"
  )
  n_volcano_colors <- color_palette[
    data[["status"]] %>% unique() %>% sub(" \\(.*$", "", .)
  ]
  names(n_volcano_colors) <- data[["status"]] %>% unique()
  down_name <- data %>%
    filter(X < 0) %>%
    filter(!grepl("Not changed", status)) %>%
    select(status) %>%
    unlist() %>%
    unique()
  up_name <- data %>%
    filter(X >= 0) %>%
    filter(!grepl("Not changed", status)) %>%
    select(status) %>%
    unlist() %>%
    unique()
  not_changed_name <- data %>%
    filter(grepl("Not changed", status)) %>%
    select(status) %>%
    unlist() %>%
    unique()
  CONFIRM <- data %>%
    ggplot(
      mapping = aes(
        x = `X`,
        y = -log10(`P`),
        color = `status`,
        label = `top`
      )
    ) +
    geom_hline(
      yintercept = -log10(p_cut),
      linetype = "dashed",
      color = "grey50",
      linewidth = 0.25
    ) +
    geom_vline(
      xintercept = c(-logFC_cut,logFC_cut),
      linetype = "dashed",
      color = "grey50",
      linewidth = 0.25
    ) +
    geom_point( # dot outline, first
      size = 1.7,
      shape = 1,
      color = "black",
      show.legend = FALSE
    ) +
    geom_point( # dot, second
      size = 1.5,
      alpha = 1
    ) +
    annotate(
      geom = "label",
      label = down_name,
      x = min(data$X),
      y = max(-log10(data$P)),
      hjust = 0,
      color = n_volcano_colors[[down_name]]
    ) +
    annotate(
      geom = "label",
      label = up_name,
      x = max(data$X),
      y = max(-log10(data$P)),
      hjust = 1,
      color = n_volcano_colors[[up_name]]
    ) +
    annotate(
      geom = "label",
      label = not_changed_name,
      # x = max(data$X),
      x = 0,
      y = 0,
      hjust = 0.5,
      color = n_volcano_colors[[not_changed_name]]
    ) +
    scale_color_manual(
      values = n_volcano_colors,
    ) +
    #     guide = guide_legend(
    #         reverse = FALSE,
    #         title = NULL,
    #         title.position = "top",
    #         title.theme = element_text(
    #             color = "black",
    #             face = "bold",
    #             size = font_size - 1
    #         ),
    #         title.hjust = 0,
    #         title.vjust = 0.5,
    #         label.position = "right",
    #         label.theme = element_text(
    #             color = "black",
    #             size = font_size-2.5,
    #             angle = 0
    #         ),
    #         label.hjust = 0,
    #         keyheight = 0.8,
    #         keywidth = 0.5,
    #         ncol = 1
    #     )
    # ) +
    ggrepel::geom_label_repel(
      color = "grey20",
      size = 10 / 3.5,
      min.segment.length = 0.4,
      arrow = arrow(
        length = unit(0.01, "npc"),
        type = "closed",
        angle = 20
      ),
      force = 2,
      force_pull = 0.1,
      max.overlaps = 1000,
      max.time = 5,
      max.iter = 100000,
      nudge_y = -0.25,
      box.padding = unit(5, "pt"),
      point.padding = unit(5, "pt"),
      label.padding = unit(0.1, "pt"),
      label.size = NA,
      fill = "grey96",
      show.legend = FALSE
    ) +
    labs(
      x = bquote("log"["2"] * (protein ~ fold ~ change)),
      y = bquote("-log"["10"] * (.(p_type))),
      title = title
    ) +
    coord_cartesian(
      ylim = c(0, NA)
    ) +
    theme_classic() +
    theme(
      text = element_text(family = "Helvetica"),
      axis.line = element_blank(),
      axis.ticks = element_line(
        color = "black",
        linewidth = 0.3
      ),
      axis.text = element_text(
        size = 10,
        angle = 0,
        vjust = 0.5,
        hjust = 0.5,
        color = "black"
      ),
      axis.title.x = element_text(
        size = 10,
        color = "black"
      ),
      axis.title.y = element_text(
        size = 10,
        color = "black"
      ),
      plot.title = element_text(
        size = 11,
        face = "bold",
        hjust = 0
      ),
      plot.subtitle = element_text(
        size = 11,
        hjust = 0
      ),
      panel.background = element_rect(fill = "grey96", color = "grey96"),
      # plot.background = element_rect(fill = "white", color = "grey96"),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.5
      ),
      legend.position = "none",
      legend.background = element_rect(
        fill = "white",
        color = "white"
      )
    )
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
    print(CONFIRM)
    dev.off()
  }
  return(CONFIRM)
}
