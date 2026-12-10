####################################
# Record the start time
####################################
start_time <- proc.time()

#################################
# Setup
#################################

# Resolve the Code directory from wherever this is run, so a fresh clone
# of this repository works with no editing. Set CALERIE_CODE to override.
possible_code_dirs <- c(
  Sys.getenv("CALERIE_CODE"),
  file.path(getwd(), "Code"),
  getwd(),
  dirname(getwd()),
  dirname(dirname(getwd()))
)
possible_code_dirs <- possible_code_dirs[nzchar(possible_code_dirs)]
code_dir <- possible_code_dirs[
  file.exists(file.path(possible_code_dirs, "00_setup", "00_paths.R"))][1]
if (is.na(code_dir)) {
  stop("Could not find the Code directory. Run from the repository root, ",
       "or set CALERIE_CODE to its path.")
}
setwd(code_dir)
message("Working directory set to: ", getwd())

source(file.path(code_dir, "00_setup", "00_paths.R"))
source(file.path(code_dir, "00_setup", "01_packages.R"))
source(file.path(code_dir, "00_setup", "02_source_functions.R"))

################################################
# Load objects
################################################

st2_export <- readRDS(
  "../Output/Data/01_CALERIE_primary/ST2_export_objects.rds"
)
list2env(st2_export, envir = .GlobalEnv)

################################################
# Fig2 — FAST_omics_WAS volcano plots
################################################

fdr_thresh <- 0.05
lfc_thresh <- 0

plot_df <- res_will %>%
  dplyr::mutate(
    FU          = as.numeric(FU),
    neglog10FDR = -log10(BH_P_VALUE),
    Direction   = dplyr::case_when(
      BH_P_VALUE < fdr_thresh & EFFECT_SIZE >  0 ~ "Increasing",
      BH_P_VALUE < fdr_thresh & EFFECT_SIZE <  0 ~ "Decreasing",
      TRUE                                        ~ "NS"
    ),
    Direction = factor(Direction, levels = c("Increasing", "Decreasing", "NS"))
  )

count_df <- plot_df %>%
  dplyr::group_by(FU) %>%
  dplyr::summarise(
    n_sig  = sum(BH_P_VALUE < fdr_thresh, na.rm = TRUE),
    n_up   = sum(Direction == "Increasing", na.rm = TRUE),
    n_down = sum(Direction == "Decreasing", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    count_str = sprintf(
      "q < %.2g: %d  (Increasing=%d, Decreasing=%d)",
      fdr_thresh, n_sig, n_up, n_down
    )
  )

plot_df <- plot_df %>%
  dplyr::left_join(count_df, by = "FU")

label_df <- plot_df %>%
  dplyr::filter(BH_P_VALUE < fdr_thresh) %>%
  dplyr::group_by(FU) %>%
  dplyr::slice_min(order_by = BH_P_VALUE, n = 15, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(ANALYTE_NAME, FU)

label_data <- dplyr::inner_join(plot_df, label_df, by = c("ANALYTE_NAME", "FU")) %>%
  dplyr::mutate(
    lab = ANALYTE_NAME %>%
      stringr::str_replace("\\(N'-methylnicotinate\\)", "") %>%
      stringr::str_replace("gamma-tocopherol/beta-tocopherol", "\u03b3/\u03b2-tocopherol") %>%
      stringr::str_trunc(28) %>%
      stringr::str_wrap(18)
  )

plot_df <- plot_df %>%
  dplyr::mutate(
    FU_label = factor(
      FU,
      levels = c(1, 2, 3),
      labels = c("6M", "12M", "24M")
    )
  )

p <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(x = EFFECT_SIZE, y = neglog10FDR, color = Direction)
) +
  ggplot2::geom_point(size = 2.5, alpha = 0.7) +
  ggrepel::geom_label_repel(
    data = dplyr::inner_join(plot_df, label_df, by = c("ANALYTE_NAME", "FU")),
    ggplot2::aes(label = ANALYTE_NAME),
    size               = 2.6,
    box.padding        = 0.3,
    point.padding      = 0.2,
    max.overlaps       = Inf,
    max.time           = 10,
    max.iter           = 10000,
    min.segment.length = 0,
    segment.size       = 0.25,
    segment.alpha      = 0.5,
    force              = 4,
    force_pull         = 0.5,
    seed               = 42,       # reproducible layout
    direction          = "both",
    label.size         = 0.1,
    label.r            = grid::unit(0.05, "lines"),
    label.padding      = grid::unit(0.08, "lines"),
    show.legend        = FALSE
  ) +
  # ggplot2::geom_hline(yintercept = -log10(fdr_thresh), linetype = "dashed") +
  # ggplot2::geom_vline(xintercept = c(-lfc_thresh, lfc_thresh), linetype = "dotted") +
  ggplot2::facet_wrap(~ FU_label + count_str) +
  ggplot2::scale_color_manual(
    values = c("Increasing" = "#C0392B",
               "Decreasing" = "#2C6FA6",
               "NS"         = "grey80"),
    labels = c("Increasing" = "Increased with CR",
               "Decreasing" = "Decreased with CR",
               "NS"         = "Not significant"),
    name   = NULL
  ) +
  ggplot2::scale_x_continuous(
    limits = c(-1, 2),
    breaks = seq(-1, 2, by = 0.5),
    labels = function(x) sprintf("%.1f", x)
  ) +
  ggplot2::labs(
    x = "Effect size (CR - AL)",
    y = expression(-log[10]~q)
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(size = 14),
    axis.title.x     = ggplot2::element_text(size = 12),
    axis.title.y     = ggplot2::element_text(size = 12),
    axis.text.x      = ggplot2::element_text(size = 10),
    axis.text.y      = ggplot2::element_text(size = 10),
    axis.line        = ggplot2::element_line(color = "black", linewidth = 0.4),
    axis.ticks.x     = ggplot2::element_line(color = "black", linewidth = 0.4),
    axis.ticks.y     = ggplot2::element_line(color = "black", linewidth = 0.4),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    legend.title     = ggplot2::element_text(size = 12),
    legend.text      = ggplot2::element_text(size = 12),
    legend.key.size  = ggplot2::unit(0.5, "cm"),
    legend.position  = "bottom",
    strip.text.x     = ggplot2::element_text(size = 10),
    panel.spacing    = ggplot2::unit(1, "lines")
  )




################################################
# Save
################################################

dir.create(
  "../Output/Manuscript/01_figs/",
  recursive = TRUE, showWarnings = FALSE
)

# # PDF
# ggplot2::ggsave(
#   "../Output/Manuscript/01_figs/Fig_2_MWAS_Volcano.pdf",
#   p,
#   width  = 10.5,
#   height = 5,
#   dpi    = 300
# )

# PNG
ggplot2::ggsave(
  "../Output/Manuscript/01_figs/Fig_2_MWAS.png",
  p,
  width  = 10.5,
  height = 5,
  dpi    = 300
)

# Source Data Fig 2
write.csv(res_will, "../Output/Manuscript/03_supplementary/SourceData_Fig_2_MWAS.csv", row.names = FALSE)


####################################
# Record the end time
####################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)