################################################
# Packages
################################################

options(warn = -1)  # suppress X11/XQuartz warnings during package loading

pacman::p_load('mgsub', 'gsubfn', 'readxl', 'openxlsx', 'gridExtra', 'cowplot', 'tidyr',
               'dplyr', 'tidyverse', 'reshape2', 'rstatix', 'HybridMTest', 'ggrepel',
               'plyr', 'foreach', 'doParallel', 'plotly', 'pheatmap', 'gplots',
               'FactoMineR', 'factoextra', 'svglite', 'patchwork',
               'ggplot2', 'UpSetR', 'VennDiagram', 'stringr', 'ggpubr', 'pdftools',
               'httr', 'readr', 'tibble', 'data.table', 'ggvenn', 'ComplexUpset',
               'eulerr', 'circlize', 'ComplexHeatmap', 'purrr', 'arrow', 'Rfit', 'scales',
               'cluster', 'sva', 'stats', 'vegan', 'matrixStats', 'qqman',
               'lme4', 'lmerTest', 'emmeans', 'AER', 'janitor', 'furrr', 'future', 'ggbreak',
               'metafor', 'cocor', 'psych', 'fgsea')

suppressPackageStartupMessages({
  library(limma)
  library(sva)
  library(ComplexHeatmap)
})

options(warn = 0)   # restore normal warning behavior

