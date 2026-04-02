# =============================================================================
# OSA_analysis_2026.R
# Author: fabio-affaticati (2026)
#
# Differential gene expression analysis of nocturnal hypoxia / OSA cohort.
# Followup confirmation study to OSA_analysis_2024.R, with new samples.
#
# Research questions:
#   1) DEGs associated with T0_OSA    (categorical predictor)
#   2) DEGs associated with T0_oAHI   (continuous predictor)
# =============================================================================

library(stringr)
library(ggplot2)
library(ggrepel)
library(tidyverse)
library(DESeq2)
library(enrichplot)
library(org.Hs.eg.db)
library(clusterProfiler)
library(EnhancedVolcano)
library(readxl)

source("src/utils/tools.R")
options(ggrepel.max.overlaps = Inf)

# =============================================================================
# 0. Directory setup
# =============================================================================

dataDir      <- file.path(getwd(), "data/")
plotsDir     <- file.path(getwd(), "plots/")
processedDir <- file.path(dataDir, "processed_data/")
resultsDir   <- file.path(plotsDir, "analysis_2026/")

create_directories(c(resultsDir, processedDir))

# =============================================================================
# 1. Load and process count matrix
# =============================================================================

countdata <- read.table(
  paste0(dataDir, "data_2026run/gene_counts_2026run.tsv"),
  sep = "\t", header = TRUE, row.names = 1
) %>%
  group_by(gene_name) %>%
  summarise(across(where(is.numeric), sum)) %>%
  ungroup() %>%
  as.data.frame()

rownames(countdata) <- countdata$gene_name
countdata$gene_name <- NULL

colnames(countdata) <- str_replace(colnames(countdata), "_.*", "")
countdata <- round(countdata)

# Optional: remove MT/RP/HB genes (uncomment to activate)
# countdata <- countdata[!rownames(countdata) %in% unlist(list(
#   grep("^MT-",    rownames(countdata), value = TRUE, ignore.case = TRUE),
#   grep("^RP[SL]", rownames(countdata), value = TRUE, ignore.case = TRUE),
#   grep("^HB[^P]", rownames(countdata), value = TRUE, ignore.case = TRUE)
# )), ]

# =============================================================================
# 2. Load and process metadata
# =============================================================================

metadata <- read_excel(paste0(dataDir, "data_2026run/Dusp dataset_20260319.xlsx")) %>%
  select(all_of(c("record_id", "vs_age", "dm_sex_636152",
                  "vs_bmi", "psg_oahi", "Adult (Yes/no)", "OSA"))) %>%
  rename(
    id          = record_id,
    Age_scaled  = vs_age,
    Gender      = dm_sex_636152,
    BMI_scaled  = vs_bmi,
    oAHI_scaled = psg_oahi,
    Adult       = `Adult (Yes/no)`
  ) %>%
  mutate(
    Age_scaled  = (Age_scaled  - mean(Age_scaled,  na.rm = TRUE)) / sd(Age_scaled,  na.rm = TRUE),
    BMI_scaled  = (BMI_scaled  - mean(BMI_scaled,  na.rm = TRUE)) / sd(BMI_scaled,  na.rm = TRUE),
    oAHI        = oAHI_scaled,  # <-- save raw values BEFORE scaling
    oAHI_scaled = (oAHI_scaled - mean(oAHI_scaled, na.rm = TRUE)) / sd(oAHI_scaled, na.rm = TRUE),
    Gender      = factor(Gender - 1),
    OSA         = dplyr::case_when(
      as.character(OSA) %in% c("1", "OSA", "Yes", "yes", "Y", "TRUE", "True") ~ "1",
      as.character(OSA) %in% c("0", "not OSA", "Not OSA", "No", "no", "N", "FALSE", "False") ~ "0",
      TRUE ~ NA_character_
    ),
    OSA         = factor(OSA, levels = c("0", "1")),
    Adult       = dplyr::case_when(
      as.character(Adult) %in% c("1", "Adult", "Yes", "yes", "Y", "TRUE", "True") ~ "Adult",
      as.character(Adult) %in% c("0", "Pediatric", "No", "no", "N", "FALSE", "False") ~ "Pediatric",
      TRUE ~ NA_character_
    ),
    Adult       = factor(Adult, levels = c("Adult", "Pediatric"))
  ) %>%
  as.data.frame()

# =============================================================================
# 3. Align count matrix and metadata (single pass)
# =============================================================================

# -----------------------------------------------------------------------------
# Remove outlier samples D04, D05 and D26
# -----------------------------------------------------------------------------
#exclude_samples <- c("D04", "D05")
#keep            <- !colnames(countdata) %in% exclude_samples

#countdata <- countdata[, keep, drop = FALSE]
#metadata  <- metadata[keep, ]

#message("Samples removed: ", paste(exclude_samples, collapse = ", "),
#        " | Remaining: ", ncol(countdata))







countdata <- countdata[, colnames(countdata) %in% metadata$id, drop = FALSE]

missing_in_meta   <- setdiff(colnames(countdata), metadata$id)
missing_in_counts <- setdiff(metadata$id, colnames(countdata))

if (length(missing_in_meta)   > 0) stop("Missing in metadata: ", paste(missing_in_meta,   collapse = ", "))
if (length(missing_in_counts) > 0) message("Extra samples in metadata not in counts: ", paste(missing_in_counts, collapse = ", "))

metadata           <- metadata[match(colnames(countdata), metadata$id), ]
rownames(metadata) <- metadata$id

stopifnot(all(colnames(countdata) == rownames(metadata)))




# Aggregate total counts per sample and reshape into a data frame
sum_df <- data.frame(
  Samples      = names(countdata),
  Library.size = sapply(countdata, sum)
)


p <- ggplot(sum_df, aes(x = Samples, y = Library.size)) +
  geom_bar(stat = "identity") +
  scale_y_continuous(labels = scales::comma) +
  labs(title = "Library sizes of the cohort",
       x = "Sample ID", y = "Library size") +
  theme_bw(base_size = 15) +
  theme(
    plot.title   = element_text(hjust = 0.5),
    panel.grid   = element_blank(),
    axis.text.x  = element_text(colour = "black", size = 12, angle = 45,
                                hjust = .5, vjust = .7, family = "serif")
  )

ggsave(file.path(resultsDir, "librarysizes.png"), p, scale = 2,
       width = 14, height = 8)



# =============================================================================
# 4. DESeq2 — reusable wrapper
# =============================================================================

run_deseq_analysis <- function(countdata, meta, design_formula,
                               result_name, label, resultsDir) {
  
  dds <- DESeqDataSetFromMatrix(countData = countdata,
                                colData   = meta,
                                design    = design_formula)
  
  # Filter: fixed minimum support across samples
  min_detect_samples <- 3
  dds <- dds[rowSums(counts(dds) >= 10) >= min_detect_samples, ]
  
  message("Low-expression filter: keeping genes with >= 10 counts in at least ",
          min_detect_samples, " samples")
  
  dds <- DESeq(dds,
               minReplicatesForReplace = Inf,
               parallel  = TRUE,
               fitType   = "local",
               betaPrior = FALSE)
  
  available_results <- resultsNames(dds)
  message("Available contrasts: ", paste(available_results, collapse = ", "))
  if (!result_name %in% available_results) {
    stop("Requested result '", result_name, "' not found. Available: ",
         paste(available_results, collapse = ", "))
  }
  
  res <- results(dds,
                 name = result_name)
  
  plotMA(res, ylim = c(-3, 3), main = paste("MA plot:", label))
  
  # Replace NA adjusted p-values
  res$padj[is.na(res$padj)] <- 1
  
  # DUSP genes
  dusps <- as.data.frame(res[grepl("DUSP", rownames(res)), ])
  print(dusps)
  write.csv(dusps,
            file  = file.path(resultsDir, paste0(label, "_dusps.csv")),
            quote = FALSE, row.names = TRUE)
  
  # Significant genes
  siggenes       <- as.data.frame(res[res$padj < 0.05, ])
  siggenes$name  <- rownames(siggenes)
  write.csv(siggenes[order(siggenes$padj), ],
            file  = file.path(resultsDir, paste0(label, "_siggenes.csv")),
            quote = FALSE, row.names = TRUE)
  
  # Volcano
  suppressWarnings(
    make_volcano(res,
                 paste(label, "volcano"),
                 paste("-", label), paste("+", label),
                 paste0(label, "_volcano_plot.png"),
                 resultsDir)
  )
  
  # GO enrichment
  background <- data.frame(name = rownames(res))
  go_enrichment(siggenes, background, paste0(label, "_dotplot"), resultsDir)
  
  return(invisible(res))
}

# =============================================================================
# 5. Branch by Adult / Pediatric and run all analyses
# =============================================================================

# =============================================================================
# 5a. PCA — all samples combined, coloured by OSA
# =============================================================================

dds_all <- DESeqDataSetFromMatrix(countData = countdata,
                                  colData   = metadata,
                                  design    = ~ 1)
vsd_all        <- vst(dds_all, blind = TRUE)
pcaData_all    <- plotPCA(vsd_all, intgroup = c("OSA", "Adult"), returnData = TRUE)
percentVar_all <- round(100 * attr(pcaData_all, "percentVar"))
pcaData_all$id <- rownames(pcaData_all)

# Remap Adult and OSA factor labels
pcaData_all$Adult <- dplyr::recode(as.character(pcaData_all$Adult),
                                   "1" = "Adult",
                                   "0" = "Pediatric")
pcaData_all$Adult <- factor(pcaData_all$Adult, levels = c("Adult", "Pediatric"))
pcaData_all$OSA <- dplyr::recode(as.character(pcaData_all$OSA),
                                   "1" = "OSA",
                                   "0" = "not OSA")
pcaData_all$OSA <- factor(pcaData_all$OSA, levels = c("not OSA", "OSA"))

p_all <- ggplot2::ggplot(pcaData_all,
                         ggplot2::aes(x = PC1, y = PC2, color = OSA, shape = Adult, label = id)) +
  ggplot2::geom_point(size = 3, alpha = 0.8) +
  ggrepel::geom_text_repel(size = 3, show.legend = FALSE) +
  # Diagonal separator line — adjust x/y coordinates after viewing the plot
  ggplot2::geom_abline(slope     = 1,
                       intercept = -13,
                       color     = "black",
                       linetype  = "dashed",
                       linewidth = 0.7) +
  ggplot2::annotate("text",
                    x     = max(pcaData_all$PC1) * 0.7,
                    y     = -max(pcaData_all$PC2) * 0.9,
                    label = "Pediatric",
                    color = "black",
                    size  = 6,
                    fontface = "bold") +
  ggplot2::theme_bw(base_size = 14) +
  ggplot2::theme(
    plot.title      = ggplot2::element_text(face = "bold", hjust = 0.5),
    legend.position = "right"
  ) +
  ggplot2::labs(
    title = "PCA - All samples (Adults + Pediatric)",
    x     = paste0("PC1 (", percentVar_all[1], "% variance)"),
    y     = paste0("PC2 (", percentVar_all[2], "% variance)"),
    color = "OSA",
    shape = "Adult/Pediatric"
  )

ggplot2::ggsave(
  file.path(resultsDir, "PCA_all_samples_OSA.png"),
  plot = p_all, width = 10, height = 8, dpi = 300
)
p_all

# =============================================================================
# 5b. Separation of the data into Adults and Pediatric
# =============================================================================


groups <- list(
  adult     = "Adult",
  pediatric = "Pediatric"
)

for (group in names(groups)) {
  
  adult_val  <- groups[[group]]
  meta_sub   <- metadata[metadata$Adult == adult_val, ]
  counts_sub <- countdata[, colnames(countdata) %in% meta_sub$id, drop = FALSE]
  
  # Align
  meta_sub           <- meta_sub[match(colnames(counts_sub), meta_sub$id), ]
  rownames(meta_sub) <- meta_sub$id
  
  message("\n=== ", toupper(group), " (n=", ncol(counts_sub), " samples) ===\n")
  
  # Create output subdirectory
  group_resultsDir <- file.path(resultsDir, group, "")
  dir.create(group_resultsDir, showWarnings = FALSE, recursive = TRUE)
  
  # --- Compositional QC ---
  plot_rna_composition(counts = counts_sub, save_path = group_resultsDir)
  
  # --- PCA ---
  dds_pca <- DESeqDataSetFromMatrix(countData = counts_sub,
                                    colData   = meta_sub,
                                    design    = ~ 1)
  vsd        <- vst(dds_pca, blind = TRUE)
  pcaData    <- plotPCA(vsd, intgroup = c("OSA"), returnData = TRUE)
  percentVar <- round(100 * attr(pcaData, "percentVar"))
  pcaData$id <- rownames(pcaData)
  
  # Remap OSA factor labels
  pcaData$OSA <- dplyr::recode(as.character(pcaData$OSA),
                                   "1" = "OSA",
                                   "0" = "not OSA")
  pcaData$OSA <- factor(pcaData$OSA, levels = c("not OSA", "OSA"))
  
  plot_pca_custom(
    df          = pcaData,
    x_var       = "PC1",
    y_var       = "PC2",
    color_var   = "OSA",
    shape_var   = "OSA",
    label_var   = "id",
    show_labels = TRUE,
    percentVar  = percentVar,
    save_path   = group_resultsDir,
    title_name  = "PCA_vst_counts.png"
  )
  
  # --- PCA coloured by oAHI (continuous) ---
  pcaData_oahi        <- plotPCA(vsd, intgroup = c("oAHI"), returnData = TRUE)
  percentVar_oahi     <- round(100 * attr(pcaData_oahi, "percentVar"))
  pcaData_oahi$id     <- rownames(pcaData_oahi)
  
  p_oahi <- ggplot2::ggplot(pcaData_oahi,
                            ggplot2::aes(x = PC1, y = PC2, color = oAHI, label = id)) +
    ggplot2::geom_point(size = 3, alpha = 0.8) +
    ggrepel::geom_text_repel(size = 3, show.legend = FALSE) +
    ggplot2::scale_color_gradient2(
      low      = "#2166ac",
      mid      = "grey90",
      high     = "#d6604d",
      midpoint = median(meta_sub$oAHI, na.rm = TRUE),  # midpoint = median of raw values
      name     = "oAHI (raw)"
    ) +
    ggplot2::theme_bw(base_size = 14) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(face = "bold", hjust = 0.5),
      legend.position = "right"
    ) +
    ggplot2::labs(
      title = paste0("PCA - oAHI (", group, ")"),
      x     = paste0("PC1 (", percentVar_oahi[1], "% variance)"),
      y     = paste0("PC2 (", percentVar_oahi[2], "% variance)")
    )
  
  ggplot2::ggsave(
    file.path(group_resultsDir, "PCA_oAHI_continuous.png"),
    plot = p_oahi, width = 8, height = 6, dpi = 300
  )
  
  # --- oAHI analysis ---
  run_deseq_analysis(
    countdata      = counts_sub,
    meta           = meta_sub,
    design_formula = ~ BMI_scaled + Gender + Age_scaled + oAHI_scaled,
    result_name    = "oAHI_scaled",
    label          = "oAHI",
    resultsDir     = group_resultsDir
  )
  
  # --- OSA analysis ---
  run_deseq_analysis( 
    countdata      = counts_sub,
    meta           = meta_sub,
    design_formula = ~ BMI_scaled + Gender + Age_scaled + OSA,
    result_name    = "OSA_1_vs_0",
    label          = "OSA",
    resultsDir     = group_resultsDir
  )
}









# =============================================================================
# DUSP gene expression boxplots
# Gene list sourced from: data/processed_data/OSAsiggenes.csv  (column: name)
# Two versions:
#   A) VST-normalised counts  (variance-stabilising transformation, blind = TRUE)
#   B) DESeq2 size-factor normalised counts  (counts(dds, normalized = TRUE))
#
# X-axis  : OSA (0 = not OSA, 1 = OSA)
# Y-axis  : expression value
# Faceting: gene (columns) x Adult/Pediatric (rows)
# =============================================================================

# -----------------------------------------------------------------------------
# Shared helpers
# -----------------------------------------------------------------------------

# Recode factor levels once so both plots share the same labels
recode_osa   <- function(x) factor(dplyr::recode(as.character(x),
                                                 "1" = "OSA",
                                                 "0" = "not OSA"),
                                   levels = c("not OSA", "OSA"))

recode_adult <- function(x) factor(dplyr::recode(as.character(x),
                                                 "1" = "Adult",
                                                 "0" = "Pediatric"),
                                   levels = c("Adult", "Pediatric"))

# Common ggplot2 theme for both panels
dusp_theme <- function() {
  ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(
      strip.text.x     = ggplot2::element_text(face = "bold", size = 10),
      strip.text.y     = ggplot2::element_text(face = "bold", size = 11),
      axis.text.x      = ggplot2::element_text(size = 10),
      axis.title.x     = ggplot2::element_blank(),
      plot.title       = ggplot2::element_text(face = "bold", hjust = 0.5),
      legend.position  = "none"
    )
}

# Boxplot + jitter layer (reused in both plots)
dusp_layers <- function(color_var = "OSA") {
  list(
    ggplot2::geom_boxplot(
      ggplot2::aes(fill = .data[[color_var]]),
      outlier.shape = NA,
      alpha         = 0.35,
      width         = 0.5,
      colour        = "grey40"
    ),
    ggplot2::geom_jitter(
      ggplot2::aes(colour = .data[[color_var]]),
      width   = 0.15,
      size    = 1.8,
      alpha   = 0.8
    ),
    ggplot2::scale_fill_manual(
      values = c("not OSA" = "#2166ac", "OSA" = "#d6604d")
    ),
    ggplot2::scale_colour_manual(
      values = c("not OSA" = "#2166ac", "OSA" = "#d6604d")
    )
  )
}

# -----------------------------------------------------------------------------
# Build a single full DESeq2 object across ALL samples (needed for both plots)
# -----------------------------------------------------------------------------

dds_full <- DESeq2::DESeqDataSetFromMatrix(
  countData = countdata,
  colData   = metadata,
  design    = ~ BMI_scaled + Gender + Age_scaled + OSA
)


# Load significant genes from previous OSA analysis and keep only DUSP genes
osa_siggenes <- read.csv(file.path(dataDir, "processed_data/OSAsiggenes.csv"),
                         stringsAsFactors = FALSE)
# =============================================================================
# A) VST-normalised expression
# =============================================================================

vsd_full <- DESeq2::vst(dds_full, blind = TRUE)

# 2. Identify which of those genes actually exist in the VST object
siggenes <- osa_siggenes$name
valid_genes <- siggenes[siggenes %in% rownames(vsd_full)]
valid_genes <- setdiff(valid_genes, "XIST")

atypical_dusp_genes <- c(
  "DUSP11", "DUSP12", "DUSP13A", "DUSP13B", "DUSP14", 
  "DUSP15", "DUSP18", "DUSP19", "DUSP21", "DUSP22", 
  "DUSP23", "DUSP26", "DUSP27", "DUSP28"
)
#valid_genes <- c("DUSP1", "DUSP3", "DUSP11", "DUSP12", "DUSP18", "DUSP19", "DUSP21", "DUSP22", "DUSP23", "DUSP28")
valid_genes <- intersect(atypical_dusp_genes, rownames(dds_full))


# 3. Check if you lost a lot of genes (Optional but recommended for a Resource paper)
message(paste("Original sig genes:", length(osa_siggenes)))
message(paste("Genes found in VST:", length(valid_genes)))

# 4. Subset safely
vst_mat <- SummarizedExperiment::assay(vsd_full)[valid_genes, , drop = FALSE]

plot_df_vst <- as.data.frame(t(vst_mat)) %>%
  tibble::rownames_to_column("sample_id") %>%
  tidyr::pivot_longer(
    cols      = tidyr::all_of(valid_genes),
    names_to  = "gene",
    values_to = "VST_expression"
  ) %>%
  dplyr::left_join(
    metadata %>% dplyr::select(id, OSA, Adult),
    by = c("sample_id" = "id")
  ) %>%
  dplyr::mutate(
    OSA   = recode_osa(OSA),
    Adult = recode_adult(Adult)
  )

p_vst <- ggplot2::ggplot(
  plot_df_vst,
  ggplot2::aes(x = OSA, y = VST_expression)
) +
  dusp_layers() +
  ggh4x::facet_grid2(
    Adult ~ gene,
    scales      = "free_y",
    independent = "y"
  ) +
  ggplot2::labs(
    title = "Gene expression - VST-normalised counts",
    y     = "VST-normalised expression"
  ) +
  dusp_theme()

ggplot2::ggsave(
  file.path(resultsDir, "DUSP_boxplots_VST.png"),
  plot   = p_vst,  
  width  = 20,   # scales with gene count
  height = 6,
  dpi    = 150,
)
p_vst





# =============================================================================
# DUSP gene expression — heatmap of log2FC (OSA vs not OSA)
#
# log2FC sign convention (matching DESeq2 result_name = "OSA_1_vs_0"):
#   positive = higher in OSA
#   negative = lower in OSA
#
# Faceting: Adult / Pediatric  (separate heatmap panels, same gene set)
# =============================================================================

# -----------------------------------------------------------------------------
# 1.  Build per-group log2FC from the DESeq2 objects already fitted in the
#     main loop.  We re-run results() for each group rather than reading the
#     CSV, so the values are guaranteed to match the filtered dds objects.
# -----------------------------------------------------------------------------

extract_log2fc <- function(counts_sub, meta_sub, group_label) {
  
  dds_h <- DESeq2::DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData   = meta_sub,
    design    = ~ BMI_scaled + Gender + Age_scaled + OSA,
  )
  
  #min_s <- min(table(meta_sub$OSA))
  #dds_h <- dds_h[rowSums(DESeq2::counts(dds_h) >= 10) >= min_s, ]
  dds_h <- DESeq2::DESeq(dds_h,
                         minReplicatesForReplace = Inf,
                         parallel  = TRUE,
                         fitType   = "local",
                         betaPrior = FALSE)
  available_results <- resultsNames(dds_h)
  if (!"OSA_1_vs_0" %in% available_results) {
    stop("Expected 'OSA_1_vs_0' not found. Available: ",
         paste(available_results, collapse = ", "))
  }
  
  res_h <- DESeq2::results(dds_h,
                           name = "OSA_1_vs_0")
  
  res_df <- as.data.frame(res_h) %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::filter(gene %in% valid_genes) %>%
    dplyr::mutate(
      group = group_label,
      padj  = dplyr::if_else(is.na(padj), 1, padj)
    ) %>%
    dplyr::select(gene, log2FoldChange, padj, group)
  
  return(res_df)
}

# Re-use the adult / pediatric split already defined in the main loop
lfc_list <- list()

for (group in names(groups)) {
  
  adult_val  <- groups[[group]]
  meta_sub   <- metadata[metadata$Adult == adult_val, ]
  counts_sub <- countdata[, colnames(countdata) %in% meta_sub$id, drop = FALSE]
  meta_sub   <- meta_sub[match(colnames(counts_sub), meta_sub$id), ]
  rownames(meta_sub) <- meta_sub$id
  
  lfc_list[[group]] <- extract_log2fc(counts_sub, meta_sub,
                                      group_label = ifelse(adult_val == "Adult",
                                                           "Adult", "Pediatric"))
}

heatmap_df <- dplyr::bind_rows(lfc_list) %>%
  dplyr::mutate(
    group      = factor(group, levels = c("Adult", "Pediatric")),
    gene       = factor(gene,  levels = rev(valid_genes)),   # top-to-bottom order
    sig_label  = dplyr::case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ ""
    )
  )

# Symmetric colour limits so 0 maps to white
lfc_abs_max <- max(abs(heatmap_df$log2FoldChange), na.rm = TRUE)
lfc_limit   <- ceiling(lfc_abs_max * 10) / 10   # round up to 1 d.p.

# -----------------------------------------------------------------------------
# 2.  Plot
# -----------------------------------------------------------------------------

p_heatmap <- ggplot2::ggplot(
  heatmap_df,
  ggplot2::aes(x = group, y = gene, fill = log2FoldChange)
) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
  ggplot2::geom_text(
    ggplot2::aes(label = sig_label),
    size   = 4.5,
    colour = "grey20",
    vjust  = 0.75
  ) +
  ggplot2::scale_fill_gradient2(
    low      = "#2166ac",
    mid      = "white",
    high     = "#d6604d",
    midpoint = 0,
    limits   = c(-lfc_limit, lfc_limit),
    name     = "log2FC\n(OSA vs not OSA)"
  ) +
  ggplot2::facet_wrap(~ group, scales = "free_x") +
  ggplot2::labs(
    title    = "DUSP gene log2 fold-change - OSA vs not OSA",
    subtitle = "Positive = higher in OSA  |  * p<0.05  ** p<0.01  *** p<0.001 (BH-adjusted)",
    x        = NULL,
    y        = NULL
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold", hjust = 0.5),
    plot.subtitle    = ggplot2::element_text(hjust = 0.5, size = 10,
                                             colour = "grey40"),
    strip.text       = ggplot2::element_text(face = "bold", size = 12),
    axis.text.x      = ggplot2::element_blank(),
    axis.ticks.x     = ggplot2::element_blank(),
    axis.text.y      = ggplot2::element_text(size = 11, face = "italic"),
    legend.title     = ggplot2::element_text(size = 10),
    panel.grid       = ggplot2::element_blank()
  )

ggplot2::ggsave(
  file.path(resultsDir, "DUSP_heatmap_log2FC.png"),
  plot   = p_heatmap,
  width  = 7,
  height = max(3, length(valid_genes) * 0.55 + 2),  # scales with gene count
  dpi    = 150
)

p_heatmap



# =============================================================================
# DUSP gene expression — heatmap of log2FC (OSA vs not OSA)
#
# log2FC calculated directly from VST-normalised counts:
#   log2FC = mean(VST | OSA=1) - mean(VST | OSA=0)
#   positive = higher in OSA
#   negative = lower in OSA
#
# Significance tested with a Wilcoxon rank-sum test per gene per group.
# Faceting: Adult / Pediatric
# =============================================================================

# -----------------------------------------------------------------------------
# 1.  Compute VST on all samples combined (blind = TRUE)
# -----------------------------------------------------------------------------

dds_heat <- DESeq2::DESeqDataSetFromMatrix(
  countData = countdata,
  colData   = metadata,
  design    = ~ 1
)

vst_heat <- DESeq2::vst(dds_heat, blind = TRUE)
vst_mat  <- SummarizedExperiment::assay(vst_heat)

# Restrict to the genes of interest
genes_present <- intersect(valid_genes, rownames(vst_mat))
if (length(genes_present) == 0) stop("None of valid_genes found in VST matrix.")
vst_sub <- vst_mat[genes_present, , drop = FALSE]

# -----------------------------------------------------------------------------
# 2.  Calculate log2FC and Wilcoxon p-value per gene per Adult/Pediatric group
# -----------------------------------------------------------------------------

compute_lfc <- function(vst_sub, metadata, adult_val, group_label) {
  
  # Samples belonging to this group
  sample_ids <- metadata$id[metadata$Adult == adult_val]
  sample_ids <- intersect(sample_ids, colnames(vst_sub))
  
  sub_mat  <- vst_sub[, sample_ids, drop = FALSE]
  sub_meta <- metadata[metadata$id %in% sample_ids, ]
  sub_meta <- sub_meta[match(colnames(sub_mat), sub_meta$id), ]
  
  osa_samples    <- sub_meta$id[as.character(sub_meta$OSA) == "1"]
  nonosa_samples <- sub_meta$id[as.character(sub_meta$OSA) == "0"]
  
  purrr::map_dfr(rownames(sub_mat), function(gene) {
    
    osa_vals    <- sub_mat[gene, osa_samples]
    nonosa_vals <- sub_mat[gene, nonosa_samples]
    
    # Difference on VST scale: positive means higher in OSA
    lfc <- mean(osa_vals, na.rm = TRUE) - mean(nonosa_vals, na.rm = TRUE)
    
    # Wilcoxon rank-sum test (two-sided)
    wt  <- wilcox.test(osa_vals, nonosa_vals, exact = FALSE)
    
    data.frame(
      gene           = gene,
      log2FoldChange = lfc,
      pval           = wt$p.value,
      group          = group_label,
      stringsAsFactors = FALSE
    )
  })
}

lfc_list <- list(
  adult     = compute_lfc(vst_sub, metadata, adult_val = "Adult", group_label = "Adult"),
  pediatric = compute_lfc(vst_sub, metadata, adult_val = "Pediatric", group_label = "Pediatric")
)

heatmap_df <- dplyr::bind_rows(lfc_list) %>%
  # BH correction applied within each group independently
  dplyr::group_by(group) %>%
  dplyr::mutate(padj = p.adjust(pval, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    group     = factor(group, levels = c("Adult", "Pediatric")),
    gene      = factor(gene,  levels = rev(genes_present)),
    sig_label = dplyr::case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ ""
    )
  )

# Symmetric colour limits so 0 maps exactly to white
lfc_limit <- ceiling(max(abs(heatmap_df$log2FoldChange), na.rm = TRUE) * 10) / 10

# -----------------------------------------------------------------------------
# 3.  Plot
# -----------------------------------------------------------------------------

p_heatmap <- ggplot2::ggplot(
  heatmap_df,
  ggplot2::aes(x = group, y = gene, fill = log2FoldChange)
) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
  ggplot2::geom_text(
    ggplot2::aes(label = sig_label),
    size   = 4.5,
    colour = "grey20",
    vjust  = 0.75
  ) +
  ggplot2::scale_fill_gradient2(
    low      = "#2166ac",
    mid      = "white",
    high     = "#d6604d",
    midpoint = 0,
    limits   = c(-lfc_limit, lfc_limit),
    name     = "log2FC\n(OSA vs not OSA)"
  ) +
  ggplot2::facet_wrap(~ group, scales = "free_x") +
  ggplot2::labs(
    title    = "DUSP gene log2 fold-change - OSA vs not OSA",
    subtitle = "Log2 ratio of VST means  |  Wilcoxon BH-adjusted: * p<0.05  ** p<0.01  *** p<0.001",
    x        = NULL,
    y        = NULL
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    plot.title     = ggplot2::element_text(face = "bold", hjust = 0.5),
    plot.subtitle  = ggplot2::element_text(hjust = 0.5, size = 10, colour = "grey40"),
    strip.text     = ggplot2::element_text(face = "bold", size = 12),
    axis.text.x    = ggplot2::element_blank(),
    axis.ticks.x   = ggplot2::element_blank(),
    axis.text.y    = ggplot2::element_text(size = 11, face = "italic"),
    legend.title   = ggplot2::element_text(size = 10),
    panel.grid     = ggplot2::element_blank()
  )

ggplot2::ggsave(
  file.path(resultsDir, "DUSP_heatmap_log2FC_noDESeq2.png"),
  plot   = p_heatmap,
  width  = 7,
  height = max(3, length(genes_present) * 0.55 + 2),
  dpi    = 150
)

p_heatmap



# =============================================================================
# B) log2(raw counts + 1)
# =============================================================================

# Pull DUSP rows directly from the raw count matrix (no DESeq2 object needed)
log2_mat <- log2(
  countdata[valid_genes, , drop = FALSE] + 1
)

plot_df_log2 <- as.data.frame(t(log2_mat)) %>%
  tibble::rownames_to_column("sample_id") %>%
  tidyr::pivot_longer(
    cols      = tidyr::all_of(valid_genes),
    names_to  = "gene",
    values_to = "log2_counts"
  ) %>%
  dplyr::left_join(
    metadata %>% dplyr::select(id, OSA, Adult),
    by = c("sample_id" = "id")
  ) %>%
  dplyr::mutate(
    OSA   = recode_osa(OSA),
    Adult = recode_adult(Adult)
  )

# -----------------------------------------------------------------------------
# Mann-Whitney (Wilcoxon rank-sum) per gene x Adult group, BH-corrected
# -----------------------------------------------------------------------------

mw_stats <- plot_df_log2 %>%
  dplyr::group_by(Adult, gene) %>%
  dplyr::summarise(
    pval = wilcox.test(
      log2_counts[OSA == "OSA"],
      log2_counts[OSA == "not OSA"],
      exact = FALSE
    )$p.value,
    # Place label just above the highest observed value in each panel
    y_pos = max(log2_counts, na.rm = TRUE) * 1.05,
    .groups = "drop"
  ) %>%
  # BH correction across all gene x group combinations
  dplyr::mutate(
    padj      = p.adjust(pval, method = "BH"),
    sig_label = dplyr::case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ "ns"
    )
  )

p_log2 <- ggplot2::ggplot(
  plot_df_log2,
  ggplot2::aes(x = OSA, y = log2_counts)
) +
  dusp_layers() +
  ggh4x::facet_grid2(
    Adult ~ gene,
    scales      = "free_y",
    independent = "y"
  ) +
  ggplot2::labs(
    title    = "DUSP gene expression - log2(counts + 1)",
    subtitle = "",
    y        = "log2(counts + 1)"
  ) +
  dusp_theme() +
  ggplot2::theme(
    plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 9, colour = "grey40")
  )

ggplot2::ggsave(
  file.path(resultsDir, "DUSP_boxplots_log2counts.png"),
  plot   = p_log2,
  width  = max(4, length(valid_genes) * 2.2),
  height = 7,
  dpi    = 300
)
p_log2




transposed_log2_dusps <- as.data.frame(t(log2_mat))
transposed_log2_dusps$oAHI <- metadata$oAHI
transposed_log2_dusps$Adult <- metadata$Adult
transposed_log2_dusps$OSA <- metadata$OSA

library(dplyr)
library(tidyr)
library(ggplot2)

plot_df <- transposed_log2_dusps %>%
  dplyr::filter(as.character(Adult) == "Adult") %>%
  tidyr::pivot_longer(
    cols = -c(oAHI, Adult, OSA),
    names_to = "Feature",
    values_to = "Value"
  ) %>%
  dplyr::mutate(
    OSA = factor(as.character(OSA), levels = c("0", "1"), labels = c("Not OSA", "OSA"))
  )

cor_df <- plot_df %>%
  dplyr::group_by(Feature) %>%
  dplyr::summarise(
    rho = suppressWarnings(cor(oAHI, Value, method = "spearman", use = "complete.obs")),
    p_value = suppressWarnings(cor.test(oAHI, Value, method = "spearman", exact = FALSE)$p.value),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    label = paste0(
      "Spearman rho: ", sprintf("%.2f", rho), "\n",
      "p-value: ", sprintf("%.4f", p_value)
    ),
    x = Inf,
    y = Inf
  )

vline_df <- plot_df %>%
  dplyr::group_by(Feature) %>%
  dplyr::summarise(
    y = mean(range(Value, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    x = 5,
    label = "Obstructive sleep Apnea threshold"
  )

p_log2_scatter <- ggplot(plot_df, aes(x = oAHI, y = Value, color = OSA, shape = OSA)) +
  geom_vline(xintercept = 5, color = "red", linetype = "dashed", linewidth = 0.8) +
  geom_point(size = 2.8, alpha = 0.95) +
  geom_text(
    data = cor_df,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 1.1,
    vjust = 1.4,
    size = 3.8,
    color = "black"
  ) +
  geom_text(
    data = vline_df,
    aes(x = 7, y = y, label = label),
    inherit.aes = FALSE,
    angle = 90,
    color = "red",
    size = 2.5,
    vjust = -0.2
  ) +
  facet_wrap(~Feature, scales = "free_y", ncol = 4) +
  scale_color_manual(values = c("Not OSA" = "black", "OSA" = "black")) +
  scale_shape_manual(values = c("Not OSA" = 16, "OSA" = 17)) +
  labs(
    x = "oAHI",
    y = "Log2 Normalised Counts",
    color = "OSA",
    shape = "OSA",
    title = "DUSP correlation to AHI"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.background = element_rect(fill = "grey85", color = "grey40"),
    strip.text = element_text(face = "plain", size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.35),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

p_log2_scatter

ggplot2::ggsave(
  file.path(resultsDir, "DUSP_scatterplots_log2counts.png"),
  plot   = p_log2_scatter,
  width  = 20,
  height = 12,
  dpi    = 300
)

