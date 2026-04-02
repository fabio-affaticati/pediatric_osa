# =============================================================================
# noct_hypoxia.R
# Author: fabio-affaticati (2024)
#
# Differential gene expression analysis of nocturnal hypoxia / OSA cohort.
#
# Research questions:
#   1) DEGs associated with T0_OSA          (categorical predictor)
#   2) DEGs associated with T0_oAHI         (continuous predictor)
#
# Pipeline overview:
#   1.  Load & merge multi-run read-count tables
#   2.  QC: library sizes, logCPM density, outlier detection
#   3.  Batch-effect detection (PCA) and library-size comparison
#   4.  Metadata correlation plots (AHI vs clinical variables)
#   5.  DUSP logistic regression (repeated cross-validation)
#   6.  DESeq2: OSA categorical model  → volcano, GO enrichment, gene plots
#   7.  DESeq2: oAHI continuous model  → volcano, GO enrichment, DUSP21 plot
# =============================================================================

library(stringr)
library(data.table)
library(ggplot2)
library(ggrepel)
library(edgeR)
library(dplyr)
library(gridExtra)
library(ggstatsplot)
library(DESeq2)
library(ggpubr)
library(enrichplot)
library(org.Hs.eg.db)
library(clusterProfiler)
library(EnhancedVolcano)
library(caret)
library(pROC)

source("src/utils/tools.R")
options(ggrepel.max.overlaps = Inf)


# =============================================================================
# 0.  Directory setup
# =============================================================================

dataDir      <- file.path(getwd(), "data/")
plotsDir     <- file.path(getwd(), "plots/")
processedDir <- file.path(dataDir, "processed_data/")

create_directories(c(plotsDir, processedDir))


# =============================================================================
# 1.  Load and merge read-count data
# =============================================================================

# Raw count tables (drop empty trailing column) and gene reference
run1 <- read.table(file.path(dataDir, "readcount/readcounts_210602.txt"),
                   sep = "\t", header = TRUE, row.names = 1)[, -161]
run2 <- read.table(file.path(dataDir, "readcount/readcounts_210603.txt"),
                   sep = "\t", header = TRUE, row.names = 1)[, -161]
gene <- read.delim(file.path(dataDir, "readcount/genes.txt"),
                   header = TRUE, sep = "\t", row.names = 1)

# Merge the two runs; fill any missing entries with 0
countdata                   <- merge(run1, run2, by = 0, all = TRUE)
rownames(countdata)         <- countdata[, 1]
countdata                   <- countdata[, -1]
countdata[is.na(countdata)] <- 0

# Extract compact sample IDs  (format: "<donor>_<timepoint>")
name <- str_extract(colnames(countdata), "\\d+_T\\d")

# Aggregate counts across sequencing lanes by summing per sample
tcountdata        <- transpose(countdata)
tcountdata$name   <- name
tcountdata_merge  <- aggregate(. ~ name, FUN = sum, tcountdata)
samples           <- tcountdata_merge[, 1]
tcountdata_merge  <- tcountdata_merge[, -1]

countdata_merge           <- transpose(tcountdata_merge)
colnames(countdata_merge) <- samples
rownames(countdata_merge) <- rownames(countdata)

# Remove the first 3 non-gene rows (alignment summary rows)
countdata_merge <- countdata_merge[4:nrow(countdata_merge), ]

# Remove hemoglobin genes (potential contamination)
hb_rows         <- gene[grep("hemoglobin", gene$description, ignore.case = TRUE), ]
hb_rows         <- hb_rows[grepl("^HB", hb_rows$name, ignore.case = TRUE), ]
countdata_merge <- countdata_merge[
  !rownames(countdata_merge) %in% intersect(rownames(countdata_merge), rownames(hb_rows)), ]


# =============================================================================
# 2.  QC: library sizes and logCPM density filtering
# =============================================================================

plot_library_sizes(countdata_merge, plotsDir)

# Removes lowly-expressed genes and returns filtered count matrix
countdata_merge_filtered <- density_plot_logcpm(countdata_merge, plotsDir)


write.csv(countdata_merge_filtered,
          file.path(processedDir, "merged_reads.csv"), row.names = TRUE)
countdata_merge_filtered <- read.csv(
  file.path(processedDir, "merged_reads.csv"), row.names = 1)

# read.csv prefixes numeric column names with "X"; strip that prefix
colnames(countdata_merge_filtered) <- sub("^X", "", colnames(countdata_merge_filtered))

gene <- read.delim(file.path(dataDir, "readcount/genes.txt"),
                   header = TRUE, sep = "\t", row.names = 1)


# =============================================================================
# 3.  Build metadata (coldata)
# =============================================================================

donor <- str_extract(colnames(countdata_merge_filtered), "^\\d+")
time  <- str_extract(colnames(countdata_merge_filtered), "T\\d+$")

sampledata <- read.table(file.path(dataDir, "samples.csv"),
                         header = TRUE, sep = "\t", row.names = 1)
meta       <- read.table(file.path(dataDir, "meta.txt"),
                         header = TRUE, sep = "\t")
meta$ID  <- as.factor(meta$ID)
meta$Sex <- as.factor(meta$Sex)

coldata <- merge(sampledata, meta, by.x = 1, by.y = "ID", sort = FALSE)
rownames(coldata) <- rownames(sampledata)

# Factor encoding and z-score standardisation of continuous covariates
coldata$BMI_group   <- as.factor(coldata$BMI_group)
coldata$T0_Puberty  <- as.factor(coldata$T0_Puberty)
coldata$T0_OSA      <- as.factor(coldata$T0_OSA)
coldata$T0_BMI_z    <- scale(coldata$T0_BMI)[, 1]
coldata$T0_Age_z    <- scale(coldata$T0_Age)[, 1]


# =============================================================================
# 4.  Subset to baseline (T0) and remove outlier samples
# =============================================================================

dataset1 <- countdata_merge_filtered[, coldata$time == "T0"]
coldata1 <- coldata[coldata$time == "T0", ]

# T0_ODI: number of oxygen-desaturation events (≥X%) per hour of sleep
coldata1$T0_ODI

# Inspect per-sample expression before outlier removal
outlier_boxplot_detect(dataset1,
                       file.path(plotsDir, "gene_exp_beforeoutliers.png"),
                       "LogCPM expression before outliers removal")

# Drop confirmed low-quality / outlier donors (3035, 3041)
keep     <- !coldata1$donor %in% c(3035, 3041)
dataset1 <- dataset1[, keep]
coldata1 <- coldata1[keep, ]

outlier_boxplot_detect(dataset1,
                       file.path(plotsDir, "gene_exp_afteroutliers.png"),
                       "LogCPM expression after outliers removal")


# =============================================================================
# 5.  Batch-effect detection and clinical correlations
# =============================================================================

pca_df           <- plot_pca_batcheffect(dataset1, coldata1, plotsDir)
coldata1$batch   <- pca_df$batch

plot_library_sizes_test(dataset1, pca_df, plotsDir)

correlation_tests(coldata1,
                  c("T0_BMI", "T0_Age", "T0_Waist", "T0_Glucose", "T0_Insulin"),
                  plotsDir)


# =============================================================================
# 6.  DUSP logistic regression (repeated 3-fold cross-validation)
# =============================================================================

# ---- Prepare VST-normalised DUSP expression matrix ----
coldata1$T0_BMI_scaled <- scale(coldata1$T0_BMI)[, 1]

dds_vst <- DESeqDataSetFromMatrix(
  countData = dataset1,
  colData   = coldata1,
  design    = ~ batch + Sex + T0_Age_z + T0_BMI_scaled
)
vsd <- assay(DESeq2::vst(dds_vst, blind = FALSE))

# Subset to DUSP genes and transpose for modelling
dusps <- merge(data.frame(vsd), gene, by = 0, all = FALSE) %>%
  filter(grepl("DUSP", name)) %>%
  { rownames(.) <- .$name; . } %>%
  select(-c(Row.names, Dbxref, HGNC, name, description, genebank, start, stop)) %>%
  t() %>%
  as.data.frame()

dusps$T0_OSA <- factor(coldata1$T0_OSA, levels = c(0, 1), labels = c("No", "Yes"))

# ---- Cross-validation setup ----
set.seed(42)
cv_control <- trainControl(
  method          = "repeatedcv",
  number          = 3,
  repeats         = 10,
  classProbs      = TRUE,
  savePredictions = "final",
  summaryFunction = twoClassSummary
)

# ---- Fit models ----
model_all    <- train(T0_OSA ~ DUSP3 + DUSP11 + DUSP12 + DUSP18 + DUSP19 +
                        DUSP21 + DUSP22 + DUSP23 + DUSP28,
                      data = dusps, method = "glm", family = "binomial",
                      trControl = cv_control, metric = "ROC")

model_d21_23 <- train(T0_OSA ~ DUSP23 + DUSP21,
                      data = dusps, method = "glm", family = "binomial",
                      trControl = cv_control, metric = "ROC")

model_d1     <- train(T0_OSA ~ DUSP1,
                      data = dusps, method = "glm", family = "binomial",
                      trControl = cv_control, metric = "ROC")

model_d21    <- train(T0_OSA ~ DUSP21,
                      data = dusps, method = "glm", family = "binomial",
                      trControl = cv_control, metric = "ROC")

# ---- Combine per-fold ROC AUC values ----
roc_values <- bind_rows(
  model_all$resample    %>% select(Resample, ROC) %>% mutate(Model = "Atypical DUSPs"),
  model_d21_23$resample %>% select(Resample, ROC) %>% mutate(Model = "DUSP21 & DUSP23"),
  model_d1$resample     %>% select(Resample, ROC) %>% mutate(Model = "DUSP1 Only"),
  model_d21$resample    %>% select(Resample, ROC) %>% mutate(Model = "DUSP21 Only")
)

model_colors <- c(
  "Atypical DUSPs"  = "#D55E00",
  "DUSP21 & DUSP23" = "#0072B2",
  "DUSP1 Only"      = "purple3",
  "DUSP21 Only"     = "#009E73"
)

# Boxplot with manual color fill
p_box <- ggplot(roc_values, aes(x = Model, y = ROC, fill = Model)) +
  geom_boxplot(outlier.color = "red", outlier.size = 2, width = 0.4) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "black", linewidth = 1) +
  scale_fill_manual(values = model_colors) +
  labs(title = "Comparison of ROC AUC Values Across Models",
       x = "Model", y = "ROC AUC") +
  theme_bw() +
  theme(axis.title    = element_text(size = 16),
        axis.text     = element_text(size = 14),
        plot.title    = element_text(size = 18, face = "bold"),
        legend.position = "none",
        axis.text.x   = element_text(angle = 45, hjust = 1))

# Swarm + boxplot with pairwise Wilcoxon comparisons
model_comparisons <- list(
  c("DUSP21 & DUSP23", "DUSP21 Only"),
  c("DUSP1 Only",      "DUSP21 & DUSP23"),
  c("Atypical DUSPs",  "DUSP1 Only"),
  c("DUSP1 Only",      "DUSP21 Only"),
  c("Atypical DUSPs",  "DUSP21 & DUSP23"),
  c("Atypical DUSPs",  "DUSP21 Only")
)

p_swarm <- ggplot(roc_values, aes(x = Model, y = ROC)) +
  geom_boxplot(alpha = 0.4, width = 0.4) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "darkred", linewidth = 1) +
  geom_jitter(position = position_jitter(0.2), size = 3, alpha = 0.7) +
  stat_compare_means(method = "wilcox", paired = TRUE,
                     comparisons = model_comparisons,
                     label = "p.signif", p.adjust.method = "BH", size = 7) +
  scale_y_continuous(limits = c(0.3, 1.5),
                     breaks = seq(0, 1, by = 0.1),
                     labels = scales::label_number()) +
  labs(title = "Repeated Cross Validation ROC AUC Values",
       x = "Model", y = "ROC AUC") +
  theme_bw() +
  theme(axis.title    = element_text(size = 16),
        axis.text     = element_text(size = 14),
        plot.title    = element_text(size = 18, face = "bold"),
        legend.position = "none",
        axis.text.x   = element_text(angle = 45, hjust = 1))

print(p_swarm)
ggsave(file.path(plotsDir, "roc_auc_swarm_boxplot_comparison_adjusted.png"),
       p_swarm, scale = 1, width = 8, height = 10)

# ---- ROC curves: full DUSP panel vs DUSP21 alone ----
make_roc_df <- function(model, label) {
  roc_obj <- roc(dusps$T0_OSA, predict(model, dusps, type = "prob")[, "Yes"],
                 levels = c("No", "Yes"))
  data.frame(
    Specificity = rev(roc_obj$specificities),
    Sensitivity = rev(roc_obj$sensitivities),
    Model       = label
  )
}

roc_data <- rbind(
  make_roc_df(model_all, "Atypical DUSPS"),
  make_roc_df(model_d21, "DUSP21 Only")
)

p_roc <- ggplot(roc_data, aes(x = 1 - Specificity, y = Sensitivity, color = Model)) +
  geom_line(linewidth = 1.5) +
  geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1, linetype = "Baseline"),
               color = "black") +
  scale_linetype_manual(name = "Reference", values = "dashed",
                        labels = "Random Classifier") +
  scale_color_manual(values = c("Atypical DUSPS" = "#D55E00",
                                "DUSP21 Only"    = "#0072B2")) +
  labs(title = "ROC Curves for CV Logistic Regression Models",
       x = "1 - Specificity (False Positive Rate)",
       y = "Sensitivity (True Positive Rate)") +
  theme_bw() +
  theme(axis.title    = element_text(size = 14),
        axis.text     = element_text(size = 12),
        legend.title  = element_blank(),
        legend.text   = element_text(size = 12),
        plot.title    = element_text(size = 16, face = "bold"),
        legend.position = "right")

print(p_roc)
ggsave(file.path(plotsDir, "roc_curves_dusps.png"), p_roc, scale = 1,
       width = 8, height = 6)


# =============================================================================
# 7.  DESeq2: categorical OSA model
# =============================================================================

coldata1$T0_BMI_scaled <- scale(coldata1$T0_BMI)[, 1]

dds_osa <- DESeqDataSetFromMatrix(
  countData = dataset1,
  colData   = coldata1,
  design    = ~ T0_OSA + batch + Sex + T0_Age_z + T0_BMI_scaled
)
dds_osa <- DESeq(dds_osa, minReplicatesForReplace = Inf, parallel = TRUE,
                 fitType = "local", betaPrior = FALSE)

resultsNames(dds_osa)
res_osa <- results(dds_osa, contrast = c("T0_OSA", "1", "0"),
                   cooksCutoff = FALSE, independentFiltering = FALSE)
plotMA(res_osa, ylim = c(-3, 3))

res_osa$padj[is.na(res_osa$padj)] <- 1

# ---- DUSP gene results ----
dusps_osa <- merge(data.frame(res_osa), gene, by = 0, all = FALSE) %>%
  filter(grepl("DUSP", name))
write.csv(dusps_osa, file.path(processedDir, "OSAdusps.csv"),
          quote = FALSE, row.names = FALSE)

# ---- Housekeeping gene expression ----
allgenes_osa <- merge(data.frame(res_osa), gene, by = 0, all = FALSE)
rownames(allgenes_osa) <- allgenes_osa$Row.names
allgenes_osa %>%
  filter(name %in% c("GAPDH", "ACTB", "B2M", "RPLP9")) %>%
  arrange(log2FoldChange) %>%
  write.csv(file.path(processedDir, "housekeeping_expression.csv"),
            quote = FALSE, row.names = FALSE)

# ---- Significant DEGs ----
siggenes_osa <- merge(data.frame(res_osa[res_osa$padj < 0.05, ]),
                      gene, by = 0, all = FALSE)
rownames(siggenes_osa) <- siggenes_osa$Row.names
write.csv(siggenes_osa[order(siggenes_osa$log2FoldChange), ],
          file.path(processedDir, "OSAsiggenes.csv"), quote = FALSE, row.names = FALSE)

background <- merge(data.frame(res_osa), gene, by = 0, all = FALSE)
go_enrichment(siggenes_osa, background, "OSA_dotplot", plotsDir)

# ---- Top 4 down-regulated genes: OSA group comparison ----
norm_counts_osa <- log2(counts(dds_osa, normalized = TRUE) + 1)

neg_genes_osa <- siggenes_osa %>%
  filter(log2FoldChange < 0) %>%
  arrange(log2FoldChange)

top4_counts <- norm_counts_osa[rownames(neg_genes_osa)[1:4], ]
rownames(top4_counts) <- neg_genes_osa$name[1:4]

plot_df_osa <- as.data.frame(t(top4_counts)) %>%
  mutate(T0_OSA  = coldata1$T0_OSA,
         Sex     = coldata1$Sex,
         batch   = coldata1$batch,
         T0_oAHI = coldata1$T0_oAHI) %>%
  reshape2::melt(id.vars = c("T0_OSA", "T0_oAHI", "Sex", "batch"),
                 variable.name = "series") %>%
  mutate(OSA = ifelse(as.numeric(as.character(T0_OSA)), "OSA", "Not OSA"))

ahi_max_osa <- max(plot_df_osa$value, na.rm = TRUE)

p_neg_osa <- ggplot(plot_df_osa, aes(x = OSA, y = value)) +
  geom_jitter(width = 0.2) +
  geom_boxplot(outlier.shape = NA, varwidth = TRUE, alpha = 0.2, width = 0.15) +
  facet_wrap(~ series, scales = "free_y") +
  stat_compare_means(method = "wilcox.test", aes(label = ..p.signif..),
                     label.y = ahi_max_osa - .2,
                     label.x.npc = "center", size = 5) +
  stat_compare_means(method = "wilcox.test", label = "p.format",
                     label.y = ahi_max_osa + .5,
                     label.x.npc = 0.42, size = 5) +
  labs(title = "Negative Log Fold change genes with OSA",
       x = "OSA", y = "Log2 Normalised Counts") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5))

ggsave(file.path(plotsDir, "neg_OSA_corr_genes.png"), p_neg_osa,
       scale = 1, width = 8, height = 10)

# ---- Volcano plot: OSA ----
matching_osa          <- intersect(rownames(res_osa), rownames(gene))
volcano_osa           <- res_osa[match(matching_osa, rownames(res_osa)), ]
rownames(volcano_osa) <- gene[matching_osa, "name"]

p_vol_osa <- suppressWarnings(
  EnhancedVolcano(volcano_osa,
                  lab        = rownames(volcano_osa),
                  title      = "",
                  subtitle   = "OSA DEG testing",
                  pCutoffCol = "padj", pCutoff = 0.05,
                  FCcutoff   = 1,
                  colAlpha   = 0.5,
                  legendPosition = "right",
                  x = "log2FoldChange", y = "pvalue"
  )
) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  annotate("text",    x =  2,   y = 17, label = "6 months", vjust = 1.5,
           color = "black", size = 5, fontface = 2) +
  annotate("segment", x =  1.5, xend =  3,  y = 17, yend = 17,
           arrow = arrow(type = "closed", length = unit(0.3, "cm")),
           color = "black", linewidth = 1) +
  annotate("text",    x = -2,   y = 17, label = "3 months", vjust = 1.5,
           color = "black", size = 5, fontface = 2) +
  annotate("segment", x = -1.5, xend = -3,  y = 8,  yend = 8,
           arrow = arrow(type = "closed", length = unit(0.3, "cm")),
           color = "black", linewidth = 1)

ggsave(file.path(plotsDir, "volcanoplot_OSA.png"), p_vol_osa,
       scale = 1, width = 12, height = 8)


# =============================================================================
# 8.  DESeq2: continuous oAHI model
# =============================================================================

coldata1$T0_oAHI_scaled <- scale(coldata1$T0_oAHI)[, 1]

dds_ahi <- DESeqDataSetFromMatrix(
  countData = dataset1,
  colData   = coldata1,
  design    = ~ batch + Sex + T0_Age_z + T0_BMI_scaled + T0_oAHI_scaled
)
dds_ahi <- DESeq(dds_ahi, minReplicatesForReplace = Inf, parallel = TRUE,
                 fitType = "local")

res_ahi <- results(dds_ahi, cooksCutoff = FALSE, independentFiltering = FALSE)
res_ahi$padj[is.na(res_ahi$padj)] <- 1

# ---- Significant DEGs ----
siggenes_ahi <- merge(data.frame(res_ahi[res_ahi$padj < 0.05, ]),
                      gene, by = 0, all = FALSE)
rownames(siggenes_ahi) <- siggenes_ahi$Row.names

siggenes_ahi %>%
  filter(abs(log2FoldChange) > 0.5) %>%
  select(log2FoldChange, padj, name, description, genebank) %>%
  arrange(log2FoldChange) %>%
  write.csv(file.path(processedDir, "oAHIsiggenes.csv"),
            quote = FALSE, row.names = FALSE)

# ---- Volcano plot: oAHI ----
matching_ahi          <- intersect(rownames(res_ahi), rownames(gene))
volcano_ahi           <- res_ahi[match(matching_ahi, rownames(res_ahi)), ]
rownames(volcano_ahi) <- gene[matching_ahi, "name"]

p_vol_ahi <- suppressWarnings(
  EnhancedVolcano(volcano_ahi,
                  lab        = rownames(volcano_ahi),
                  title      = "",
                  subtitle   = "oAHI DEG testing",
                  pCutoffCol = "padj", pCutoff = 0.05,
                  FCcutoff   = 0.5,
                  colAlpha   = 0.5,
                  xlim       = c(-3, 1.5), ylim = c(0, 12),
                  legendPosition = "right",
                  x = "log2FoldChange", y = "pvalue"
  )
) +
  geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.5) +
  annotate("text",    x =  1,  y = 10, label = "AHI up",   vjust = 1.5,
           color = "black", size = 5, fontface = 2) +
  annotate("segment", x =  .7, xend =  1.5, y = 9, yend = 9,
           arrow = arrow(type = "closed", length = unit(0.3, "cm")),
           color = "black", linewidth = 1) +
  annotate("text",    x = -1,  y = 10, label = "AHI down", vjust = 1.5,
           color = "black", size = 5, fontface = 2) +
  annotate("segment", x = -.7, xend = -1.5, y = 9, yend = 9,
           arrow = arrow(type = "closed", length = unit(0.3, "cm")),
           color = "black", linewidth = 1)

ggsave(file.path(plotsDir, "volcanoplot_continuous.png"), p_vol_ahi,
       scale = 1, width = 12, height = 8)

go_enrichment(siggenes_ahi, background, "OSA_cont_dotplot", plotsDir)

# ---- DUSP21 expression vs oAHI ----
norm_counts_ahi <- log2(counts(dds_ahi, normalized = TRUE) + 1)

neg_genes_ahi <- siggenes_ahi %>%
  filter(log2FoldChange < 0) %>%
  arrange(log2FoldChange)

# Single-gene data frame for DUSP21 (most negative LFC)
plot_df_ahi <- data.frame(DUSP21 = norm_counts_ahi[rownames(neg_genes_ahi)[1], ]) %>%
  mutate(T0_oAHI        = coldata1$T0_oAHI,
         T0_oAHI_scaled = coldata1$T0_oAHI_scaled,
         Sex            = coldata1$Sex,
         batch          = coldata1$batch,
         T0_OSA         = coldata1$T0_OSA,
         Date.library.prep = coldata1$Date.library.prep) %>%
  reshape2::melt(
    id.vars      = c("T0_oAHI", "T0_OSA", "T0_oAHI_scaled",
                     "Sex", "batch", "Date.library.prep"),
    variable.name = "series"
  ) %>%
  mutate(OSA = ifelse(as.numeric(as.character(T0_OSA)), "OSA", "Not OSA"))

# Spearman correlation annotation
cor_res  <- cor.test(plot_df_ahi$T0_oAHI, plot_df_ahi$value,
                     method = "spearman", exact = FALSE)
annot_rho <- paste0("Spearman rho: ", round(cor_res$estimate, 2))
annot_p   <- paste0("p-value: ", format(cor_res$p.value, scientific = FALSE, digits = 4))

p_dusp21 <- ggplot(plot_df_ahi, aes(x = T0_oAHI, y = value, shape = OSA)) +
  geom_point(size = 3) +
  facet_wrap(~ series, scales = "free_y") +
  geom_vline(xintercept = 2, linetype = "dashed", color = "red", linewidth = 1) +
  annotate("text", x = 8,   y = 9,   label = annot_rho, size = 4, color = "black") +
  annotate("text", x = 8,   y = 8.6, label = annot_p,   size = 4, color = "black") +
  annotate("text", x = 2.1, y = 5,
           label = "Obstructive Sleep Apnea threshold",
           angle = 90, vjust = 1.5, color = "red", size = 3) +
  labs(title = "DUSP21 correlation to AHI",
       x = "oAHI", y = "Log2 Normalised Counts") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right",
        plot.title = element_text(hjust = 0.5))

ggsave(file.path(plotsDir, "neg_oAHI_corr_genes.png"), p_dusp21,
       scale = 1, width = 6, height = 6)