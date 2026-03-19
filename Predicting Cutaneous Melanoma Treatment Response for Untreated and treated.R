#---------------------------------------
#Predicting Cutaneous Melanoma Treatment Response from RNA-Seq data
#23-10-2025
#By @ Wafa Alsahly
R.version.string
# Later, to resume work: 
load("D:/Research_Last/1- Wafa_PhD/1- Three studies togather/1- Output of Nextflow for 3 studies/Final/my_workspace.RData")
#---------------------------------------
set.seed(123)

#---------------------------------------
# 1. Install and Load Required Packages
#---------------------------------------
# Install BiocManager if missing
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
# Define package lists
bioc_pkgs <- c("DESeq2", "apeglm", "sva", "Biobase", "rrcov")
cran_pkgs <- c(
  "ggplot2", "tibble", "dplyr", "openxlsx",
  "ggrepel", "tidyr", "factoextra", "FactoMineR", "gridExtra"
)
# Install missing Bioconductor packages
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE))
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
}
# Install missing CRAN packages
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, dependencies = TRUE)
}
# Load all packages quietly
invisible(lapply(c(bioc_pkgs, cran_pkgs), library, character.only = TRUE))
# Verify loaded
cat("[INFO] Loaded packages:\n")
print(sort(c(bioc_pkgs, cran_pkgs)))
#------End---------------------------------
# 1. Install and Load Required Packages
#------End---------------------------------

#---------------------------------------
# 2. Data Loading and Preprocessing
#---------------------------------------
setwd("D:/Research_Last/1- Wafa_PhD/1- Three studies togather/1- Output of Nextflow for 3 studies/Final/")
# Load count data
countData <- read.table("Replicate_All_Edit_salmon.merged.gene_counts.tsv", header = TRUE, sep = "\t", row.names = NULL)
cat("Finished reading countData. Dimensions:", nrow(countData), "rows x", ncol(countData), "columns\n")

countData <- read.table("Replicate_All_Edit_salmon.merged.gene_counts.tsv", header = TRUE, sep = "\t", row.names = NULL)
countData <- countData[!duplicated(countData[[1]]), ]
rownames(countData) <- countData[,1]
countData <- countData[,-1] #remove the genes id columns
cat("Removed duplicated rows. Final dimensions:", dim(countData)[1], "x", dim(countData)[2], "\n")
# Load metaData data
metaData <- read.table("Replicate_Allsamples_metadata.csv", header = TRUE, sep = ",")
metaData <- metaData[!duplicated(metaData[[1]]), ]
rownames(metaData) <- metaData[,1]
metaData <- metaData[,-1]
cat("MetaDataFinal dimensions:", dim(metaData)[1], "x", dim(metaData)[2], "\n")
# Ensure consistent sample names/order and subset to overlap
shared <- intersect(colnames(countData), rownames(metaData))
countData <- countData[, shared]
metaData <- metaData[shared, ]
stopifnot(all(colnames(countData) == rownames(metaData)))

# Prepare coldata and ensure correct factor levels
coldata <- metaData
coldata$condition <- factor(coldata$condition, levels = c("untreated", "treated"))
if ("batch" %in% colnames(coldata)) coldata$batch <- NULL

# Ensure integer matrix
countData <- as.matrix(apply(countData, c(1, 2), as.integer))
cat("  dimensions:", dim(countData)[1], "x", dim(countData)[2], "\n")
#------End---------------------------------
# 2. Data Loading and Preprocessing
#------End---------------------------------

#---------------------------------------
# 3. Filtering Genes
#---------------------------------------
# Keep genes with at least 10 counts in at least 52 samples
keep <- rowSums(countData >= 10) >= 3
countData <- countData[keep, ]
cat(" Filtering Genes countData >= 10) >= 3, dimensions:", dim(countData)[1], "x", dim(countData)[2], "\n")
#---------------------------------------
# 4. DESeq2 Setup and Collapsing Technical Replicates
#---------------------------------------
dds <- DESeqDataSetFromMatrix(countData = countData, colData = coldata, design = ~ condition)
# Collapse by sample only:
# Use  column coldata uniquely identifies the biological sample (e.g., 'patient_no' or 'sample')
colData(dds)$group <- as.character(colData(dds)$sample_id)  # change 'sample' to your real sample ID column as needed
# Add 'run' argument so you see which replicates were collapsed
ddsCollapsed <- collapseReplicates(
  dds,
  groupby = colData(dds)$group,
  run = colnames(dds)
)
dds <- ddsCollapsed  # use collapsed object for all downstream analysis
cat("Number of samples in collapsed dataset:", ncol(dds), "\n")
cat("Sample IDs in collapsed dataset:\n", colnames(dds), "\n")
#Show mapping of collapsed samples
collapsed_names <- colnames(dds)
collapsed_map <- mcols(dds)$oldColumnNames
for(i in seq_along(collapsed_names)) {
  cat("Collapsed sample:", collapsed_names[i], "\n")
  cat("  Contains original technical replicates:", paste(collapsed_map[[i]], collapse = ", "), "\n\n")
}
# 1. Create the combination key with correct column names
metaData$combo <- paste(metaData$patient_no, metaData$treatment_day, sep = "_")
# 2. Print the columns to check result
print(metaData[, c("patient_no", "treatment_day", "combo")])
# 3. Create a grouping key: patient_no + treatment_day
metaData$combo <- paste(metaData$patient_no, metaData$treatment_day, sep = "_")
# 4. Count how many times each group appears
combo_counts <- table(metaData$combo)
# 5. Keep only those groups with >1 row (i.e., actual technical replicates)
replicate_combos <- names(combo_counts)[combo_counts > 1]
# 6. For each such group, print the group and list the treatment_day values (will all be the same, but print all replicates)
for (group in replicate_combos) {
  days <- metaData$treatment_day[metaData$combo == group]
  # Only show unique days for clarity, or show all individual if you want to display true row count
  cat("Technical replicates for group", group, ":", paste(days, collapse = ", "), "\n")
}
# 7. Print the number of replicates per group
total_replicate_samples <- 0
for (group in replicate_combos) {
  this_count <- combo_counts[group]
  total_replicate_samples <- total_replicate_samples + this_count
  cat("Technical replicates for group", group, ":", this_count, "\n")
}
# 8. Print the grand total
cat("Total technical replicate samples across all groups:", total_replicate_samples, "\n")
# 9. Count total number of replicate groups
total_replicate_groups <- length(replicate_combos)
cat("Total number of technical replicate groups:", total_replicate_groups, "\n")
n_collapsed_samples <- length(unique(metaData$combo))
cat("Number of samples after collapsing technical replicates + all other data, collapsed biological samples only:", n_collapsed_samples, "\n")

#------End---------------------------------
# 4. DESeq2 Setup and Collapsing Technical Replicates
#------End---------------------------------

#---------------------------------------
# 5. Create Collapsed Count Matrix and Metadata
#---------------------------------------
# Step 1: Create a combo key in metadata for grouping
metaData$combo <- paste(metaData$patient_no, metaData$treatment_day, sep = "_")
# Step 2: Identify unique biological sample groups
collapsed_groups <- unique(metaData$combo)
# Step 3: Create collapsed metadata (one row per unique group)
collapsed_meta <- metaData[match(collapsed_groups, metaData$combo), ]
rownames(collapsed_meta) <- collapsed_groups
# Step 4: Collapse count data - sum technical replicates for each group
collapsed_count <- sapply(collapsed_groups, function(grp) {
  idx <- which(metaData$combo == grp)
  if (length(idx) == 1) {
    countData[, idx, drop = FALSE]
  } else {
    rowSums(countData[, idx, drop = FALSE])
  }
})
collapsed_count <- as.matrix(collapsed_count)
colnames(collapsed_count) <- collapsed_groups
rownames(collapsed_count) <- rownames(countData)
cat("Collapsed count matrix dimensions:", dim(collapsed_count)[1], "x", dim(collapsed_count)[2], "\n")
# Step 5: Validate dimensions and data
cat("Metadata dimensions:", dim(collapsed_meta)[1], "x", dim(collapsed_meta)[2], "\n")
# Step 6: Convert count data to integer mode
collapsed_count <- round(collapsed_count)
storage.mode(collapsed_count) <- "integer"
# Step 7: Ensure condition column is a factor
collapsed_meta$condition <- factor(collapsed_meta$condition)

#------End---------------------------------
# 5. Create Collapsed Count Matrix and Metadata
#------End---------------------------------

#---------------------------------------
# 6. Create DESeq2 Datasets (Before and After Collapse)
#---------------------------------------
# Original DESeq2 object (before collapsing)
dds <- DESeqDataSetFromMatrix(
  countData = countData,
  colData = metaData,
  design = ~ condition
)
# Collapsed DESeq2 object
dds_collapsed <- DESeqDataSetFromMatrix(
  countData = collapsed_count,
  colData = collapsed_meta,
  design = ~ condition
)
#---------------------------------------
# 6.1 PCA Analysis - Before and After Collapsing Replicates
#---------------------------------------
# Create directories if they don't exist
dir.create("PCA", showWarnings = FALSE)
dir.create("PCA/PCA_109", showWarnings = FALSE)

# -----------------------------
# PCA BEFORE COLLAPSING
# -----------------------------
# -----------------------------
# Check sample alignment
# -----------------------------
# Make sure sample names match between dds and metadata
check_alignment <- all.equal(colnames(dds), rownames(colData(dds)))
print(check_alignment)

if (!isTRUE(check_alignment)) {
  stop("Error: Sample names in DESeq2 object and metadata (colData) do not match.")
}

vsd_before <- vst(dds, blind = FALSE)

# Count samples
num_samples <- ncol(vsd_before)
cat("Number of samples in PCA (before collapsing):", num_samples, "\n")
# Close any leftover devices
graphics.off()
p_before <- plotPCA(vsd_before, intgroup = "condition") +
  ggtitle(paste("PCA - Before Collapsing Replicates (n =", num_samples, ")")) +
  labs(color = "Condition:") +  # rename legend title
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "top",            # move legend to top
    legend.justification = "center",    # center it
    legend.box = "vertical",            # place legend below title
    legend.margin = ggplot2::margin(t = 0, r = 0, b = 5, l = 0),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)    )
pdf("PCA/PCA_109/PCA_BeforeCollapsingReplicates_174.pdf", width = 7, height = 6)
print(p_before) #Print PCA to Console
dev.off()

# -----------------------------
# Scree Plot BEFORE COLLAPSING
# -----------------------------

# vsd_before is already variance-stabilized (VST)
# Select top 500 most variable genes (same as plotPCA)
top500_genes <- order(rowVars(assay(vsd_before)), decreasing = TRUE)[1:500]
expr_top500 <- assay(vsd_before)[top500_genes, ]

# Transpose so samples are rows and genes are columns
expr_t <- t(expr_top500)

# Display number of samples
cat("[INFO] Number of samples in PCA (before collapsing):", nrow(expr_t), "\n")

# Run PCA
pca_obj <- prcomp(expr_t, scale. = FALSE)  # scale=FALSE is standard for VST

# Variance explained (optional info)
eig <- summary(pca_obj)$importance[2, ] * 100
cat("[INFO] Variance explained (PC1-2):", round(eig[1], 2), "%,", round(eig[2], 2), "%\n\n")

# Save Scree Plot to PDF
pdf("PCA/PCA_109/PCA_Eigenvalues_BeforeCollapsingReplicates_174_plotPCA.pdf", width = 7, height = 6)
fviz_eig(pca_obj, addlabels = TRUE, barfill = "steelblue", barcolor = "black") +
  ggtitle("PCA Eigenvalues - Before Collapsing Replicates") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#------End---------------------------------
# 6. Create DESeq2 Datasets (Before and After Collapse)
#------End---------------------------------

#---------------------------------------
# 7. PCA - X70 Patients (Before and After Collapsing Replicates) for Study2
#---------------------------------------

#---------------------------------------
# 7.1 Step 1 - Subset X70 Samples
#---------------------------------------
x70_patients <- grep("^X70_", metaData$patient_no, value = TRUE)
metaData_x70 <- metaData[grep("^X70_", metaData$patient_no), ]
rownames(metaData_x70) <- rownames(metaData)[grep("^X70_", metaData$patient_no)]

# Subset countData accordingly
x70_samples <- rownames(metaData_x70)
countData_x70 <- countData[, x70_samples, drop = FALSE]

# Ensure metadata matches countData columns
metaData_x70 <- metaData_x70[colnames(countData_x70), ]

# Verify dimensions and alignment
stopifnot(identical(colnames(countData_x70), rownames(metaData_x70)))
cat("X70 subset:", dim(countData_x70)[1], "genes x", dim(countData_x70)[2], "samples\n\n")

#---------------------------------------
# 7.2 Step 2 - PCA BEFORE Collapsing Replicates
#---------------------------------------
dds_x70_before <- DESeqDataSetFromMatrix(
  countData = countData_x70,
  colData = metaData_x70,
  design = ~ condition
)
# -----------------------------
# Check sample alignment
# -----------------------------
# Check sample names match between dds and metadata
check_alignment <- all.equal(colnames(dds_x70_before), rownames(colData(dds_x70_before)))
print(check_alignment)

if (!isTRUE(check_alignment)) {
  stop("Error: Sample names in DESeq2 object and metadata (colData) do not match.")
}
vsd_before_x70 <- vst(dds_x70_before, blind = FALSE)

# Count samples
num_samples_before <- ncol(vsd_before_x70)
cat("Number of samples in PCA (before collapsing):", num_samples_before, "\n")

# Close any leftover devices
graphics.off()

pca_before_x70 <- plotPCA(vsd_before_x70, intgroup = "condition") +
  ggtitle(paste("PCA - X70 Patients (Before Collapsing Replicates) (n =", num_samples_before, ")")) +
  labs(color = "Condition") +  # renamed legend title
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "top",
    legend.justification = "center",
    legend.box = "vertical",
    legend.margin = ggplot2::margin(t = 0, r = 0, b = 5, l = 0),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)
  )

pdf("PCA/PCA_70/PCA_BeforeCollapsingReplicates_X70.pdf", width = 7, height = 6)
print(pca_before_x70)
dev.off()

#---------------------------------------
# 7.3 Step 3 - Collapse Technical Replicates
#---------------------------------------
metaData_x70$combo <- paste(metaData_x70$patient_no, metaData_x70$treatment_day, sep = "_")
collapsed_groups_x70 <- unique(metaData_x70$combo)

# Collapse counts by summing technical replicates
collapsed_count_x70 <- sapply(collapsed_groups_x70, function(grp) {
  idx <- which(metaData_x70$combo == grp)
  if (length(idx) == 1) {
    countData_x70[, idx, drop = FALSE]
  } else {
    rowSums(countData_x70[, idx, drop = FALSE])
  }
})
collapsed_count_x70 <- as.matrix(collapsed_count_x70)
colnames(collapsed_count_x70) <- collapsed_groups_x70
rownames(collapsed_count_x70) <- rownames(countData_x70)

# Create matching metadata
collapsed_meta_x70 <- metaData_x70[match(collapsed_groups_x70, metaData_x70$combo), ]
rownames(collapsed_meta_x70) <- collapsed_groups_x70
collapsed_meta_x70$condition <- factor(collapsed_meta_x70$condition)

cat("Collapsed X70:", dim(collapsed_count_x70)[1], "genes x", dim(collapsed_count_x70)[2], "samples\n\n")
cat("Check gene names in collapsed count matrix:", head(rownames(collapsed_count_x70)), "\n")

#---------------------------------------
# 7.4 Step 4 - PCA AFTER Collapsing Replicates
#---------------------------------------
dds_x70_after <- DESeqDataSetFromMatrix(
  countData = collapsed_count_x70,
  colData = collapsed_meta_x70,
  design = ~ condition
)
# -----------------------------
# Check sample alignment
# -----------------------------
# Make sure sample names match between dds and metadata
check_alignment <- all.equal(colnames(dds_x70_after), rownames(colData(dds_x70_after)))
print(check_alignment)

if (!isTRUE(check_alignment)) {
  stop("Error: Sample names in DESeq2 object and metadata (colData) do not match.")
}
vsd_after_x70 <- vst(dds_x70_after, blind = FALSE)

# Count samples
num_samples_after <- ncol(vsd_after_x70)
cat("Number of samples in PCA (after collapsing):", num_samples_after, "\n")

# Close any leftover devices
graphics.off()

pca_after_x70 <- plotPCA(vsd_after_x70, intgroup = "condition") +
  ggtitle(paste("PCA - X70 Patients (After Collapsing Replicates) (n =", num_samples_after, ")")) +
  labs(color = "Condition") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "top",
    legend.justification = "center",
    legend.box = "vertical",
    legend.margin = ggplot2::margin(t = 0, r = 0, b = 5, l = 0),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)
  )

pdf("PCA/PCA_70/PCA_AfterCollapsingReplicates_X70.pdf", width = 7, height = 6)
print(pca_after_x70)
dev.off()

#---------------------------------------
# 7.5 Step 5 - Combine both plots side-by-side and Save PCA Plots
#---------------------------------------
graphics.off()  # closes all open graphics devices

# Display in RStudio
grid.arrange(pca_before_x70, pca_after_x70, ncol = 2)

# Save both PCA plots side by side in a single PDF
pdf("PCA/PCA_70/PCA_Before_After_Comparison_X70.pdf", width = 14, height = 6)
grid.arrange(pca_before_x70, pca_after_x70, ncol = 2)
dev.off()
cat("Saved combined PCA comparison as PCA_Before_After_Comparison_X70.pdf\n")
cat("Summary:\n",
    "Samples before collapsing:", ncol(countData_x70), "\n",
    "Samples after collapsing:", ncol(collapsed_count_x70), "\n",
    "PCA files saved to: PCA/PCA_70/\n")

#------End---------------------------------
# 7. PCA - X70 Patients (Before and After Collapsing Replicates) for Study2
#------End---------------------------------

#--------------------------------------
#  8. Outlier Detection 
#--------------------------------------
# Create output folder if it doesn't exist
if (!dir.exists("outlier")) dir.create("outlier")

#-----------------------------
# PCA robust - PcaGrid 
#------------------------------

exprs_mat <- assay(dds)  # genes x samples

# Keep top 2000 most variable genes
gene_vars <- apply(exprs_mat, 1, var)
top_genes <- order(gene_vars, decreasing = TRUE)[1:2000]
exprs_mat_highvar <- exprs_mat[top_genes, ]

# Prepare matrix for PCA
exprs_mat_t <- t(exprs_mat_highvar)
exprs_mat_t_log <- log2(exprs_mat_t + 1)

# Run robust PCA
pca_grid_result <- PcaGrid(exprs_mat_t_log, k = 5)

# Distances and flags
mahal_dist   <- pca_grid_result@sd
orth_dist    <- pca_grid_result@od
outlier_flag <- pca_grid_result@flag
mahal_cutoff <- pca_grid_result@cutoff.sd
orth_cutoff  <- pca_grid_result@cutoff.od

# Identify outliers
outliers_total <- which(!outlier_flag)
outliers_mahal <- which(mahal_dist > mahal_cutoff)
outliers_orth  <- which(orth_dist  > orth_cutoff)

# Sample names
outlier_names_total <- rownames(exprs_mat_t_log)[outliers_total]
outlier_names_mahal <- rownames(exprs_mat_t_log)[outliers_mahal]
outlier_names_orth  <- rownames(exprs_mat_t_log)[outliers_orth]

# Looser Mahalanobis cutoff (99% quantile)
looser_mahal_cutoff <- sqrt(qchisq(0.999, df = 5))
outliers_mahal_looser <- which(mahal_dist > looser_mahal_cutoff)
outlier_names_mahal_looser <- rownames(exprs_mat_t_log)[outliers_mahal_looser]

#---------------------------
# Print summary
#---------------------------
cat("\n=== OUTLIER SUMMARY ===\n")
cat("Mahalanobis outliers (default):", length(outlier_names_mahal), "\n")
cat("Mahalanobis outliers (looser, 99%):", length(outlier_names_mahal_looser), "\n")
cat("Orthogonal outliers:", length(outlier_names_orth), "\n")
cat("Total flagged outliers:", length(outlier_names_total), "\n\n")

#---------------------------
# Plot 1: All Outliers (flag-based)
#---------------------------
pdf("outlier/PcaGrid_AllOutliers.pdf", width = 7, height = 6)
plot(pca_grid_result@scores[, 1], pca_grid_result@scores[, 2],
     col = ifelse(outlier_flag, "black", "red"), pch = 19,
     xlab = "PC1", ylab = "PC2",
     main = "PcaGrid Outlier Detection (Flag-based)")
text(pca_grid_result@scores[outliers_total, 1],
     pca_grid_result@scores[outliers_total, 2],
     labels = outlier_names_total, col = "blue", pos = 3, cex = 0.8)
dev.off()

#---------------------------
# Plot 2: Mahalanobis Outliers Only
#---------------------------
scores <- pca_grid_result@scores
point_colors <- rep("black", nrow(scores))
point_colors[outliers_mahal] <- "red"

pdf("outlier/PcaGrid_MahalanobisOutliers.pdf", width = 7, height = 6)
plot(scores[, 1], scores[, 2],
     col = point_colors, pch = 19,
     xlab = "PC1", ylab = "PC2",
     main = "Mahalanobis Outliers (in Red)")
text(scores[outliers_mahal, 1],
     scores[outliers_mahal, 2],
     labels = outlier_names_mahal, col = "red", pos = 3, cex = 0.8)
dev.off()

#---------------------------
# Plot 3: Histogram of Mahalanobis Distances
#---------------------------
pdf("outlier/PcaGrid_MahalanobisHistogram.pdf", width = 7, height = 6)
hist(mahal_dist, breaks = 50, main = "Robust Mahalanobis Distances",
     xlab = "Distance", col = "gray")
abline(v = mahal_cutoff, col = "red", lwd = 2)
abline(v = looser_mahal_cutoff, col = "blue", lty = 2, lwd = 2)
legend("topright", legend = c("Default cutoff", "Looser (99%)"),
       col = c("red", "blue"), lwd = 2, lty = c(1, 2), cex = 0.8)
dev.off()

#---------------------------
# Save Orthogonal Distance Table
#---------------------------
outlier_table_orth <- data.frame(
  Sample = rownames(exprs_mat_t_log)[outliers_orth],
  OrthogonalDistance = orth_dist[outliers_orth]
)
outlier_table_orth_sorted <- outlier_table_orth[order(-outlier_table_orth$OrthogonalDistance), ]
rownames(outlier_table_orth_sorted) <- NULL

write.csv(outlier_table_orth_sorted, "outlier/OutlierTable_Orthogonal.csv", row.names = FALSE)

cat("[INFO] Outlier plots and tables saved in the 'outlier' folder.\n")

#------End---------------------------------
#  8. Outlier Detection 
#------End---------------------------------

# -----------------------------
# 9. Remove  outlier samples 
# -----------------------------

# -----------------------------
# 1. Define outlier and create folder
# -----------------------------
top_outlier <- 'X38_Pt27_27C'
dir.create("outlier", showWarnings = FALSE, recursive = TRUE)

#------------------------------------------
# 2. BEFORE OUTLIER REMOVAL (Using DESeq2 plotPCA)
#------------------------------------------

# Check sample alignment, Ensure sample names match between DESeq2 object and metadata
check_alignment <- all.equal(colnames(dds_collapsed), rownames(colData(dds_collapsed)))
print(check_alignment)

if (!isTRUE(check_alignment)) {
  stop("Error: Sample names in DESeq2 object and metadata (colData) do not match.")
}

# -----------------------------
# Variance stabilizing transformation
# -----------------------------
# blind=FALSE ensures transformation respects design formula (biologically meaningful)
vsd_before <- vst(dds_collapsed, blind = FALSE)

# -----------------------------
# PCA Plot - Before Outlier Removal
# -----------------------------
num_samples <- ncol(vsd_before)
cat("[INFO] Before Outlier Removal:\n")
cat("  Samples:", num_samples, "\n")

# Compute PCA using DESeq2's internal function (top 500 variable genes by default)
p_before <- plotPCA(vsd_before, intgroup = "condition", ntop = 500) +
  ggtitle(paste("PCA - Before Outlier Removal (n =", num_samples, ")")) +
  labs(color = "Condition:") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "top",
    legend.justification = "center",
    legend.box = "vertical",
    legend.margin = ggplot2::margin(t = 0, r = 0, b = 5, l = 0),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)  )

# -----------------------------
# Save PCA to PDF
# -----------------------------
pdf("outlier/PCA_BeforeOutlierRemoval.pdf", width = 7, height = 6)
print(p_before)
dev.off()

# -----------------------------
# Scree Plot BEFORE Outlier Removal
# -----------------------------

# Select top 500 most variable genes (consistent with plotPCA)
top500_genes <- order(rowVars(assay(vsd_before)), decreasing = TRUE)[1:500]
expr_top500 <- assay(vsd_before)[top500_genes, ]

# Transpose to have samples as rows and genes as columns
expr_t <- t(expr_top500)

# Run PCA on top 500 genes
pca_obj <- prcomp(expr_t, scale. = FALSE)  # VST already stabilizes variance

# Variance explained by each PC
eig <- summary(pca_obj)$importance[2, ] * 100
cat("[INFO] Variance explained (PC1-2) before outlier removal:", 
    round(eig[1], 2), "%,", round(eig[2], 2), "%\n\n")

# Save Scree Plot to PDF
pdf("outlier/ScreePlot_BeforeOutlierRemoval_plotPCA.pdf", width = 7, height = 5)
fviz_eig(pca_obj, addlabels = TRUE, barfill = "steelblue", barcolor = "black") +
  ggtitle("Scree Plot - Before Outlier Removal") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#------------------------------------------
# 3. AFTER OUTLIER REMOVAL (Using DESeq2 plotPCA)
#------------------------------------------

# -----------------------------
# Remove outlier sample
# -----------------------------
dds_corrected <- dds_collapsed[, colnames(dds_collapsed) != top_outlier]

# -----------------------------
# Check alignment
# -----------------------------
check_alignment <- all.equal(colnames(dds_corrected), rownames(colData(dds_corrected)))
print(check_alignment)
if (!isTRUE(check_alignment)) {
  stop("Error: Sample names in DESeq2 object and metadata (colData) do not match.")
}

# -----------------------------
# Variance stabilizing transformation
# -----------------------------
# Use blind=FALSE to account for design when stabilizing variance
vsd_no_outlier <- vst(dds_corrected, blind = FALSE)

# -----------------------------
# PCA Plot - After Outlier Removal
# -----------------------------
num_samples_after <- ncol(vsd_no_outlier)
cat("[INFO] After Outlier Removal:\n")
cat("  Samples:", num_samples_after, "\n")

# PCA using DESeq2 built-in function (top 500 variable genes)
p_after <- plotPCA(vsd_no_outlier, intgroup = "condition", ntop = 500) +
  ggtitle(paste("PCA - After Outlier Removal (n =", num_samples_after, ")")) +
  labs(color = "Condition:") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "top",
    legend.justification = "center",
    legend.box = "vertical",
    legend.margin = ggplot2::margin(t = 0, r = 0, b = 5, l = 0),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)  )

# Save PCA plot
pdf("outlier/PCA_AfterOutlierRemoval.pdf", width = 7, height = 6)
print(p_after)
dev.off()

# -----------------------------
# PCA Before Outlier Removal
# -----------------------------
# Use the vst or normalized data before outlier removal
top500_genes_before <- order(rowVars(assay(vsd_before)), decreasing = TRUE)[1:500]
expr_top500_before <- assay(vsd_before)[top500_genes_before, ]
expr_t_before <- t(expr_top500_before)

# Run PCA
pca_before <- prcomp(expr_t_before, scale. = FALSE)

# Variance explained (%)
eig_before <- summary(pca_before)$importance[2, ] * 100
cat("[INFO] Variance explained (PC1-2) before outlier removal:",
    round(eig_before[1], 2), "%,", round(eig_before[2], 2), "%\n")

# Variance explained
eig <- summary(pca_obj)$importance[2, ] * 100
cat("[INFO] Variance explained (PC1-2) after outlier removal:", 
    round(eig[1], 2), "%,", round(eig[2], 2), "%\n\n")

# Save Scree Plot to PDF
pdf("outlier/ScreePlot_AfterOutlierRemoval_plotPCA.pdf", width = 7, height = 5)
fviz_eig(pca_obj, addlabels = TRUE, barfill = "darkgreen", barcolor = "black") +
  ggtitle("Scree Plot - After Outlier Removal") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))
dev.off()

#------------------------------------------
# 4. Labeled two outlier
#------------------------------------------

# Define multiple outliers
top_outlier1 <- "X38_Pt27_27C"
top_outlier2 <- "X38_Pt15_15A"
outliers <- c(top_outlier1, top_outlier2)

# Create PCA data frame
pc_df_before <- data.frame(
  Sample = rownames(pca_before$x),
  PC1 = pca_before$x[, 1],
  PC2 = pca_before$x[, 2],
  condition = colData(vsd_before)$condition
)
# Highlight outliers (red labels only for outliers)
p_before <- ggplot(pc_df_before, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 3) +
  geom_text_repel(
    data = subset(pc_df_before, Sample %in% outliers),
    aes(label = Sample),
    color = "red", size = 4, fontface = "bold"
  ) +
  xlab(paste0("PC1 (", round(eig_before[1], 1), "%)")) +
  ylab(paste0("PC2 (", round(eig_before[2], 1), "%)")) +
  ggtitle("PCA - Before Outlier Removal (Labeled Outliers)") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "top")

# Save labeled PCA plot
pdf("outlier/PCA_BeforeOutlierRemoval_Labeled.pdf", width = 7, height = 6)
print(p_before)
dev.off()

#------------------------------------------
# 5. Side-by-side Comparison
#------------------------------------------
pdf("outlier/PCA_Comparison_Before_After.pdf", width = 12, height = 6)
grid.arrange(p_before, p_after, ncol = 2)
dev.off()

cat("[INFO] PCA comparison (before vs after) saved in 'outlier/' folder.\n")

# -----------------------------
# 6. PCA SVA After Outlier and before sva
# -----------------------------

# Check sample alignment, check sample names match between dds and metadata
check_alignment <- all.equal(colnames(dds_corrected), rownames(colData(dds_corrected)))
print(check_alignment)

if (!isTRUE(check_alignment)) {
  stop("Error: Sample names in DESeq2 object and metadata (colData) do not match.")
}
vsd_after <- vst(dds_corrected, blind = FALSE)

# Count samples
num_samples <- ncol(vsd_after)
cat("Number of samples in PCA (before collapsing):", num_samples, "\n")
# Close any leftover devices
graphics.off()
p_after <- plotPCA(vsd_after, intgroup = "condition") +
  ggtitle(paste("PCA - Before SVA (n =", num_samples, ")")) +
  labs(color = "Condition:") +  # rename legend title
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "top",            # move legend to top
    legend.justification = "center",    # center it
    legend.box = "vertical",            # place legend below title
    legend.margin = ggplot2::margin(t = 0, r = 0, b = 5, l = 0),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)
  )

# Save the PCA plot as a PDF (example using ggplot2)
pdf("PCA/SVA/PCA_Before_SVA_109.pdf", width = 7, height = 6)
# Print the plot to the PDF
print(p_after)
# Close the device to save the file
dev.off()

#------End---------------------------------
# 9. Remove  outlier samples 
#------End---------------------------------

#---------------------------------------
# 10. SVA Workflow with Validation
#---------------------------------------

# -----------------------------
# Create directories if they don't exist
# -----------------------------
dir.create("PCA/SVA", recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# 1. Variance-stabilizing transformation
# -----------------------------
cat("\n[1] Performing VST on collapsed DESeq2 object...\n")
vsd <- vst(dds_corrected, blind = FALSE)
expr_mat_no_outlier <- assay(vsd)  # genes x samples

# Restore gene names if missing
if (is.null(rownames(expr_mat_no_outlier)) || all(rownames(expr_mat_no_outlier) == "")) {
  if (!is.null(rownames(dds_corrected))) {
    rownames(expr_mat_no_outlier) <- rownames(dds_corrected)
    cat("[INFO] Gene names restored from dds_corrected\n")
  } else {
    rownames(expr_mat_no_outlier) <- paste0("gene_", seq_len(nrow(expr_mat_no_outlier)))
    cat("[WARN] No gene names found — synthetic names assigned.\n")
  }
}

cat("Samples:", ncol(expr_mat_no_outlier), " Genes:", nrow(expr_mat_no_outlier), "\n")


# -----------------------------
# 2. Create design matrices for SVA
# -----------------------------
mod  <- model.matrix(~ patient_no + condition, data = colData(vsd))
mod0 <- model.matrix(~ patient_no, data = colData(vsd))
stopifnot(all(rownames(mod) == rownames(mod0)))

# -----------------------------
# 3. Estimate number of surrogate variables (Leek)
# -----------------------------
# Ensure row and column names match
n.sv_leek <- num.sv(expr_mat_no_outlier, mod, method = "leek")
cat("[INFO] Estimated surrogate variables (Leek):", n.sv_leek, "\n")

# -----------------------------
# 4. Run SVA
# -----------------------------
cat("[INFO] Running svaseq (Leek method)...\n")
#svseq_res <- svaseq(expr_mat_top_108, mod, mod0, n.sv = n.sv_leek, method = "two-step")
svseq_res <- svaseq(expr_mat_no_outlier, mod, mod0, n.sv = n.sv_leek)
sv_matrix <- svseq_res$sv
cat("[INFO] svaseq complete. Detected", ncol(sv_matrix), "surrogate variable(s).\n")

# -----------------------------
# 5. Ensure sample order matches colData
# -----------------------------
if (!is.null(rownames(sv_matrix)) &&
    !all(rownames(sv_matrix) == rownames(colData(vsd)))) {
  message("[INFO] Reordering sv_matrix rows to match colData(vsd)...")
  sv_matrix <- sv_matrix[rownames(colData(vsd)), , drop = FALSE]
}

# -----------------------------
# 6. Add surrogate variables to colData(vsd) and dds_corrected
# -----------------------------
SV_terms <- paste0("SV", seq_len(ncol(sv_matrix)))
for (i in seq_along(SV_terms)) {
  colData(vsd)[[SV_terms[i]]] <- sv_matrix[, i]
  colData(dds_corrected)[[SV_terms[i]]] <- sv_matrix[, i]
}
cat("[INFO] Added to colData:", paste(SV_terms, collapse = ", "), "\n")
cat("Genes before:", nrow(dds_corrected), "\n")
cat("Genes after adding SVs:", nrow(dds_corrected), "\n")

# # -----------------------------
# # 8. PCA after SVA (regressing out surrogate variables)
# # -----------------------------

library(SummarizedExperiment)
library(DESeq2)
library(ggplot2)

# Regress out surrogate variables
expr_corrected <- t(resid(lm(t(expr_mat_no_outlier) ~ sv_matrix)))

# Ensure row and column names match
rownames(expr_corrected) <- rownames(expr_mat_no_outlier)
colnames(expr_corrected) <- colnames(expr_mat_no_outlier)

# # Variance-stabilize (optional: if already VST, can skip scaling)
# vsd_temp <- DESeqTransform(temp_se)
vsd_corrected <- vsd
assay(vsd_corrected) <- expr_corrected
# Run PCA on top 500 variable genes
pca_post <- plotPCA(vsd_corrected, intgroup = "condition", ntop = 500) +
  ggtitle("PCA - After SVA") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "top")

# Save PDF
pdf("PCA/SVA/PCA_After_SVA_plotPCA.pdf", width = 8, height = 6)
print(pca_post)
dev.off()

# -----------------------------
# 9. Validate SVA Correction
# -----------------------------
cor_matrix <- cor(sv_matrix, model.matrix(~ condition, data = colData(vsd))[, -1])
cat("[INFO] Correlation between SVs and condition:\n")
print(round(cor_matrix, 3))

write.csv(expr_corrected, "PCA/SVA/expr_corrected_SVA.csv", row.names = TRUE)
cat("[INFO] SVA-corrected expression matrix saved to PCA/SVA/expr_corrected_SVA.csv\n")

# Check sample names match between dds and metadata
check_alignment <- all.equal(colnames(dds_corrected), rownames(colData(dds_corrected)))
print(check_alignment)

if (!isTRUE(check_alignment)) {
  stop("Error: Sample names in DESeq2 object and metadata (colData) do not match.")
}
vsd_after <- vst(dds_corrected, blind = FALSE)

# Count samples
num_samples <- ncol(vsd_after)
cat("Number of samples in PCA (before collapsing):", num_samples, "\n")
# Close any leftover devices
graphics.off()
p_after <- plotPCA(vsd_after, intgroup = "condition") +
  ggtitle(paste("PCA - Before SVA (n =", num_samples, ")")) +
  labs(color = "Condition:") +  # rename legend title
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.position = "top",            # move legend to top
    legend.justification = "center",    # center it
    legend.box = "vertical",            # place legend below title
    legend.margin = ggplot2::margin(t = 0, r = 0, b = 5, l = 0),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)  )

# Save the PCA plot as a PDF (example using ggplot2)
pdf("PCA/SVA/PCA_Before_SVA_109.pdf", width = 7, height = 6)
# Print the plot to the PDF
print(p_after)
# Close the device to save the file
dev.off()

#---------End------------------------------
# 10. SVA Workflow with Validation
#---------End------------------------------

# ------------------------------------------
# 11. DESeq2 Analysis After SVA Correction (with Labeled Volcano)
# ------------------------------------------

# Ensure output directory exists
dir.create("DESeq2_SVA", showWarnings = FALSE)

# -----------------------------
# 1. Collect surrogate variable names
# -----------------------------
SV_terms <- paste0("SV", seq_len(ncol(svseq_res$sv)))
cat("[INFO] Surrogate variables included:", paste(SV_terms, collapse = ", "), "\n")

# -----------------------------
# 2. Convert categorical variables to factors and assign SVs
# -----------------------------
colData(dds_corrected)$condition <- as.factor(colData(dds_corrected)$condition)
colData(dds_corrected)$patient_no <- as.factor(colData(dds_corrected)$patient_no)

for (i in seq_len(ncol(svseq_res$sv))) {
  colData(dds_corrected)[[paste0("SV", i)]] <- svseq_res$sv[, i]
}
#-----------------------------
# Final input for Deseq - How many samples paired and unpaired
# -----------------------------
results <- data.frame(
  Cohort = character(),
  Patients = integer(),
  Samples = integer(),
  PairedPatients = integer(),
  UnpairedPatients = integer(),
  stringsAsFactors = FALSE
)

for(prefix in c('X38_', 'X50_', 'X70_')) {
  subset_coldata <- coldata[grep(paste0('^', prefix), coldata$patient_no), ]
  unique_patients <- unique(subset_coldata$patient_no)  
  patient_counts <- table(subset_coldata$patient_no)
  paired_patients <- names(patient_counts[patient_counts > 1])
  unpaired_patients <- names(patient_counts[patient_counts == 1])
  
  results <- rbind(
    results,
    data.frame(
      Cohort = prefix,
      Patients = length(unique_patients),          
      Samples = nrow(subset_coldata),
      PairedPatients = length(paired_patients),
      UnpairedPatients = length(unpaired_patients)
    )
  )
}

print(results)

#------------------------------
# 3. Update DESeq2 design
# -----------------------------
design(dds_corrected) <- ~ patient_no + condition
cat("[INFO] Updated DESeq2 design:", format(design(dds_corrected)), "\n")

# -----------------------------
# 4. Run DESeq2
# -----------------------------
cat("[INFO] Running DESeq2 ...\n")
dds_corrected$condition <- relevel(dds_corrected$condition, ref = "untreated")
dds_final <- DESeq(dds_corrected)
res_final <- results(dds_final, contrast = c("condition", "treated", "untreated"))
cat("[INFO] DESeq2 analysis complete.\n")

# -----------------------------
# 5. Save ordered results
# -----------------------------
res_ordered <- res_final[order(res_final$padj), ]
write.csv(as.data.frame(res_ordered), "DESeq2_SVA/DESeq2_results.csv")
cat("[INFO] Results saved to DESeq2_SVA/DESeq2_results.csv\n")

levels(dds_corrected$condition)

# -----------------------------
# 6. Extract significant genes
# -----------------------------
library(writexl)

# Function to create data frame with relevant info + significance label
extract_sig <- function(subset_expr) {
  data.frame(
    gene = rownames(subset_expr),
    baseMean = subset_expr$baseMean,
    log2FoldChange = subset_expr$log2FoldChange,
    lfcSE = subset_expr$lfcSE,
    stat = subset_expr$stat,
    pvalue = subset_expr$pvalue,
    padj = subset_expr$padj,
    Significance = ifelse(subset_expr$log2FoldChange > 0, "Up", "Down")
  )
}

# All significant genes (padj < 0.05)
sig_all_df <- extract_sig(subset(res_final, padj < 0.05))

# Significant genes with |log2FC| > 1 & padj < 0.05
sig_abs1_df <- extract_sig(subset(res_final, abs(log2FoldChange) > 1 & padj < 0.05))

# Upregulated genes (log2FC > 1 & padj < 0.05)
top_up_df <- extract_sig(subset(res_final, log2FoldChange > 1 & padj < 0.05))

# Downregulated genes (log2FC < -1 & padj < 0.05)
top_down_df <- extract_sig(subset(res_final, log2FoldChange < -1 & padj < 0.05))

# -----------------------------
# 7. Save all sheets into one Excel file
# -----------------------------
write_xlsx(
  list(
    "padj<0.05" = sig_all_df,
    "|log2FC|>1_and_padj<0.05" = sig_abs1_df,
    "Upregulated" = top_up_df,
    "Downregulated" = top_down_df
  ),
  path = "DESeq2_SVA/Significant_Genes_MultiSheet.xlsx"
)
cat("[INFO] Excel file saved with 4 sheets: padj<0.05, |log2FC|>1, Upregulated, Downregulated\n")
#---------------------------------
#MAPlot
#---------------------------------
# Assuming your results object is res_final
plotMA(res_final, main = "DESeq2 MA-plot", ylim = c(-5, 5))
pdf("DESeq2_SVA/DESeq2_MAplot.pdf", width = 8, height = 6)
plotMA(res_final, main = "DESeq2 MA-plot", ylim = c(-5, 5))
dev.off()
#---------------------------------
 
#---------------------------------
library(DESeq2)
library(ggplot2)
library(ggrepel)

# Prepare the results data frame
res_df <- as.data.frame(res_final)
res_df$Gene <- rownames(res_df)
res_df <- res_df[!is.na(res_df$padj) & res_df$baseMean > 0, ]

padj.thresh <- 0.05

# Assign status (up/down/non-significant)
res_df$status <- "Non-significant"
res_df$status[res_df$padj < padj.thresh & res_df$log2FoldChange > 0] <- "Upregulated"
res_df$status[res_df$padj < padj.thresh & res_df$log2FoldChange < 0] <- "Downregulated"

# Select top 10 up/down regulated genes for labeling
top_up <- res_df[res_df$status == "Upregulated", ][order(res_df$log2FoldChange, -res_df$baseMean, decreasing = TRUE), ][1:10, ]
top_down <- res_df[res_df$status == "Downregulated", ][order(res_df$log2FoldChange, res_df$baseMean), ][1:10, ]
label_genes <- c(top_up$Gene, top_down$Gene)
res_df$Label <- ifelse(res_df$Gene %in% label_genes, res_df$Gene, NA)

# ggplot2 MA plot with custom colors and labeled top genes
p <- ggplot(res_df, aes(x = log10(baseMean), y = log2FoldChange, color = status)) +
  geom_point(alpha = 0.5, size = 1.1) +
  scale_color_manual(
    name = "Gene status",
    values = c("Upregulated" = "#d73027", "Downregulated" = "#4575b4", "Non-significant" = "gray70"),
    labels = c("Upregulated (red)", "Downregulated (blue)", "Non-significant (gray)")
  ) +
  geom_text_repel(
    aes(label = Label),
    size = 3.5,
    box.padding = 0.5,
    max.overlaps = Inf,
    fontface = "bold"
  ) +
  labs(
    title = "MA Plot: Differential Expression",
    x = expression(Log[10]~"Mean Expression"),
    y = expression(Log[2]~"Fold Change")
  ) +
  theme_bw(base_size = 15) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.position = "top",
    legend.title = element_text(face = "bold")
  ) +
  ylim(-5, 5)

# Export as publication-ready PDF
ggsave("DESeq2_SVA/DESeq2_MAplot_prestigious.pdf", plot = p, width = 8, height = 6)
#--------------------------------------
  

# =========================
# MA Plot (Improved Labeling)
# =========================
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(dplyr)

# --- Prepare results ---
res_df <- as.data.frame(res_final)
res_df$Gene <- rownames(res_df)
res_df <- res_df %>%
  filter(!is.na(padj), baseMean > 0)

padj.thresh <- 0.05
lfc.thresh <- 1  # optional, used for dotted reference lines

# --- Assign status (up/down/non-significant) ---
res_df <- res_df %>%
  mutate(
    status = case_when(
      padj < padj.thresh & log2FoldChange > 0  ~ "Upregulated",
      padj < padj.thresh & log2FoldChange < 0  ~ "Downregulated",
      TRUE ~ "Non-significant"
    )
  )

# --- Compute score for labeling (significance × effect size) ---
res_df <- res_df %>%
  mutate(score = -log10(padj + 1e-300) * abs(log2FoldChange))

# --- Select top 10 up and down genes based on combined score ---
top_up <- res_df %>%
  filter(status == "Upregulated") %>%
  arrange(desc(score)) %>%
  head(10)

top_down <- res_df %>%
  filter(status == "Downregulated") %>%
  arrange(desc(score)) %>%
  head(10)

label_genes <- c(top_up$Gene, top_down$Gene)
res_df$Label <- ifelse(res_df$Gene %in% label_genes, res_df$Gene, NA)

# --- MA Plot ---
p <- ggplot(res_df, aes(x = log10(baseMean), y = log2FoldChange, color = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(
    name = "Gene status",
    values = c(
      "Upregulated" = "#D55E00",        # red-orange
      "Downregulated" = "#0072B2",      # blue
      "Non-significant" = "gray75"      # gray
    )
  ) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  geom_vline(xintercept = median(log10(res_df$baseMean)), color = "gray80", linetype = "dashed") +
  geom_hline(yintercept = c(-lfc.thresh, lfc.thresh), color = "gray70", linetype = "dotted") +
  geom_text_repel(
    aes(label = Label),
    size = 3.5,
    box.padding = 0.5,
    max.overlaps = Inf,
    fontface = "bold",
    color = "black"
  ) +
  labs(
    title = "MA Plot: Differential Expression",
    subtitle = paste0("Significance: adj p < ", padj.thresh, ", |log2FC| ≥ ", lfc.thresh),
    x = expression(log[10]("Mean expression (baseMean)")),
    y = expression(log[2]("Fold change")),
    color = NULL
  ) +
  coord_cartesian(ylim = c(-5, 5)) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    axis.title = element_text(face = "bold"),
    legend.position = "top"
  )

# --- Export high-quality outputs ---
dir.create("DESeq2_SVA/MAPlot", showWarnings = FALSE, recursive = TRUE)
ggsave("DESeq2_SVA/MAPlot/DESeq2_MAplot_prestigious.pdf", p, width = 8, height = 6, dpi = 300)
ggsave("DESeq2_SVA/MAPlot/DESeq2_MAplot_prestigious.png", p, width = 8, height = 6, dpi = 300, bg = "white")
 

#---------------------------------
#pheatmap
#---------------------------------
# Install pheatmap if needed
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  install.packages("pheatmap")
}
library(pheatmap)
library(DESeq2)
graphics.off()
# Assume dds_corrected, vsd (vst-transformed), and res_final are already created

# Filter for significant genes (padj < 0.05 and not NA)
sig_genes_idx <- which(!is.na(res_final$padj) & res_final$padj < 0.05)

# Select top N significant genes by lowest padj (e.g., top 30)
top_n <- 30
top_gene_rank <- order(res_final$padj[sig_genes_idx])
top_genes_idx <- sig_genes_idx[top_gene_rank][1:min(top_n, length(top_gene_rank))]
top_gene_names <- rownames(res_final)[top_genes_idx]
top_gene_names
# Create expression matrix for these genes
mat <- assay(vsd)[top_gene_names, ]
mat <- mat - rowMeans(mat)

# Check matrix dimensions and adjust if too few genes
print(dim(mat))

# Create sample annotations (using 'condition' from colData)
annotation_col <- data.frame(condition = colData(dds_corrected)$condition)

rownames(annotation_col) <- colnames(mat)

# Plot and save the heatmap
png("DESeq2_SVA/DESeq2_sig_heatmap.png", width = 900, height = 900)
pheatmap(mat,
         annotation_col = annotation_col,
         show_rownames = TRUE,
         show_colnames = TRUE,
         main = "Top Differentially Expressed Genes (padj < 0.05)")
dev.off()

cat("[INFO] Heatmap saved to DESeq2_sig_heatmap.png\n")

pdf("DESeq2_SVA/DESeq2_sig_heatmap.pdf", width = 9, height = 9)
pheatmap(mat,
         annotation_col = annotation_col,
         show_rownames = TRUE,
         show_colnames = TRUE,
         main = "Top Differentially Expressed Genes (padj < 0.05)")
dev.off()

cat("[INFO] Heatmap saved to DESeq2_sig_heatmap.pdf\n")

# ------------End--------------------------------
# 11. DESeq2 Analysis After SVA Correction (with Labeled Volcano)
# -----------End----------------------------------


# ---------------------------------------------------
# 12. RNA-seq Data Preprocessing and Differential Expression Visualization Prior to Machine Learning
# ---------------------------------------------------
#install.packages("nestedcv")

# --- Package loads (install first if needed) ---
library(nestedcv)      # Honest nested CV workflow
library(glmnet)        # LASSO/ElasticNet
library(randomForest)  # Random Forest
library(e1071)         # SVM
library(pROC)          # ROC curves
library(data.table)    # Data manipulation for tallies
library(themis)

# Ensure output directory exists
dir.create("ML", showWarnings = FALSE)

# # --- 1. Data Preparation ---

# Number of genes after SV regression
num_genes <- nrow(expr_corrected)    # rows = genes
num_samples <- ncol(expr_corrected)  # cols = samples
cat("[INFO] Number of genes after SV regression:", num_genes, "\n")
cat("[INFO] Number of samples after SV regression:", num_samples, "\n")

cat("[INFO] SV regression done. Dimensions (genes x samples):", dim(expr_corrected), "\n")

# 3. Transpose to samples x genes
ml_data <- as.data.frame(t(expr_corrected))  # now samples x genes
cat("[INFO] Transposed to samples x genes. Dimensions:", dim(ml_data), "\n")

# 4. Add response label
ml_data$response_group <- colData(dds_final)$response_group
cat("[INFO] Added response_group label. Sample classes:\n")
print(table(ml_data$response_group))

# 5. Filter only relevant classes
ml_data_bin <- ml_data[ml_data$response_group %in% c("resistant", "sensitive"), ]
cat("[INFO] Filtered to resistant/sensitive samples. Dimensions:", dim(ml_data_bin), "\n")
cat("[INFO] Sample classes after filtering:\n")
print(table(ml_data_bin$response_group))

# 6. Features (X) and labels (y)
X <- as.matrix(ml_data_bin[, setdiff(names(ml_data_bin), "response_group")])
y <- factor(ml_data_bin$response_group, levels = c("sensitive", "resistant"))
# y = your binary factor with levels: "sensitive", "resistant"
y <- factor(y, levels = c("sensitive", "resistant"))  # ensure correct order

cat("X samples:", nrow(X), "\n")
cat("X genes/features:", ncol(X), "\n")
cat("y length:", length(y), "\n")
 
#-----------------------------------------
# Visualization using Volcano
#------------------------------------------

library(ggplot2)
library(ggrepel)
library(dplyr)

# --- Top 10 up/down by padj ---
top_up <- res_df %>%
  filter(Significance == "Up") %>%
  arrange(padj) %>%
  slice_head(n = 10)

top_down <- res_df %>%
  filter(Significance == "Down") %>%
  arrange(padj) %>%
  slice_head(n = 10)

top_de_genes <- bind_rows(top_up, top_down)

# --- Volcano plot ---
graphics.off()
p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = log10padj, color = Significance)) +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", linewidth = 0.4) +
  # --- Force label placement for all top genes ---
  geom_text_repel(
    data = top_de_genes,
    aes(label = gene),
    size = 3.5,
    box.padding = 0.5,
    point.padding = 0.3,
    max.overlaps = Inf,        # <— ensures all labels are shown
    force = 2,                 # <— pushes labels apart more strongly
    segment.color = "gray50",
    segment.size = 0.3
  ) +
  labs(
    title = "Volcano Plot: Top 10 Up & Down DE Genes",
    subtitle = "All top 10 Up- and Down-regulated genes labeled",
    x = "log2 Fold Change",
    y = "-log10 Adjusted p-value"
  ) +
  scale_color_manual(values = c("Up" = "firebrick", "Down" = "royalblue", "Not Sig" = "gray70")) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    legend.position = "top"
  )

print(p_volcano)
# Save to file
pdf("DESeq2_SVA/Volcano_TopDE10_UpDown4565436.pdf", width = 8, height = 6)

dev.off()

#-----------------------------------------
# Volcano Final and Correct
#------------------------------------------

library(ggplot2)
library(ggrepel)
library(dplyr)

# Assume res_df is your volcano plot data (contains 'gene' column, etc.)
# top_variable_genes is a character vector of most variable gene names

res_df <- res_df %>%
  mutate(
    Variable_label = ifelse(gene %in% top_variable_genes, gene, NA)
  )

p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = log10padj)) +
  geom_point(aes(color = Significance), alpha = 0.7, size = 1.8) +
  # Gold circles for variable genes
  geom_point(
    data = res_df %>% filter(!is.na(Variable_label)),
    aes(x = log2FoldChange, y = log10padj),
    shape = 21, fill = "gold", color = "black", size = 4
  ) +
  # Black labels for variable genes
  geom_text_repel(
    data = res_df %>% filter(!is.na(Variable_label)),
    aes(label = Variable_label),
    size = 3.5,
    box.padding = 0.4,
    color = "black",              # Black font for labels
    segment.color = "gold",       # Optional: use gold segment for connection
    fontface = "bold",
    max.overlaps = Inf
  ) +
  labs(
    title = "Volcano Plot: Top Variable Genes in Gold",
    subtitle = "Gold circles show ML feature genes; black labels for readability",
    x = "log2 Fold Change",
    y = "-log10 Adjusted p-value"
  ) +
  scale_color_manual(values = c("Up" = "firebrick", "Down" = "royalblue", "Not Sig" = "gray70")) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5)
  )
print(p_volcano)
pdf("DESeq2_SVA/Volcano_ALL_LABELED44.pdf", width = 8, height = 6)
print(p_volcano)
dev.off()

non_converged <- which(!mcols(dds_final)$betaConv)
length(non_converged) # Number of problematic genes



#================================================================
#                        Machine learning 
#================================================================
cat("\n\n===================== MACHINE LEARNING =====================\n")

#====================================================
# Machine learning ("rf", "svmRadial", "xgbTree", "knn", "glmnet"),

# Nested CV, # Feature Selction Variance -> Lasso -> RFE(RF)
#====================================================
# --- MAIN LIBRARIES ---
library(glmnet)
library(caret)
library(randomForest)
library(nestcv)
library(pROC)
library(caretEnsemble)
library(dplyr)
library(ggplot2)

# ---- CUSTOM FILTER FUNCTION (THREE ARGUMENTS!) ----
custom_filter_fun <- function(x, y, nfilter) {
  # 1. Variance filtering
  vars <- apply(x, 2, var)
  top_genes <- names(sort(vars, decreasing = TRUE))[seq_len(min(nfilter, length(vars)))]
  x_var <- x[, top_genes, drop = FALSE]
  
  # Display count after variance
  cat(sprintf("[Variance Filter] Genes before: %d, after: %d\n", ncol(x), ncol(x_var)))
  
  # 2. LASSO selection
  lasso_cv <- glmnet::cv.glmnet(as.matrix(x_var), y, family = "binomial", alpha = 1)
  coef_lasso <- coef(lasso_cv, s = "lambda.min")
  idx <- which(as.numeric(coef_lasso) != 0)
  lasso_genes <- rownames(coef_lasso)[idx]
  lasso_genes <- setdiff(lasso_genes, "(Intercept)")
  
  cat(sprintf("[LASSO] Genes before: %d, after: %d\n", ncol(x_var), length(lasso_genes)))
  
  # If too few features after LASSO, return what you have
  if (length(lasso_genes) < 2) return(lasso_genes)
  
  # 3. RFE (RF)
  x_lasso <- x_var[, lasso_genes, drop = FALSE]
  ctrl <- caret::rfeControl(functions = caret::rfFuncs, method = "cv", number = 3)
  sizes <- pmin(c(5, 10, 15, 20), ncol(x_lasso))
  rfe_result <- try(
    caret::rfe(x_lasso, y, sizes = sizes, rfeControl = ctrl, method = "rf"),
    silent = TRUE
  )
  if (!inherits(rfe_result, "try-error") && !is.null(rfe_result$optVariables)) {
    cat(sprintf("[RF/RFE] Genes before: %d, after: %d\n", ncol(x_lasso), length(rfe_result$optVariables)))
    return(rfe_result$optVariables)
  } else {
    cat(sprintf("[RF/RFE] Genes before: %d, after: (failed, using LASSO) %d\n", ncol(x_lasso), length(lasso_genes)))
    return(lasso_genes)
  }
}

set.seed(123)
ml_methods <- c("rf", "svmRadial", "xgbTree", "knn", "glmnet")
#Selecting different feature selection subset
nfilters <- c(50, 100, 200, 500, 1000, 2000)
results_all <- list()
summary_list <- list()

# ---- MAIN LOOP ----
for (ml in ml_methods) {
  cat("Running ML:", ml, "\n")
  results_all[[ml]] <- list()
  
  for (n in nfilters) {
    cat("  nfilter =", n, "\n")
    start_time <- Sys.time()
    
    # Create closure to "bind" nfilter for this iteration:
    my_filter_fun <- function(x, y) custom_filter_fun(x, y, n)
    
    # Make sure parallel workers can find your filter function
   # assign("custom_filter_fun", custom_filter_fun, envir = .GlobalEnv)
    
    nested <- nestcv.train(
      x = X,
      y = y,
      method = ml,
      n_outer_folds = 10,
      n_inner_folds = 3,
      tuneLength = 3,
      balance = "smote",
      filterFUN = my_filter_fun,
      cv.cores = 1
    )
    
    # Extract confusion table and metrics
    cm_table <- nested$summary$table
    metrics <- nested$summary$metrics
    
    TP <- ifelse(
      all(c("sensitive", "resistant") %in% rownames(cm_table)) && all(c("sensitive", "resistant") %in% colnames(cm_table)),
      cm_table["sensitive", "sensitive"], NA)
    FP <- ifelse(
      all(c("sensitive", "resistant") %in% rownames(cm_table)) && all(c("sensitive", "resistant") %in% colnames(cm_table)),
      cm_table["sensitive", "resistant"], NA)
    FN <- ifelse(
      all(c("sensitive", "resistant") %in% rownames(cm_table)) && all(c("sensitive", "resistant") %in% colnames(cm_table)),
      cm_table["resistant", "sensitive"], NA)
    TN <- ifelse(
      all(c("sensitive", "resistant") %in% rownames(cm_table)) && all(c("sensitive", "resistant") %in% colnames(cm_table)),
      cm_table["resistant", "resistant"], NA)
    
    precision <- ifelse((TP + FP) > 0, TP / (TP + FP), NA)
    recall    <- ifelse((TP + FN) > 0, TP / (TP + FN), NA)
    f1        <- ifelse(!is.na(precision) & !is.na(recall) & (precision + recall) > 0,
                        2 * precision * recall / (precision + recall), NA)
    
    results_all[[ml]][[paste0("nfilter_", n)]] <- list(
      metrics = metrics,
      confusion_table = cm_table
    )
    
    all_metrics <- data.frame(
      Model = ml,
      nfilter = n,
      AUC = as.numeric(metrics[grepl("^AUC$", names(metrics), ignore.case = TRUE)]),
      Accuracy = as.numeric(metrics[grepl("^Accuracy$", names(metrics), ignore.case = TRUE)]),
      Balanced_Accuracy = as.numeric(metrics[grepl("Balanced", names(metrics), ignore.case = TRUE)]),
      F1 = f1,
      Precision = precision,
      Recall = recall,
      stringsAsFactors = FALSE
    )
    summary_list[[length(summary_list) + 1]] <- all_metrics
    
    end_time <- Sys.time()
    duration <- as.numeric(difftime(end_time, start_time, units = "secs"))
    msg <- sprintf("Model: %s | nfilter: %s | Duration: %.6f secs", ml, n, duration)
    write(msg, file = "ML/First_group_training_durations.txt", append = TRUE)
  }
}
# Combine and save results as before
results_summary <- do.call(rbind, summary_list)
print(results_summary)
write.csv(results_summary, file = "ML/First_group_results_summary_at_8_11_2025_16pm.csv", row.names = FALSE)
 
# ---------------------------------------------------------------
# SUMMARY BLOCK — with AUC, MCC, Confusion Matrix, Best Scenarios
# ---------------------------------------------------------------

cat("\n\n===================== FINAL RUN SUMMARY =====================\n")

# --- BASIC CONFIGURATION INFO ---
cat(sprintf("Date & Time:            %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(sprintf("Total Input Genes:      %d\n", ncol(X)))
cat("Feature Selection:      Variance → LASSO → RFE (Random Forest)\n")
cat("Cross-Validation:       Outer 10 folds × Inner 3 folds (nested)\n")
cat(sprintf("Models Trained:         %s\n", paste(ml_methods, collapse = ", ")))
cat(sprintf("Filter thresholds:      %s\n", paste(nfilters, collapse = ", ")))
cat("Balancing:              SMOTE\n")
cat(sprintf("Parallel cores used:    %d\n", ifelse(exists("cv.cores"), cv.cores, 1)))
cat("==============================================================\n")

# --- PERFORMANCE SUMMARY ---
if (exists("results_summary") && nrow(results_summary) > 0) {
  cat("\n---- Aggregating model performance metrics ----\n")
  
  # Ensure required metric columns exist
  required_cols <- c("Model","nfilter","Precision","Recall","F1","Accuracy","AUC","Kappa","MCC")
  for (col in required_cols) {
    if (!col %in% colnames(results_summary)) results_summary[[col]] <- NA
  }
  
  # Summarise results across outer folds
  overall_summary <- results_summary %>%
    group_by(Model, nfilter) %>%
    summarise(
      Mean_Accuracy  = mean(Accuracy, na.rm = TRUE),
      SD_Accuracy    = sd(Accuracy, na.rm = TRUE),
      Mean_AUC       = mean(AUC, na.rm = TRUE),
      Mean_F1        = mean(F1, na.rm = TRUE),
      Mean_Precision = mean(Precision, na.rm = TRUE),
      Mean_Recall    = mean(Recall, na.rm = TRUE),
      Mean_Kappa     = mean(Kappa, na.rm = TRUE),
      Mean_MCC       = mean(MCC, na.rm = TRUE),
      .groups = "drop"
    )
  
  print(overall_summary, n = Inf)
  dir.create("ML", showWarnings = FALSE)
  write.csv(overall_summary, "ML/Final_Model_Performance_Summary.csv", row.names = FALSE)
} else {
  cat("\n No valid 'results_summary' found — skipping performance summary.\n")
}

# --- BEST SCENARIOS BY AUC AND MCC -----------------------------------------
if (exists("overall_summary") && nrow(overall_summary) > 0) {
  cat("\n---- Identifying Best Scenarios ----\n")
  
  best_auc <- overall_summary %>%
    group_by(Model) %>%
    slice_max(order_by = Mean_AUC, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  best_mcc <- overall_summary %>%
    group_by(Model) %>%
    slice_max(order_by = Mean_MCC, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  print(best_auc)
  print(best_mcc)
  
  write.csv(best_auc, "ML/Best_Scenarios_By_AUC.csv", row.names = FALSE)
  write.csv(best_mcc, "ML/Best_Scenarios_By_MCC.csv", row.names = FALSE)
  
  cat(" Best scenarios saved to:\n")
  cat("   - ML/Best_Scenarios_By_AUC.csv\n")
  cat("   - ML/Best_Scenarios_By_MCC.csv\n")
}

# --- CONFUSION MATRIX EXTRACTION AND SAVE ----------------------------------
if (exists("results_all") && length(results_all) > 0) {
  cat("\n---- Extracting confusion matrices ----\n")
  conf_list <- list()
  
  for (ml in names(results_all)) {
    for (nf in names(results_all[[ml]])) {
      cm <- results_all[[ml]][[nf]]$confusion_table
      if (!is.null(cm)) {
        TP <- ifelse(all(c("sensitive","resistant") %in% rownames(cm)), cm["sensitive","sensitive"], NA)
        FP <- ifelse(all(c("sensitive","resistant") %in% rownames(cm)), cm["sensitive","resistant"], NA)
        FN <- ifelse(all(c("sensitive","resistant") %in% rownames(cm)), cm["resistant","sensitive"], NA)
        TN <- ifelse(all(c("sensitive","resistant") %in% rownames(cm)), cm["resistant","resistant"], NA)
        
        conf_list[[length(conf_list)+1]] <- data.frame(
          Model = ml,
          nfilter = nf,
          TP = TP, FP = FP, FN = FN, TN = TN,
          Accuracy = (TP + TN) / (TP + TN + FP + FN),
          Precision = ifelse((TP + FP) > 0, TP / (TP + FP), NA),
          Recall = ifelse((TP + FN) > 0, TP / (TP + FN), NA),
          F1 = ifelse((TP + FP + FN) > 0, 2 * TP / (2 * TP + FP + FN), NA)
        )
      }
    }
  }
  
  if (length(conf_list) > 0) {
    conf_df <- bind_rows(conf_list)
    write.csv(conf_df, "ML/Confusion_Matrices_All_Models.csv", row.names = FALSE)
    cat(" Confusion matrices saved to ML/Confusion_Matrices_All_Models.csv\n\n")
  } else {
    cat(" No confusion matrices found in results_all.\n")
  }
}

# --- BEST MODEL (GLOBAL) ----------------------------------------------------
if (exists("overall_summary") && nrow(overall_summary) > 0) {
  best_model_auc <- overall_summary[which.max(overall_summary$Mean_AUC), ]
  best_model_mcc <- overall_summary[which.max(overall_summary$Mean_MCC), ]
  cat("\n---- Best Performing Model (Overall) ----\n")
  cat("By AUC:\n"); print(best_model_auc)
  cat("By MCC:\n"); print(best_model_mcc)
}

# --- SAVE READABLE REPORT ---------------------------------------------------
summary_path <- "ML/NestedCV_Run_Summary.txt"
cat("\nWriting detailed summary to:", summary_path, "\n")

sink(summary_path)
cat("==================================================================\n")
cat("                 Nested Cross-Validation Report                   \n")
cat("==================================================================\n")
cat(sprintf("Date:                  %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(sprintf("Total Input Genes:     %d\n", ncol(X)))
cat("Feature Selection:     Variance → LASSO → RFE (Random Forest)\n")
cat("Models Evaluated:      ", paste(ml_methods, collapse = ", "), "\n")
cat("Outer/Inner Folds:     10 / 3\n")
cat("Balancing Method:      SMOTE\n")
cat("--------------------------------------------------------------\n\n")

if (exists("overall_summary")) {
  cat("Mean Performance by Model and Filter:\n\n")
  print(overall_summary)
  cat("\n--------------------------------------------------------------\n")
  cat("Best Scenario (AUC per Model):\n\n")
  print(best_auc)
  cat("\nBest Scenario (MCC per Model):\n\n")
  print(best_mcc)
}

if (exists("conf_df")) {
  cat("\n--------------------------------------------------------------\n")
  cat("Confusion Matrices Summary (TP, FP, TN, FN per Model & Filter):\n\n")
  print(conf_df)
}

cat("\nMetrics included:\n")
cat(" - Accuracy: (TP + TN) / (TP + TN + FP + FN)\n")
cat(" - AUC: Area under ROC curve\n")
cat(" - Precision: TP / (TP + FP)\n")
cat(" - Recall: TP / (TP + FN)\n")
cat(" - F1-score: Harmonic mean of Precision and Recall\n")
cat(" - Kappa: Chance-corrected agreement\n")
cat(" - MCC: Matthews correlation coefficient\n")

cat("\nNotes:\n")
cat("- Feature selection (Variance → LASSO → RFE) done in inner folds only.\n")
cat("- Outer folds report unbiased generalisation metrics.\n")
cat("- Best scenarios identified per model by AUC and MCC.\n")
cat("==================================================================\n")
sink()

cat("\n Summary report saved successfully to:", summary_path, "\n")
cat("===============================================================\n\n")

# ---------------------------------------------------------------
# SAVE COMPREHENSIVE METRIC CSV (Precision, Recall, F1, Accuracy, AUC, Kappa, MCC)
 
cat("\n\n===================== SAVING METRICS CSV =====================\n")

if (exists("results_summary") && nrow(results_summary) > 0) {
  
  # Ensure all required columns exist
  required_cols <- c("Model", "nfilter", "Precision", "Recall", "F1", 
                     "Accuracy", "AUC", "Kappa", "MCC")
  for (col in required_cols) {
    if (!col %in% colnames(results_summary)) {
      results_summary[[col]] <- NA
    }
  }
  
  # Select and reorder only the key columns
  metric_summary <- results_summary %>%
    select(Model, nfilter, Precision, Recall, F1, Accuracy, AUC, Kappa, MCC)
  
  # Save to CSV
  dir.create("ML", showWarnings = FALSE)
  metric_path <- "ML/All_Model_Performance_Metrics.csv"
  write.csv(metric_summary, metric_path, row.names = FALSE)
  
  cat("Comprehensive metric CSV saved successfully to:\n", metric_path, "\n")
  
  # Preview the saved data
  print(head(metric_summary))
  
} else {
  cat("results_summary' not found or empty. Metrics not saved.\n")
}

# Assume these variables contain your gene sets at each step:
genes_before <- colnames(X)                    # original gene set (X = raw matrix/data.frame)
genes_variance <- colnames(filtered_variance)   # after variance filter 
genes_lasso <- colnames(filtered_lasso)         # after LASSO
genes_rf <- colnames(filtered_rf)               # after Random Forest/RFE

cat("========== Feature Counts ==========\n")
cat(sprintf("Original genes:              %d\n", length(genes_before)))
cat(sprintf("After Variance Filtering:    %d\n", length(genes_variance)))
cat(sprintf("After LASSO Selection:       %d\n", length(genes_lasso)))
cat(sprintf("After RF/RFE Selection:      %d\n", length(genes_rf)))
cat("====================================\n")

#===============End=====================================
# Machine learning ("rf", "svmRadial", "xgbTree", "knn", "glmnet"),Nested CV
#===============End=====================================



#========================================================
# Machine learning ("NB"),Nested CV
#========================================================
#install.packages("remotes")
#remotes::install_github("cran/DMwR2")

library(caret)
library(glmnet)
library(DMwR2)    # For SMOTE balancing
library(e1071)    # For NB

set.seed(123)
nfilters <- c(50, 100, 200, 500, 1000, 2000)
k_outer <- 10
k_inner <- 3

# Ensure y is factor, sanitize gene names
y <- factor(y)
lvl <- levels(y)
colnames(X) <- make.names(colnames(X), unique = TRUE)
outer_folds <- createFolds(y, k = k_outer, returnTrain = TRUE)

gene_count_log <- data.frame()
results <- list()
NB_confmat_summary_list <- list()    # Initialize confusion summary

for (n in nfilters) {
  metrics_list <- list()
  lasso_genes_list <- list() # Before the loop to print later all genes from
  for (fold in seq_along(outer_folds)) {
    train_idx <- outer_folds[[fold]]
    test_idx  <- setdiff(seq_len(nrow(X)), train_idx)
    
    X_train <- X[train_idx, , drop = FALSE]
    X_test  <- X[test_idx,  , drop = FALSE]
    y_train <- factor(y[train_idx], levels = lvl)
    y_test  <- factor(y[test_idx],  levels = lvl)
    
    # 1. Variance filter
    vars <- apply(X_train, 2, var)
    top_genes <- names(sort(vars, decreasing = TRUE))[seq_len(min(n, length(vars)))]
    
    cat(sprintf("Fold %d - Genes before LASSO (%d):\n", fold, length(top_genes)))
    print(top_genes)
    
    # NEW CODE START (for top_genes after variance filter)
    options(max.print = 5000)
    write.table(top_genes, sprintf("top_genes_n%d_fold%d.txt", n, fold),
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    
    # After variance filter, save top_genes for this fold
    write.csv(data.frame(gene = top_genes),
              file = sprintf("ML/Final Result for NB/top_genes_n%d_fold%d.csv", n, fold),
              row.names = FALSE)
    # NEW CODE END
    
    # 2. LASSO selection
    class_counts <- table(y_train)
    use_lasso <- all(class_counts >= 8)
    if (use_lasso) {
      y_bin <- ifelse(y_train == lvl[2], 1, 0)
      lasso_cv <- try(
        cv.glmnet(as.matrix(X_train[, top_genes, drop=FALSE]), y_bin,
                  family = "binomial", alpha = 1,
                  nfolds = max(3, k_inner),
                  lambda.min.ratio = 1e-4),
        silent = TRUE
      )
      if (inherits(lasso_cv, "try-error")) {
        lasso_genes <- top_genes
      } else {
        idx <- which(as.numeric(coef(lasso_cv, s = "lambda.min")) != 0)
        lasso_genes <- setdiff(rownames(coef(lasso_cv, s = "lambda.min"))[idx], "(Intercept)")
        if (length(lasso_genes) == 0) lasso_genes <- top_genes
      }
    } else {
      lasso_genes <- top_genes
      cat(sprintf("Fold %d: too few samples per class → skipping LASSO.\n", fold))
    }
    
    cat(sprintf("Fold %d - Genes after LASSO (%d):\n", fold, length(lasso_genes)))
    # Store gene list for this fold
    lasso_genes_list[[paste0("Fold", fold)]] <- lasso_genes #<--- Newwwwwwwwwwwwwwwwwwwww
    print(lasso_genes)
    # NEW CODE START (for lasso_genes after LASSO)
    options(max.print = 5000)
    write.table(lasso_genes, sprintf("lasso_genes_n%d_fold%d.txt", n, fold),
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    # After LASSO, save lasso_genes for this fold
    write.csv(data.frame(gene = lasso_genes),
              file = sprintf("ML/Final Result for NB/lasso_genes_n%d_fold%d.csv", n, fold),
              row.names = FALSE)
    # 3. RFE selection
    X_lasso <- X_train[, lasso_genes, drop = FALSE]
    sizes <- unique(round(c(0.05, 0.1, 0.25, 0.5, 1.0) * ncol(X_lasso)))
    sizes <- sizes[sizes > 0]
    

    library(randomForest)
    
    # Train RF on all LASSO-filtered genes
    rf_fit <- randomForest(x = X_lasso, y = y_train, importance = TRUE)
    rf_importance <- importance(rf_fit, type = 2) # MeanDecreaseGini
    rf_importance_df <- data.frame(Gene = rownames(rf_importance), Importance = rf_importance[,1])
    rf_importance_df <- rf_importance_df[order(-rf_importance_df$Importance), ]
    
    # Save full ranking (all LASSO genes, by importance)
    write.csv(rf_importance_df, sprintf("ML/Final Result for NB/RFE-RF/rf_ranking_genes_n%d_fold%d.csv", n, fold), row.names = FALSE)
    
    # Optionally, use all genes for prediction and next steps
    selected_genes <- rf_importance_df$Gene
    
    
    
    cat(sprintf("Fold %d - Genes after RFE (%d):\n", fold, length(selected_genes)))
    print(selected_genes)
    
    # NEW CODE START (for selected_genes after RFE)
    options(max.print = 5000)
    write.table(selected_genes, sprintf("rfe_genes_n%d_fold%d.txt", n, fold),
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    # After RFE, save selected_genes for this fold
    write.csv(data.frame(gene = selected_genes),
              file = sprintf("ML/Final Result for NB/rfe_genes_n%d_fold%d.csv", n, fold),
              row.names = FALSE)
    # NEW CODE END
    # Log features
    gene_count_log <- rbind(
      gene_count_log,
      data.frame(
        Model = "nb", nfilter = n, Fold = fold,
        Variance_Before = ncol(X_train), Variance_After = length(top_genes),
        LASSO_Before = length(top_genes), LASSO_After = length(lasso_genes),
        RFE_Before = length(lasso_genes), RFE_After = length(selected_genes)
      )
    )
    
    # 4. SMOTE balancing
    X_train_fs <- as.data.frame(X_train[, selected_genes, drop=FALSE])
    X_test_fs  <- as.data.frame(X_test[,  selected_genes, drop=FALSE])
    
    train_df <- data.frame(y = y_train, X_train_fs)
    if (min(table(train_df$y)) < 8) {
      train_df <- DMwR2::SMOTE(y ~ ., data = train_df, perc.over = 300, perc.under = 150)
      y_train <- train_df$y
      X_train_fs <- train_df[, -1]
      cat(sprintf("Fold %d: SMOTE applied → %d samples\n", fold, nrow(train_df)))
    }
    
    # 5. Predictor cleaning and alignment
    X_train_fs <- X_train_fs[, sapply(X_train_fs, function(x) length(unique(x)) > 1), drop = FALSE]
    X_train_fs <- X_train_fs[, colSums(is.na(X_train_fs)) == 0, drop = FALSE]
    X_train_fs[] <- lapply(X_train_fs, function(x) as.numeric(as.character(x)))
    X_test_fs[]  <- lapply(X_test_fs,  function(x) as.numeric(as.character(x)))
    
    missing_vars <- setdiff(colnames(X_train_fs), colnames(X_test_fs))
    if (length(missing_vars) > 0) {
      for (mv in missing_vars) X_test_fs[[mv]] <- 0
    }
    X_test_fs <- X_test_fs[, colnames(X_train_fs), drop = FALSE]
    
    if (ncol(X_train_fs) < 1) {
      metrics_list[[fold]] <- data.frame(Accuracy = NA_real_, Kappa = NA_real_)
      next
    }
    
    # 6. NB model training, prediction, confusion summary
    ctrl <- caret::trainControl(method = "cv", number = k_inner, classProbs = TRUE)
    nb_fit <- try(
      caret::train(
        x = X_train_fs,
        y = y_train,
        method = "nb",
        trControl = ctrl,
        metric = "Accuracy"
      ),
      silent = TRUE
    )
    
    if (inherits(nb_fit, "try-error")) {
      metrics_list[[fold]] <- data.frame(Accuracy = NA_real_, Kappa = NA_real_)
      next
    }
    
    preds <- try(predict(nb_fit, newdata = X_test_fs), silent = TRUE)
    if (inherits(preds, "try-error")) {
      metrics_list[[fold]] <- data.frame(Accuracy = NA_real_, Kappa = NA_real_)
      next
    }
    preds  <- factor(as.character(preds), levels = lvl)
    y_test <- factor(as.character(y_test), levels = lvl)
    if (length(unique(preds)) < 1 || length(unique(y_test)) < 1) {
      metrics_list[[fold]] <- data.frame(Accuracy = NA_real_, Kappa = NA_real_)
      next
    }
    
    # Metrics and confusion summary
    cm  <- confusionMatrix(preds, y_test)
    acc <- unname(cm$overall["Accuracy"])
    kap <- unname(cm$overall["Kappa"])
    metrics_list[[fold]] <- data.frame(Accuracy = acc, Kappa = kap)
    
    tbl <- as.matrix(cm$table)
    TP <- tbl[2, 2]
    TN <- tbl[1, 1]
    FP <- tbl[2, 1]
    FN <- tbl[1, 2]
    Sensitivity <- cm$byClass["Sensitivity"]
    Specificity <- cm$byClass["Specificity"]
    Precision <- cm$byClass["Pos Pred Value"]
    F1 <- ifelse((2 * TP + FP + FN) > 0, 2 * TP / (2 * TP + FP + FN), NA_real_)
    Accuracy <- acc
    
    confmat_summary <- data.frame(
      nfilter = n, Fold = fold,
      TP = TP, TN = TN, FP = FP, FN = FN,
      Sensitivity = Sensitivity,
      Specificity = Specificity,
      Precision = Precision,
      F1 = F1,
      Accuracy = Accuracy
    )
    NB_confmat_summary_list[[paste0("n_", n, "_fold_", fold)]] <- confmat_summary
  }
}

# --- Output results to find top genes---

# After the CV loop:
all_genes <- unique(unlist(lasso_genes_list))
lasso_matrix <- sapply(lasso_genes_list, function(fold_genes) all_genes %in% fold_genes)
lasso_matrix <- as.data.frame(lasso_matrix)
lasso_matrix$Gene <- all_genes
lasso_matrix <- lasso_matrix[, c("Gene", setdiff(names(lasso_matrix), "Gene"))]
lasso_matrix[] <- lapply(lasso_matrix, as.integer)
write.csv(lasso_matrix, "lasso_genes_across_folds.csv", row.names = FALSE)

lasso_genes_long <- data.frame(
  Gene = unlist(lasso_genes_list),
  Fold = rep(names(lasso_genes_list), lengths(lasso_genes_list))
)
write.csv(lasso_genes_long, "ML/Final Result for NB/lasso_genes_long_across_folds.csv", row.names = FALSE)

# Find intersect genes across all folds
intersect_genes <- Reduce(intersect, lasso_genes_list)
union_genes <- unique(unlist(lasso_genes_list))  # Genes in ANY fold

gene_counts <- table(unlist(lasso_genes_list))
thresholded_genes <- names(gene_counts[gene_counts >= 8])

# Write to file
write.csv(data.frame(Gene = intersect_genes), "ML/Final Result for NB/lasso_intersect_genes.csv", row.names = FALSE)
# Write to file
write.csv(data.frame(Gene = union_genes), "ML/Final Result for NB/lasso_union_genes.csv", row.names = FALSE)
# Write to file
write.csv(data.frame(Gene = union_genes), "ML/Final Result for NB/lasso_thresholded_genes_8.csv", row.names = FALSE)

#Run RFE-RF on Thresholded 8 fold to rank genes only with elimination
X_thresholded <- X_train[, thresholded_genes, drop=FALSE]

# Define control for RFE using Random Forest
ctrl <- rfeControl(functions = rfFuncs,
                   method = "cv",
                   number = 10) # Typically 10-fold CV

# Run RFE
set.seed(123)  # For reproducibility
rfe_results <- rfe(x = X_thresholded, 
                   y = y_train,  # or your response vector
                   sizes = seq(1, length(thresholded_genes), by = 1),
                   rfeControl = ctrl)

# Ranked genes
rf_rfe_ranking <- rfe_results$optVariables  # Top predictors
rf_rfe_importance <- rfe_results$variables  # All rankings and metrics

write.csv(rf_rfe_ranking, "ML/Final Result for NB/rfe_rf_ranked_genes.csv", row.names = FALSE)
write.csv(rf_rfe_importance, "ML/Final Result for NB/rfe_rf_full_ranking_results.csv", row.names = FALSE)

# --- End ERF-RF Ranking ---

#------Check top fenes up or down resistance or response
# Using simple means for each class:
gene_means <- aggregate(X_train[, thresholded_genes], 
                        by = list(Class = y_train), 
                        FUN = mean)
# Class 1 = Resistance, Class 2 = Response (match 'y_train' coding)
rfe_genes <- read.csv("ML/Final Result for NB/rfe_rf_ranked_genes.csv")
de_results <- read.csv("DESeq2_SVA/DESeq2_results.csv") # Make sure gene names match
colnames(rfe_genes)[colnames(rfe_genes) == "x"] <- "Gene"
merged <- merge(rfe_genes, de_results, by = "Gene")
write.csv(merged, "ML/Final Result for NB/rfe_rf_annotated_ranked_genes.csv", row.names = FALSE)


#---END---Check top fenes up or down resistance or response

#____________NEW


lasso_genes_filtered <- unique(unlist(lasso_genes_list))
write.csv(lasso_genes_filtered, "ML/Final Result for NB/lasso_genes_filtered.csv", row.names = FALSE)

biomarker_candidates <- de_results[de_results$Gene %in% lasso_genes_filtered, ]
write.csv(biomarker_candidates, "ML/Final Result for NB/biomarker_candidates.csv", row.names = FALSE)

biomarkers <- biomarker_candidates[
  biomarker_candidates$padj < 0.05 & abs(biomarker_candidates$log2FoldChange) > 1, 
]

biomarkers$Biomarker <- ifelse(
  biomarkers$log2FoldChange > 0, "Resistance", "Response"
)
write.csv(biomarkers, "ML/Final Result for NB/lasso_biomarkers.csv", row.names = FALSE)

#RFE-RF rankining

# Use your training expression matrix X and lasso_genes_filtered (gene symbols)
X_lasso <- X[, lasso_genes_filtered, drop = FALSE]  # or use only your training set if needed

y_factor <- factor(y, levels = lvl)                 # Use your full class vector and levels
names(y_factor) <- rownames(X)                      # Assign sample IDs if not already set
# Subset if using only some samples (e.g., only training samples)
library(randomForest)
set.seed(123)  # For reproducibility

rf_fit <- randomForest(x = X_lasso, y = y_factor, importance = TRUE)
rf_importance <- importance(rf_fit, type = 2)        # MeanDecreaseGini
rf_importance_df <- data.frame(Gene = rownames(rf_importance), Importance = rf_importance[, 1])
rf_importance_df <- rf_importance_df[order(-rf_importance_df$Importance), ]   # Sort descending
write.csv(rf_importance_df, "ML/Final Result for NB/rf_ranking_lasso_genes.csv", row.names = FALSE)


#Venn Diagram

# Load your lists
rf_ranking <- read.csv("ML/Final Result for NB/rf_ranking_lasso_genes.csv")  # Ranked gene list
# Install the readxl package (only need to do this once)
#install.packages("readxl")
# Load the package every session before using its functions
library(readxl)
# Now read your Excel file
biomarkers <- read_excel("ML/Final Result for NB/Significant_Genes_From_Deseq.xlsx", sheet = 1)

# Get gene names
ranked_genes <- as.character(rf_ranking$Gene)
biomarker_genes <- as.character(biomarkers$Gene)

library(VennDiagram)
venn.plot <- venn.diagram(
  x = list(
    "RF Ranked Genes" = ranked_genes,
    "Stat/DE Biomarkers" = biomarker_genes
  ),
  filename = NULL,
  fill = c("skyblue", "salmon"),
  alpha = 0.5,
  cex = 2,
  cat.cex = 2,
  main = "Overlap: RF-Predictive and Statistical Biomarkers"
)
grid::grid.draw(venn.plot)

library(VennDiagram)

# Set up the PDF device and file name
pdf("ML/Final Result for NB/venn_diagram_rf_vs_biomarker.pdf", width = 8, height = 8)  # Adjust size as needed

# Draw the Venn diagram (will be written to the PDF)
grid::grid.draw(venn.plot)

# Close the PDF device to save the file
dev.off()

# Compute overlap statistics
n_rf_only <- sum(ranked_genes %in% ranked_genes & !(ranked_genes %in% biomarker_genes))
n_biom_only <- sum(biomarker_genes %in% biomarker_genes & !(biomarker_genes %in% ranked_genes))
n_both <- sum(ranked_genes %in% biomarker_genes)
n_rf_total <- length(ranked_genes)
n_biom_total <- length(biomarker_genes)

summary_tab <- data.frame(
  Category = c("RF Ranked Only", "Biomarker Only", "Both", "Total RF Ranked", "Total Biomarker"),
  N_Genes = c(n_rf_only, n_biom_only, n_both, n_rf_total, n_biom_total)
)
knitr::kable(summary_tab)

overlap_genes <- intersect(biomarker_genes, ranked_genes)
write.csv(data.frame(Gene = overlap_genes), "ML/Final Result for NB/overlap_genes.csv", row.names = FALSE)
overlap_info <- biomarkers[biomarkers$Gene %in% overlap_genes, ]
write.csv(overlap_info, "ML/Final Result for NB/overlap_genes_with_stats.csv", row.names = FALSE)

#--END---check whether each gene is a biomarker for resistance or response


#------End-------Check top Genes up or down resistance or response

# --- Output results ---
NB_confmat_summary_df <- do.call(rbind, NB_confmat_summary_list)
print(NB_confmat_summary_df)
write.csv(NB_confmat_summary_df, "ML/Final Result for NB/NB_AllFolds_ConfusionSummary.csv", row.names=FALSE)

write.csv(gene_count_log, "ML/Final Result for NB/nb_gene_count_log.csv", row.names=FALSE)


# Collect summary metrics per nfilter after all folds:
all_summary <- data.frame()
for (n in nfilters) {
  per_n <- NB_confmat_summary_df[NB_confmat_summary_df$nfilter == n, ]
  row <- data.frame(
    nfilter = n,
    mean_Accuracy = mean(per_n$Accuracy, na.rm=TRUE),
    mean_F1 = mean(per_n$F1, na.rm=TRUE),
    mean_Sensitivity = mean(per_n$Sensitivity, na.rm=TRUE),
    mean_Specificity = mean(per_n$Specificity, na.rm=TRUE),
    mean_Precision = mean(per_n$Precision, na.rm=TRUE)
  )
  all_summary <- rbind(all_summary, row)
}
print(all_summary)
write.csv(all_summary, "ML/Final Result for NB/NB_Filter_Best_Scenario_Summary.csv", row.names=FALSE)

#Sort for best senario
best_idx <- which.max(all_summary$mean_Accuracy)   # Change to mean_F1 for F1 score
best_scenario <- all_summary[best_idx, ]

cat("\nBest scenario based on mean Accuracy:\n")
print(best_scenario)

write.csv(best_scenario, "ML/Final Result for NB/NB_BestScenario.csv", row.names=FALSE)

#=============End===========================================
# Machine learning ("NB"),Nested CV
#=============End===========================================




# ================================================================
# Machine learning ("STACKED"),Nested CV
# ================================================================
suppressPackageStartupMessages({
  library(caret)
  library(glmnet)
  library(DMwR2)
  library(caretEnsemble)
  library(pROC)
  library(dplyr)
})

set.seed(123)

# ---------------------------
# CONFIGURATION
# ---------------------------
nfilters <- c(50, 100, 200, 500, 1000, 2000)
k_outer  <- 10
k_inner  <- 3
out_dir  <- "L/Sinal Result for STACKED"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------
# PREP DATA
# ---------------------------
y <- factor(y)
lvl <- levels(y)
if (length(lvl) != 2) stop("This script assumes binary classification.")
pos_class <- lvl[2]
y <- stats::relevel(y, ref = pos_class)
lvl <- levels(y)
colnames(X) <- make.names(colnames(X), unique = TRUE)
outer_folds <- createFolds(y, k = k_outer, returnTrain = FALSE, list = TRUE)

STACKED_confmat_summary_list <- list()
gene_count_log <- data.frame()

cat("Total samples:", length(y),
    " | Class distribution:", paste(names(table(y)), table(y), collapse = ", "), "\n")
cat("Positive class set to:", pos_class, "\n")

#--------------------------------------------
# 1. MAIN LOOP
#--------------------------------------------
for (n in nfilters) {
  cat("\n============================\n")
  cat(sprintf("Running filter size: %d\n", n))
  cat("============================\n")
  
  for (fold in seq_along(outer_folds)) {
    cat(sprintf("\n--- Fold %d/%d | nfilter=%d ---\n", fold, k_outer, n))
    
    test_idx  <- outer_folds[[fold]]
    train_idx <- setdiff(seq_len(nrow(X)), test_idx)
    
    X_train <- X[train_idx, , drop = FALSE]
    X_test  <- X[test_idx,  , drop = FALSE]
    y_train <- factor(y[train_idx], levels = lvl)
    y_test  <- factor(y[test_idx],  levels = lvl)
    
    cat("Train:", length(train_idx), "Test:", length(test_idx), "\n")
    
    inner_folds <- createFolds(y_train, k = k_inner, returnTrain = TRUE, list = TRUE)
    
    # ---------------------------
    # 1. FEATURE SELECTION
    # ---------------------------
    vars <- apply(X_train, 2, var)
    top_genes <- names(sort(vars, decreasing = TRUE))[seq_len(min(n, length(vars)))]
    class_counts <- table(y_train)
    use_lasso <- all(class_counts >= 5)
    
    if (use_lasso) {
      y_bin <- ifelse(y_train == pos_class, 1, 0)
      lasso_cv <- try(
        cv.glmnet(as.matrix(X_train[, top_genes, drop = FALSE]), y_bin,
                  family = "binomial", alpha = 1,
                  nfolds = max(3, k_inner), lambda.min.ratio = 1e-4),
        silent = TRUE
      )
      if (inherits(lasso_cv, "try-error")) {
        lasso_genes <- top_genes
      } else {
        idx <- which(as.numeric(coef(lasso_cv, s = "lambda.min")) != 0)
        lasso_genes <- setdiff(rownames(coef(lasso_cv, s = "lambda.min"))[idx], "(Intercept)")
        if (length(lasso_genes) == 0) lasso_genes <- top_genes
      }
    } else lasso_genes <- top_genes
    
    # RFE refinement
    X_lasso <- X_train[, lasso_genes, drop = FALSE]
    sizes <- pmin(c(5, 10, 15, 20), ncol(X_lasso)); if (min(sizes) < 2) sizes <- 2
    rfe_ctrl <- rfeControl(functions = rfFuncs, method = "cv", number = max(3, k_inner))
    rfe_result <- try(rfe(X_lasso, y_train, sizes = sizes, rfeControl = rfe_ctrl), silent = TRUE)
    selected_genes <- if (!inherits(rfe_result, "try-error") &&
                          !is.null(rfe_result$optVariables) &&
                          length(rfe_result$optVariables) > 0)
      rfe_result$optVariables else lasso_genes
    
    gene_count_log <- rbind(gene_count_log, data.frame(
      Model = "stacked", nfilter = n, Fold = fold,
      Variance_Before = ncol(X_train), Variance_After = length(top_genes),
      LASSO_Before = length(top_genes), LASSO_After = length(lasso_genes),
      RFE_Before = length(lasso_genes), RFE_After = length(selected_genes)
    ))
    
    # ---------------------------
    # 2. TRAIN/TEST PREP
    # ---------------------------
    X_train_fs <- as.data.frame(X_train[, selected_genes, drop = FALSE])
    X_test_fs  <- as.data.frame(X_test[,  selected_genes, drop = FALSE])
    
    if (ncol(X_train_fs) < 2 || length(unique(y_train)) < 2) {
      STACKED_confmat_summary_list[[paste0("n_", n, "_fold_", fold)]] <-
        data.frame(nfilter = n, Fold = fold, Accuracy = NA, F1 = NA, AUC = NA, MCC = NA,
                   Reason = "Insufficient data")
      next
    }
    
    X_train_fs[] <- lapply(X_train_fs, function(x) as.numeric(as.character(x)))
    X_test_fs[]  <- lapply(X_test_fs,  function(x) as.numeric(as.character(x)))
    missing_vars <- setdiff(colnames(X_train_fs), colnames(X_test_fs))
    for (mv in missing_vars) X_test_fs[[mv]] <- 0
    X_test_fs <- X_test_fs[, colnames(X_train_fs), drop = FALSE]
    
    # ---------------------------
    # 3. BASE LEARNERS + ENSEMBLE
    # ---------------------------
    sampling_method <- if (min(table(y_train)) >= 10) "smote" else NULL
    stack_ctrl <- trainControl(
      method = "cv", number = k_inner, index = inner_folds,
      savePredictions = "final", classProbs = TRUE,
      summaryFunction = twoClassSummary, sampling = sampling_method
    )
    
    base_models <- if (length(train_idx) < 50) c("rf", "glmnet") else c("rf", "glmnet", "svmRadial")
    model_list <- try(
      caretList(x = X_train_fs, y = y_train, trControl = stack_ctrl,
                methodList = base_models, metric = "ROC", tuneLength = 2),
      silent = TRUE
    )
    
    if (inherits(model_list, "try-error") || length(model_list) == 0) {
      model_list <- list()
      model_list$rf <- train(x = X_train_fs, y = y_train,
                             method = "rf", metric = "ROC",
                             trControl = stack_ctrl, tuneLength = 2)
    }
    
    stacked_fit <- if (length(model_list) > 1) {
      try(caretEnsemble(model_list), silent = TRUE)
    } else model_list[[1]]
    
    # ---------------------------
    # 4. PREDICTION & EVALUATION
    # ---------------------------
    preds <- preds_prob <- NULL
    try({
      preds <- predict(stacked_fit, newdata = X_test_fs)
      preds_prob <- suppressMessages(
        predict(stacked_fit, newdata = X_test_fs, type = "prob")
      )
    }, silent = TRUE)
    
    if (is.null(preds) || length(preds) != nrow(X_test_fs)) {
      if (!is.null(model_list$rf)) {
        preds <- predict(model_list$rf, newdata = X_test_fs)
        preds_prob <- predict(model_list$rf, newdata = X_test_fs, type = "prob")
      } else {
        STACKED_confmat_summary_list[[paste0("n_", n, "_fold_", fold)]] <-
          data.frame(nfilter = n, Fold = fold, Accuracy = NA, F1 = NA, AUC = NA, MCC = NA,
                     Reason = "Prediction failed")
        next
      }
    }
    
    preds  <- factor(as.character(preds), levels = lvl)
    y_test <- factor(as.character(y_test), levels = lvl)
    
    cm <- confusionMatrix(preds, y_test)
    tbl <- as.matrix(cm$table)
    TP <- tbl[2,2]; TN <- tbl[1,1]; FP <- tbl[1,2]; FN <- tbl[2,1]
    Sensitivity <- cm$byClass["Sensitivity"]
    Specificity <- cm$byClass["Specificity"]
    Precision <- cm$byClass["Pos Pred Value"]
    F1 <- ifelse((2*TP+FP+FN)>0, 2*TP/(2*TP+FP+FN), NA_real_)
    Accuracy <- unname(cm$overall["Accuracy"])
    
    AUC <- tryCatch({
      as.numeric(roc(response = as.numeric(y_test == pos_class),
                     predictor = preds_prob[, pos_class])$auc)
    }, error = function(e) NA)
    
    MCC <- tryCatch({
      num <- (TP*TN - FP*FN)
      den <- sqrt((TP+FP)*(TP+FN)*(TN+FP)*(TN+FN))
      if (den == 0) NA else num/den
    }, error = function(e) NA)
    
    STACKED_confmat_summary_list[[paste0("n_", n, "_fold_", fold)]] <- data.frame(
      nfilter = n, Fold = fold, TP = TP, TN = TN, FP = FP, FN = FN,
      Sensitivity = Sensitivity, Specificity = Specificity,
      Precision = Precision, F1 = F1, Accuracy = Accuracy,
      AUC = AUC, MCC = MCC, Reason = "OK"
    )
  }
}

#--------------------------------------------
# 2. RESULTS & SUMMARIES — FINAL ROBUST VERSION
#--------------------------------------------


# 1. Flatten all list or S4 columns 
STACKED_confmat_summary_list <- lapply(STACKED_confmat_summary_list, function(df) {
  df[] <- lapply(df, function(col) {
    if (is.list(col) || inherits(col, "Rle") || inherits(col, "auc")) {
      return(suppressWarnings(as.numeric(unlist(col))))
    } else return(col)
  })
  df
})

# 2. Combine all folds 
STACKED_confmat_summary <- do.call(rbind, STACKED_confmat_summary_list)

# 3. Force numeric types for all metrics ---
numeric_cols <- c("Accuracy","AUC","F1","MCC","Precision","Sensitivity",
                  "Specificity","TP","TN","FP","FN")
for (col in intersect(numeric_cols, names(STACKED_confmat_summary))) {
  STACKED_confmat_summary[[col]] <-
    suppressWarnings(as.numeric(unlist(STACKED_confmat_summary[[col]])))
}

# 4. Save full per-fold results --
out_dir <- "D:/Research_Last/1- Wafa_PhD/1- Three studies togather/1- Output of Nextflow for 3 studies/Final/ML/Final Result for STACKED"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(STACKED_confmat_summary,
          file.path(out_dir, "TSTACKED_ConfMat_Summary.csv"),
          row.names = FALSE)

# 5. Compute overall statistics ---
summary_stats <- STACKED_confmat_summary %>%
  summarise(
    Mean_Accuracy = mean(Accuracy, na.rm = TRUE),
    SD_Accuracy   = sd(Accuracy, na.rm = TRUE),
    Mean_AUC      = mean(AUC, na.rm = TRUE),
    SD_AUC        = sd(AUC, na.rm = TRUE),
    Mean_F1       = mean(F1, na.rm = TRUE),
    SD_F1         = sd(F1, na.rm = TRUE),
    Mean_MCC      = mean(MCC, na.rm = TRUE),
    SD_MCC        = sd(MCC, na.rm = TRUE)
  )

write.csv(summary_stats,
          file.path(out_dir, "STACKED_Summary_Stats.csv"),
          row.names = FALSE)

# 6. Identify best fold (highest AUC) ---
if (any(!is.na(STACKED_confmat_summary$AUC))) {
  STACKED_confmat_summary$AUC <- suppressWarnings(
    as.numeric(unlist(STACKED_confmat_summary$AUC))
  )
  best_fold <- STACKED_confmat_summary[
    which.max(STACKED_confmat_summary$AUC), , drop = FALSE
  ]
  
  cat("\n==============================\n")
  cat(" BEST FOLD SUMMARY\n")
  cat("==============================\n")
  print(best_fold)
} else {
  cat("\n No valid AUC values found.\n")
}

# 7. Display overall summary ---
cat("\n==============================\n")
cat(" Mean ± SD Summary\n")
cat("==============================\n")
print(summary_stats)
cat("\n All results saved to:", normalizePath(out_dir), "\n")


# 8. Visualisation of Fold Performance
ggplot(STACKED_confmat_summary, aes(x = factor(Fold), y = Accuracy,
                                    group = factor(nfilter), color = factor(nfilter))) +
  geom_line() + geom_point(size = 3) +
  geom_text(aes(label = sprintf("%.2f", Accuracy)), vjust = -0.6, size = 3) +
  labs(title = "Accuracy across folds", x = "Fold", y = "Accuracy",
       color = "nfilter") +
  theme_minimal(base_size = 12)

ggplot(STACKED_confmat_summary, aes(x = factor(Fold), y = AUC,
                                    group = factor(nfilter), color = factor(nfilter))) +
  geom_line() + geom_point(size = 3) +
  geom_text(aes(label = sprintf("%.2f", AUC)), vjust = -0.6, size = 3) +
  labs(title = "AUC across folds", x = "Fold", y = "AUC",
       color = "nfilter") +
  theme_minimal(base_size = 12)



 
#--------------------------------------------
# 3. RESULTS & SUMMARIES — FINAL ROBUST VERSION
#--------------------------------------------

# Flatten all list or S4 columns
STACKED_confmat_summary_list <- lapply(STACKED_confmat_summary_list, function(df) {
  df[] <- lapply(df, function(col) {
    if (is.list(col) || inherits(col, "Rle") || inherits(col, "auc")) {
      return(suppressWarnings(as.numeric(unlist(col))))
    } else return(col)
  })
  df
})

# Combine all folds
STACKED_confmat_summary <- do.call(rbind, STACKED_confmat_summary_list)

# Force numeric types for all metrics
numeric_cols <- c("Accuracy","AUC","F1","MCC","Precision","Sensitivity",
                  "Specificity","TP","TN","FP","FN")
for (col in intersect(numeric_cols, names(STACKED_confmat_summary))) {
  STACKED_confmat_summary[[col]] <-
    suppressWarnings(as.numeric(unlist(STACKED_confmat_summary[[col]])))
}

# Save full per-fold results
out_dir <- "D:/Research_Last/1- Wafa_PhD/1- Three studies togather/1- Output of Nextflow for 3 studies/Final/ML/Final Result for STACKED"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(STACKED_confmat_summary,
          file.path(out_dir, "TSTACKED_ConfMat_Summary.csv"),
          row.names = FALSE)

# Compute overall statistics
summary_stats <- STACKED_confmat_summary %>%
  summarise(
    Mean_Accuracy = mean(Accuracy, na.rm = TRUE),
    SD_Accuracy   = sd(Accuracy, na.rm = TRUE),
    Mean_AUC      = mean(AUC, na.rm = TRUE),
    SD_AUC        = sd(AUC, na.rm = TRUE),
    Mean_F1       = mean(F1, na.rm = TRUE),
    SD_F1         = sd(F1, na.rm = TRUE),
    Mean_MCC      = mean(MCC, na.rm = TRUE),
    SD_MCC        = sd(MCC, na.rm = TRUE)
  )

write.csv(summary_stats,
          file.path(out_dir, "STACKED_Summary_Stats.csv"),
          row.names = FALSE)

# Identify best fold (highest AUC) and save it as Best Scenario
if (any(!is.na(STACKED_confmat_summary$AUC))) {
  STACKED_confmat_summary$AUC <- suppressWarnings(
    as.numeric(unlist(STACKED_confmat_summary$AUC))
  )
  best_fold <- STACKED_confmat_summary[
    which.max(STACKED_confmat_summary$AUC), , drop = FALSE
  ]
  
  # Save the best scenario
  best_file <- file.path(out_dir, "STACKED_Best_Scenario.csv")
  write.csv(best_fold, best_file, row.names = FALSE)
  
  cat("\n==============================\n")
  cat(" BEST FOLD (SCENARIO) SUMMARY\n")
  cat("==============================\n")
  print(best_fold)
  cat("\n Best scenario saved to:", normalizePath(best_file), "\n")
  
} else {
  cat("\n No valid AUC values found.\n")
}

# Display overall summary
cat("\n==============================\n")
cat(" Mean ± SD Summary\n")
cat("==============================\n")
print(summary_stats)
cat("\n✅ All results saved to:", normalizePath(out_dir), "\n")

# ============End====================================================
# Machine learning ("STACKED"),Nested CV
# ============End====================================================

#================================================================
#                        DEEP LEARNING 
#================================================================
cat("\n\n===================== DEEP LEARNING =====================\n")

# ==================================================================
# Deep Learning ("CNN", "DNN")
# ==================================================================

# --- Load required libraries ---
library(keras)
library(dplyr)
library(caret)
library(glmnet)
library(randomForest)
library(smotefamily)
library(pROC)
library(mltools)

# --- USER SETTINGS ---
set.seed(123)
nfilters <- c(50, 100, 200, 500, 1000, 2000)
dl_methods <- c("dnn", "cnn")
k_outer <- 10
k_inner <- 3
kernel_size <- 3 # Conv1D kernel
pool_size <- 2   # MaxPooling1D pool size

# --- Load your data here ---
# dat <- read.csv("your_data.csv")
# X <- as.matrix(dat[, -1])
# y <- as.factor(dat$label)

results_all <- list()
fold_detail_list <- list()
feature_selection_log <- list()

for (dl in dl_methods) {
  cat("\nRunning:", dl, "\n")
  results_all[[dl]] <- list()
  for (n in nfilters) {
    cat("  nfilter:", n, "\n")
    folds_outer <- createFolds(y, k = k_outer, list = TRUE)
    fold_results <- list()
    for (f in seq_along(folds_outer)) {
      train_idx <- setdiff(1:nrow(X), folds_outer[[f]])
      test_idx  <- folds_outer[[f]]
      X_train <- X[train_idx, ]
      y_train <- y[train_idx]
      X_test  <- X[test_idx, ]
      y_test  <- y[test_idx]
      
      best_auc <- 0
      best_model <- NULL
      best_features <- NULL
      best_gene_stages <- NULL
      folds_inner <- createFolds(y_train, k = k_inner, list = TRUE)
      for (fi in seq_along(folds_inner)) {
        val_idx <- folds_inner[[fi]]
        inn_train_idx <- setdiff(1:length(y_train), val_idx)
        xtr <- X_train[inn_train_idx, ]
        ytr <- y_train[inn_train_idx]
        xval <- X_train[val_idx, ]
        yval <- y_train[val_idx]
        
        initial_gene_names <- colnames(xtr)
        
        # --- (1) Variance filtering ---
        variances <- apply(xtr, 2, var)
        vkeep <- which(variances > 0)
        xtr_v <- xtr[, vkeep, drop=FALSE]
        xval_v <- xval[, vkeep, drop=FALSE]
        var_filtered_genes <- colnames(xtr_v)
        
        # --- (2) LASSO selection ---
        ytr_num <- as.numeric(as.factor(ytr)) - 1
        cvfit <- cv.glmnet(xtr_v, ytr_num, family="binomial", alpha=1, nfolds=3, type.measure="auc")
        coefs <- coef(cvfit, s = "lambda.min")
        lasso_idx <- which(as.numeric(coefs) != 0)[-1] 
        if (length(lasso_idx) < min(8, ncol(xtr_v))) {
          lasso_idx <- order(-variances[vkeep])[1:min(8, ncol(xtr_v))]
        }
        xtr_lasso <- xtr_v[, lasso_idx, drop=FALSE]
        xval_lasso <- xval_v[, lasso_idx, drop=FALSE]
        lasso_genes <- colnames(xtr_v)[lasso_idx]
        
        # --- (3) RFE with dynamic sizes ---
        num_lasso_features <- ncol(xtr_lasso)
        sizes <- unique(round(c(0.05, 0.1, 0.25, 0.5, 1.0) * num_lasso_features))
        sizes <- sizes[sizes > 0 & sizes <= num_lasso_features]
        f_final <- NULL
        if (length(unique(ytr)) > 1 && length(sizes) > 0) {
          try_rfe <- try(
            rfe_fit <- rfe(x=xtr_lasso, y=as.factor(ytr),
                           sizes=sizes,
                           rfeControl = rfeControl(functions = rfFuncs, method = "cv", number = 2)),
            silent = TRUE
          )
          if (inherits(try_rfe, "try-error")) {
            warning("RFE failed, fallback to LASSO features.")
            f_final <- colnames(xtr_lasso)[1L]
          } else {
            f_final <- predictors(rfe_fit)
            if(length(f_final) == 0) f_final <- colnames(xtr_lasso)[1L]
          }
        } else {
          warning("Too few LASSO features after selection, fallback.")
          f_final <- colnames(xtr_lasso)[1L]
        }
        xtr_sel <- xtr_lasso[, f_final, drop=FALSE]
        xval_sel <- xval_lasso[, f_final, drop=FALSE]
        rfe_genes <- f_final
        
        feature_selection_log[[paste(dl, n, f, fi, sep="_")]] <- list(
          initial = initial_gene_names,
          after_variance = var_filtered_genes,
          after_lasso = lasso_genes,
          after_rfe = rfe_genes
        )
        
        # --- SMOTE ---
        min_samp <- min(table(ytr))
        K_use <- min(5, min_samp - 1); if (K_use < 1) K_use <- 1
        if(length(unique(ytr)) > 1 && min_samp > 1) {
          smoted <- tryCatch({ SMOTE(X = as.data.frame(xtr_sel), target = ytr, K = K_use) }, error = function(e) NULL)
          if (!is.null(smoted)) {
            xtr_sm <- as.matrix(smoted$data[, !(colnames(smoted$data) %in% 'class')])
            ytr_sm <- smoted$data$class
          } else { xtr_sm <- as.matrix(xtr_sel); ytr_sm <- ytr }
        } else { xtr_sm <- as.matrix(xtr_sel); ytr_sm <- ytr }
        classmap <- c("sensitive"="0","resistant"="1","0"="0","1"="1")
        ytr_sm_bin <- as.character(classmap[as.character(ytr_sm)])
        yval_bin <- as.character(classmap[as.character(yval)])
        ytr_sm_oh <- to_categorical(as.numeric(ytr_sm_bin))
        yval_oh <- to_categorical(as.numeric(yval_bin))
        
        # --- Model creation with CNN robust checking ---
        if (dl == "dnn") {
          model <- keras_model_sequential() %>%
            layer_dense(units = 64, activation = "relu", input_shape = ncol(xtr_sm)) %>%
            layer_dropout(0.3) %>%
            layer_dense(units = 32, activation = "relu") %>%
            layer_dropout(0.3) %>%
            layer_dense(units = 2, activation = "softmax")
        }
        if (dl == "cnn") {
          # If not enough features for Conv1D, skip this fold
          output_width <- ncol(xtr_sm) - kernel_size + 1
          actual_pool_size <- min(pool_size, output_width)
          if (ncol(xtr_sm) < kernel_size || output_width < 1 || actual_pool_size < 1) {
            warning(paste("CNN skipped: features=", ncol(xtr_sm),
                          "kernel_size=", kernel_size,
                          "conv_output=", output_width,
                          "pool_size=", actual_pool_size,
                          "--- skipping this fold."))
            next
          }
          model <- keras_model_sequential() %>%
            layer_reshape(target_shape = c(ncol(xtr_sm), 1), input_shape = ncol(xtr_sm)) %>%
            layer_conv_1d(filters = 32, kernel_size = kernel_size, activation = "relu") %>%
            layer_max_pooling_1d(pool_size = actual_pool_size) %>%
            layer_flatten() %>%
            layer_dense(units = 32, activation = "relu") %>%
            layer_dropout(0.3) %>%
            layer_dense(units = 2, activation = "softmax")
        }
        model %>% compile(loss = "categorical_crossentropy", optimizer = "adam", metrics = c("accuracy"))
        model %>% fit(xtr_sm, ytr_sm_oh, epochs = 30, batch_size = 16, verbose = 0, validation_data = list(as.matrix(xval_sel), yval_oh))
        prob_val <- model %>% predict(as.matrix(xval_sel))
        auc_val <- tryCatch({ as.numeric(roc(as.numeric(yval_bin), prob_val[,2])$auc) }, error = function(e) NA)
        if (!is.na(auc_val) && auc_val > best_auc) {
          best_model <- model
          best_auc <- auc_val
          best_features <- rfe_genes
          best_gene_stages <- list(
            initial = initial_gene_names,
            after_variance = var_filtered_genes,
            after_lasso = lasso_genes,
            after_rfe = rfe_genes
          )
        }
      } # end inner
      
      X_test_sel <- X_test[, best_features, drop=FALSE]
      y_test_bin <- as.character(classmap[as.character(y_test)])
      prob_test <- best_model %>% predict(as.matrix(X_test_sel))
      pred_test <- ifelse(prob_test[,2] > 0.5, "1", "0")
      pred_test_factor <- factor(pred_test, levels = c("0","1"))
      y_test_factor <- factor(y_test_bin, levels = c("0","1"))
      if(length(unique(y_test_factor))==2 && length(unique(pred_test_factor))==2) {
        cm <- confusionMatrix(pred_test_factor, y_test_factor, positive="1")
        mcc <- as.numeric(mltools::mcc(pred = as.numeric(pred_test_factor), actual = as.numeric(y_test_factor)))
        kappa <- as.numeric(cm$overall["Kappa"])
        precision <- as.numeric(cm$byClass["Precision"])
        recall <- as.numeric(cm$byClass["Recall"])
        f1 <- as.numeric(cm$byClass["F1"])
        auc <- tryCatch({ as.numeric(roc(as.numeric(y_test_bin), prob_test[,2])$auc) }, error = function(e) NA)
        cm_mat <- as.matrix(cm$table)
        TN <- as.numeric(cm_mat[1,1])
        FP <- as.numeric(cm_mat[1,2])
        FN <- as.numeric(cm_mat[2,1])
        TP <- as.numeric(cm_mat[2,2])
        accuracy <- as.numeric(cm$overall["Accuracy"])
      } else {
        cm <- NA; mcc <- NA; kappa <- NA; precision <- NA; recall <- NA; f1 <- NA; auc <- NA
        TN <- FP <- FN <- TP <- accuracy <- NA
      }
      fold_results[[f]] <- list(
        AUC = auc, Accuracy = accuracy, MCC = mcc, Kappa = kappa,
        Precision = precision, Recall = recall, F1 = f1,
        confusion = if(is.na(cm)[1]) NA else cm$table
      )
      fold_detail_list[[length(fold_detail_list)+1]] <- data.frame(
        Model = dl, nfilter = n, Fold = f, TP = TP, FP = FP, TN = TN, FN = FN,
        Accuracy = accuracy, AUC = auc, MCC = mcc, Kappa = kappa,
        Precision = precision, Recall = recall, F1 = f1, stringsAsFactors=FALSE
      )
      feature_selection_log[[paste(dl, n, f, "outer", sep="_")]] <- best_gene_stages
    }
    getm <- function(x) mean(suppressWarnings(as.numeric(unlist(lapply(fold_results, `[[`, x)))), na.rm=TRUE)
    getsd <- function(x) sd(suppressWarnings(as.numeric(unlist(lapply(fold_results, `[[`, x)))), na.rm=TRUE)
    summary_df <- data.frame(
      Model = dl, nfilter = n, 
      AUC = as.numeric(getm("AUC")), Acc = as.numeric(getm("Accuracy")), MCC = as.numeric(getm("MCC")),
      Kappa = as.numeric(getm("Kappa")), Precision = as.numeric(getm("Precision")), Recall = as.numeric(getm("Recall")),
      F1 = as.numeric(getm("F1")), AUC_sd = as.numeric(getsd("AUC")),
      Acc_sd = as.numeric(getsd("Accuracy")), MCC_sd = as.numeric(getsd("MCC")), stringsAsFactors = FALSE)
    results_all[[dl]][[paste0("nfilter_", n)]] <- summary_df
    print(summary_df)
  }
}

summary_dl <- bind_rows(
  lapply(names(results_all), function(dl) {
    res_list <- results_all[[dl]]
    bind_rows(
      lapply(names(res_list), function(nf) {
        df <- res_list[[nf]]; df$Model <- dl; df
      })
    )
  })
)

feature_summary <- do.call(rbind, lapply(names(feature_selection_log), function(k) {
  d <- feature_selection_log[[k]]
  if (!is.null(d)) {
    data.frame(
      FoldID = k,
      n_initial = length(d$initial),
      n_variance = length(d$after_variance),
      n_lasso = length(d$after_lasso),
      n_rfe = length(d$after_rfe),
      genes_initial = paste(d$initial, collapse="|"),
      genes_variance = paste(d$after_variance, collapse="|"),
      genes_lasso = paste(d$after_lasso, collapse="|"),
      genes_rfe = paste(d$after_rfe, collapse="|"),
      stringsAsFactors=FALSE
    )
  }
}))

#---------------------------------
# Get genes names before and after
#---------------------------------------

initial_gene_names <- colnames(xtr)
var_filtered_genes <- colnames(xtr_v)
lasso_genes <- colnames(xtr_v)[lasso_idx]
rfe_genes <- f_final

cat(sprintf("Fold %s | Initial genes: %d\n", fi, length(initial_gene_names)))
cat("Names:", paste(initial_gene_names, collapse=", "), "\n")
cat(sprintf("After variance filter: %d\n", length(var_filtered_genes)))
cat("Names:", paste(var_filtered_genes, collapse=", "), "\n")
cat(sprintf("After LASSO: %d\n", length(lasso_genes)))
cat("Names:", paste(lasso_genes, collapse=", "), "\n")
cat(sprintf("After RFE(RF): %d\n", length(rfe_genes)))
cat("Names:", paste(rfe_genes, collapse=", "), "\n")


#-----------------------------------------

write.csv(feature_summary, "ML/CNN_DNN_with_FEATURES/FeatureSelectionStages.csv", row.names=FALSE)
fold_detail_df <- bind_rows(fold_detail_list)
write.csv(fold_detail_df, "ML/CNN_DNN_with_FEATURES/CNN_DNN_AllFolds_ConfusionSummary.csv", row.names=FALSE)
write.csv(summary_dl, "ML/CNN_DNN_with_FEATURES/CNN_DNN_FilterScenario_Summary.csv", row.names=FALSE)
best_row <- summary_dl[which.max(summary_dl$AUC), ]
write.csv(best_row, "ML/CNN_DNN_with_FEATURES/CNN_DNN_BestScenario.csv", row.names=FALSE)

df <- read.csv("ML/CNN_DNN_with_FEATURES/FeatureSelectionStages.csv", stringsAsFactors = FALSE)
df_short <- df
df_short$genes_lasso <- sapply(strsplit(df$genes_lasso, "\\|"), function(x) paste(head(x, 5), collapse=", "))
print(df_short[, c("FoldID","n_initial","n_lasso","genes_lasso","n_rfe","genes_rfe")])


# ==============End====================================================
# Deep Learning ("CNN", "DNN")
# ==============End====================================================


# ==================================================================
# Save everything to my_workspace.RData
# =================================================================

# Save everything to my_workspace.RData
save.image(file = "my_workspace.RData")

# ==============End====================================================
# Save everything to my_workspace.RData
# ==============End====================================================
