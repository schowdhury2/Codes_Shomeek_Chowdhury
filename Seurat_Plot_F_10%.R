library(Seurat)
library(ggplot2)
library(dplyr)
library(viridis)

# === Step 1: Read flux matrix (with age/tissue metadata at top)
flux_data <- read.delim("F:/PostDoc_UMich/Cell_Death_Proj/Single_Cell_Analysis/Mouse/M_FACS_10%/GSH_input.txt", 
                        header = FALSE, check.names = FALSE)

# Step 2: Extract metadata
cell_names <- as.character(unlist(flux_data[1, -1]))     # Row 1: cell names
tissues    <- as.character(unlist(flux_data[2, -1]))     # Row 2: tissue
ages       <- as.character(unlist(flux_data[3, -1]))     # Row 3: age

# Step 3: Extract flux values (reaction × cell matrix)
flux_values <- flux_data[-c(1:3), ]
rownames(flux_values) <- flux_values[, 1]
flux_values <- flux_values[, -1]
flux_values <- apply(flux_values, 2, as.numeric)
colnames(flux_values) <- cell_names

flux_values <- flux_values[apply(flux_values, 1, var) > 1e-8, ]

cat("Number of reactions (rows):", nrow(flux_values), "\n")

# === Step 4: Light cleaning - just remove all-NA and all-zero rows


# === Step 5: Metadata
meta_data <- data.frame(tissue = tissues, age = ages)
rownames(meta_data) <- cell_names

# === Step 6: Create Seurat object
seurat_obj <- CreateSeuratObject(counts = flux_values, meta.data = meta_data)

# === Step 7: Seurat processing
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj)

# === Step 8: Remove duplicate cells for tSNE
scaled_data <- GetAssayData(seurat_obj, layer = "scale.data")
scaled_cells <- t(scaled_data)
nondup <- !duplicated(scaled_cells)
seurat_obj <- subset(seurat_obj, cells = rownames(scaled_cells)[nondup])

# === Step 9: Dimensionality Reduction
seurat_obj <- RunUMAP(seurat_obj, dims = 1:10)
seurat_obj <- RunTSNE(seurat_obj, dims = 1:10)

# === Step 10: Plot UMAP (tissue)
TISSUE_UMAP

tissue_colors <- c(
  "brown adipose tissue"       = "blue",   # dark red
  "brain"                      = "darkgrey",   # dodger blue
  "heart"                      = "green",   # crimson
  "kidney"                     = "gold",   # gold
  "liver"                      = "darkorange",   # forest green
  "limb muscle"                = "hotpink",   # dark orange
  "lung"                       = "black",   # dark turquoise
  "bone marrow"                = "red",   # blue violet
  "pancreas"                   = "burlywood",   # hot pink
  "subcutaneous adipose tissue" = "darkolivegreen4", # light sea green
  "skin of body"               = "purple",   # orange red
  "spleen"                     = "brown4",   # slate blue
  "thymus"                     = "cyan"    # chartreuse
)


DimPlot(seurat_obj, reduction = "umap", group.by = "tissue", pt.size = 1) +
  scale_color_manual(values = tissue_colors) +
  ggtitle("FACS_GSH: Tissue clustering by flux values (n = 8064)") +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.8, colour = "black")
  )


TISSUE_TSNE

tissue_colors <- c(
  "brown adipose tissue"       = "blue",   # dark red
  "brain"                      = "darkgrey",   # dodger blue
  "heart"                      = "green",   # crimson
  "kidney"                     = "gold",   # gold
  "liver"                      = "darkorange",   # forest green
  "limb muscle"                = "hotpink",   # dark orange
  "lung"                       = "black",   # dark turquoise
  "bone marrow"                = "red",   # blue violet
  "pancreas"                   = "burlywood",   # hot pink
  "subcutaneous adipose tissue" = "darkolivegreen4", # light sea green
  "skin of body"               = "purple",   # orange red
  "spleen"                     = "brown4",   # slate blue
  "thymus"                     = "cyan"    # chartreuse
)


DimPlot(seurat_obj, reduction = "tsne", group.by = "tissue", pt.size = 1) +
  scale_color_manual(values = tissue_colors) +
  ggtitle("FACS_GSH: Tissue clustering by flux values (n = 8064)") +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.8, colour = "black")
  )


AGE_UMAP

# Convert age to numeric (strip "m" and convert to number)
age_colors <- c(
  "1m"  = "#fed976",  # Pale yellow
  "3m"  = "#c2e699",  # Light green-yellow
  "18m" = "#78c679",  # Medium green
  "21m" = "#31a354",  # Darker green
  "24m" = "#2c7fb8",  # Blue
  "30m" = "#253494"   # Dark blue
)


DimPlot(seurat_obj, reduction = "umap", group.by = "age", pt.size = 1) +
  scale_color_manual(values = age_colors) +
  ggtitle("FACS_GSH: Age clustering by flux values (n = 8064)") +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.8, colour = "black")
  )


AGE_TSNE
age_colors <- c(
  "1m"  = "#fed976",  # Pale yellow
  "3m"  = "#c2e699",  # Light green-yellow
  "18m" = "#78c679",  # Medium green
  "21m" = "#31a354",  # Darker green
  "24m" = "#2c7fb8",  # Blue
  "30m" = "#253494"   # Dark blue
)

DimPlot(seurat_obj, reduction = "tsne", group.by = "age", pt.size = 1) +
  scale_color_manual(values = age_colors) +
  ggtitle("FACS_GSH: Age clustering by flux values (n = 8064)") +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 13),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.line = element_line(linewidth = 0.8, colour = "black")
  )
