# ==== Packages ====
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

# ==== Load data ====
data <- read.table("F:/PostDoc_UMich/Cell_Death_Proj/Obj_Input_R.txt",
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

# Columns:
# 1 = Condition
# 2..6 = Objectives
# 7 = Group
stopifnot(ncol(data) >= 7)

rownames(data) <- data[[1]]
expression_data  <- as.matrix(data[, 2:6, drop = FALSE])
condition_groups <- data[[7]]
names(condition_groups) <- rownames(data)

# ============================================================
# FLIP heatmap: Objectives as rows, Conditions as columns
# ============================================================
expression_data_flip <- t(expression_data)

# ============================================================
# Collapse subgroup names to main groups for top blocks
# ============================================================
col_groups <- as.character(condition_groups)

col_groups_main <- ifelse(grepl("^P_", col_groups), "Proliferation",
                          ifelse(grepl("^Q_", col_groups), "Quiescence",
                                 ifelse(grepl("^A_", col_groups), "Aging",
                                        ifelse(grepl("^S_", col_groups), "Senescence",
                                               ifelse(grepl("^CD_", col_groups), "Cell Death",
                                                      col_groups)))))

col_blocks <- factor(
  col_groups_main,
  levels = c("Proliferation", "Quiescence", "Aging", "Senescence", "Cell Death")
)

# ============================================================
# Group colors
# ============================================================
grp_cols <- c(
  "Proliferation" = "#377EB8",
  "Quiescence"    = "#4DAF4A",
  "Aging"         = "#A65628",
  "Senescence"    = "#FF7F00",
  "Cell Death"    = "#E41A1C"
)

# ============================================================
# Top annotation with group names
# ============================================================
top_ha <- HeatmapAnnotation(
  Group = anno_block(
    gp = gpar(fill = grp_cols),
    labels = c("Proliferation", "Quiescence", "Aging", "Senescence", "Cell Death"),
    labels_gp = gpar(col = "white", fontsize = 18, fontface = "bold")
  ),
  show_annotation_name = FALSE
)

# ============================================================
# Heatmap colors
# ============================================================
heatmap_colors <- colorRampPalette(c("blue", "white", "red"))(100)

# ============================================================
# Heatmap
# ============================================================
ht <- Heatmap(
  expression_data_flip,
  name = "Flux value",
  col = heatmap_colors,
  na_col = "grey40",
  
  # cluster objectives
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  
  # split columns by groups
  column_split = col_blocks,
  column_gap = unit(4, "mm"),
  top_annotation = top_ha,
  
  border = TRUE,
  
  # objective names on right in black
  row_names_side = "right",
  row_names_gp = gpar(col = "black", fontsize = 18, fontface = "bold"),
  
  # remove condition names
  show_column_names = FALSE,
  
  column_title = "Objectives × Conditions - Recon1 (GICS)",
  column_title_gp = gpar(fontsize = 24, fontface = "bold"),
  
  width = unit(60, "cm"),
  height = unit(10, "cm"),
  
  # cell borders
  cell_fun = function(j, i, x, y, w, h, fill) {
    grid.rect(x, y, w, h, gp = gpar(fill = NA, col = "black", lwd = 0.6))
  }
)

# ============================================================
# Draw (NO legends)
# ============================================================
ht_opt$message = FALSE

draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  show_heatmap_legend = FALSE,
  show_annotation_legend = FALSE
)