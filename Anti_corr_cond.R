# Load libraries
library(tidyverse)
library(pheatmap)

# Read the data
flux_data <- read.table(
  "F:/PostDoc_UMich/Cell_Death_Proj/corr_Bmax.txt",
  header = TRUE, sep = "\t",
  stringsAsFactors = FALSE, check.names = FALSE
)

# Read condition order file
# Must contain headers: Condition and Group
cond_order_df <- read.table(
  "F:/PostDoc_UMich/Cell_Death_Proj/DM_order.txt",
  header = TRUE, sep = "\t",
  stringsAsFactors = FALSE, check.names = FALSE
)

stopifnot(all(c("Condition", "Group") %in% colnames(cond_order_df)))

# Group colors
grp_cols <- c(
  "Cell Death"    = "#E41A1C",
  "Quiescence"    = "#4DAF4A",
  "Proliferation" = "#377EB8",
  "Senescence"    = "#FF7F00",
  "Aging"         = "#A65628"
)

# Extract flux matrix (columns 3:58 are conditions)
flux_matrix <- flux_data[, 3:58]
rownames(flux_matrix) <- flux_data$ReactionID

# Reorder conditions exactly as given in file
cond_order <- cond_order_df$Condition
cond_order <- cond_order[cond_order %in% colnames(flux_matrix)]
stopifnot(length(cond_order) > 1)

flux_matrix <- flux_matrix[, cond_order, drop = FALSE]

# Mapping ReactionID -> Pathway | ReactionID
reaction_pathway <- flux_data %>%
  select(ReactionID, Pathway) %>%
  distinct(ReactionID, .keep_all = TRUE) %>%
  mutate(Pathway_Label = paste(Pathway, ReactionID, sep = " | "))

# =========================================================
# Step 1: Find bottom 20 anti-correlated reaction pairs
# =========================================================
flux_matrix_t <- t(flux_matrix)

corr_matrix <- cor(
  flux_matrix_t,
  use = "pairwise.complete.obs",
  method = "pearson"
)

corr_long <- as.data.frame(as.table(corr_matrix)) %>%
  rename(Reaction1 = Var1, Reaction2 = Var2, Correlation = Freq) %>%
  filter(Reaction1 != Reaction2) %>%
  mutate(pair = map2_chr(Reaction1, Reaction2, ~ paste(sort(c(.x, .y)), collapse = "_"))) %>%
  distinct(pair, .keep_all = TRUE) %>%
  select(-pair)

corr_sorted <- corr_long %>%
  arrange(Correlation)

bottom_n <- 20
bottom_pairs <- corr_sorted %>% slice(1:bottom_n)

# EXACT reaction set from the bottom 20 anti-correlated pairs
selected_reactions <- unique(c(bottom_pairs$Reaction1, bottom_pairs$Reaction2))

cat("\nNumber of selected reactions:\n")
print(length(selected_reactions))

cat("\nSelected reactions used in the heatmap:\n")
print(selected_reactions)

# =========================================================
# Step 2: Plot THEIR VALUES across the 56 conditions
# rows = conditions, cols = reactions
# =========================================================
plot_matrix <- t(flux_matrix[selected_reactions, , drop = FALSE])

# Rename columns to Pathway | ReactionID
colnames(plot_matrix) <- reaction_pathway$Pathway_Label[
  match(colnames(plot_matrix), reaction_pathway$ReactionID)
]

# Keep rownames as conditions
rownames(plot_matrix) <- cond_order

# Row annotation for condition groups
annotation_row <- data.frame(
  Group = cond_order_df$Group[match(rownames(plot_matrix), cond_order_df$Condition)]
)
rownames(annotation_row) <- rownames(plot_matrix)

stopifnot(all(annotation_row$Group %in% names(grp_cols)))

annotation_colors <- list(Group = grp_cols)

# Purple -> white -> orange palette
purple_white_orange_palette <- colorRampPalette(
  c("#54278f", "white", "#fc9272")
)(100)

# Plot heatmap
# Plot heatmap
pheatmap(
  plot_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = purple_white_orange_palette,
  scale = "column",
  fontsize = 18,
  fontsize_row = 14,
  fontsize_col = 15,
  border_color = "black",
  linewidths = 0.4,
  legend = TRUE,
  angle_col = 90,
  treeheight_row = 0,
  treeheight_col = 0,
  cellwidth = 24,     # bigger boxes
  cellheight = 16,    # bigger boxes
  annotation_row = annotation_row,
  annotation_colors = annotation_colors,
  annotation_legend = FALSE
)