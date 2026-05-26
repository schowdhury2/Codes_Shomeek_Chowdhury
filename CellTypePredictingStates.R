library(ggplot2)
library(dplyr)

# Read data
data <- read.table("F:/PostDoc_UMich/Cell_Death_Proj/new 1.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Extract cell type (Tn / Int)
#data$CellType <- sub("_.*", "", data$Sample)   #For annie cells/SenNet

data$CellType <- sub("^([^_]+_[^_]+).*", "\\1", data$Sample)  #For embryo/senis cells

#data$Day <- as.numeric(sub(".*_(\\d+)d$", "\\1", data$CellType)) #For embryo cells
data$Day <- as.numeric(sub(".*_(\\d+)m$", "\\1", data$CellType))  #For senis cells 

data$CellType <- factor(data$CellType,levels = unique(data$CellType[order(data$Day)])) #For embryo/senis cells

# Set order of predicted groups (important for consistent stacking)
data$Predicted <- factor(data$Predicted,
                         levels = c("Proliferation", "Quiescence", "Aging", "Senescence", "Cell Death","Not_Senescence","No_class_passed_threshold"))

# Custom colors
grp_cols <- c(
  "Proliferation" = "#377EB8",
  "Quiescence"    = "#4DAF4A",
  "Aging"         = "#A65628",
  "Senescence"    = "#FF7F00",
  "Cell Death"    = "#E41A1C",
  "Not_Senescence"= "#984EA3",
  "No_class_passed_threshold" = "darkgrey"
)

# Count + percentage
plot_data <- data %>%
  group_by(CellType, Predicted) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(CellType) %>%
  mutate(
    Total = sum(Count),
    Percent = (Count / Total) * 100
  )

# Get total cells per bar (for labeling on top)
totals <- plot_data %>%
  distinct(CellType, Total)

# Plot
ggplot(plot_data, aes(x = CellType, y = Percent, fill = Predicted)) +
  geom_bar(stat = "identity") +
  
  # % labels inside stacks (optional but useful)
  geom_text(aes(label = ifelse(Percent > 5, sprintf("%.1f%%", Percent), "")),
            position = position_stack(vjust = 0.5),
            size = 4, color = "black") +
  
  # Total cell count on top
  geom_text(data = totals,
            aes(x = CellType, y = 102, label = paste0("n=", Total)),
            inherit.aes = FALSE,
            size = 5, fontface = "bold") +
  
  scale_fill_manual(values = grp_cols) +
  
  ylim(0, 105) +
  
  theme_minimal(base_size = 14) +
  labs(
    x = "Cell Type",
    y = "Percentage (%)",
    fill = "Predicted Group",
    title = "ATP Recon1 Senis"
  ) +
  theme(
    axis.text = element_text(face = "bold", color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )