# Load necessary libraries
#install.packages("dplyr")
#install.packages("tidyr")
library(dplyr)
library(tidyr)

# Load flux data (150 reactions × 46 conditions)
flux_data <- read.table("F:/PostDoc_UMich/Cell_Death_Proj/Anova_input.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
# Define condition labels in the same order as columns
group_labels <- c(
  rep("Cell Death", 13),
  rep("Quiescence", 11),
  rep("Proliferation", 13),
  rep("Senescence", 9)
)

flux_columns <- colnames(flux_data)[3:ncol(flux_data)]

condition_labels <- c(
  rep("Cell Death", 13),    # First 13 columns ??? CD
  rep("Quiescence", 11),    # Next 11 columns ??? Q
  rep("Proliferation", 13), # Next 13 columns ??? P
  rep("Senescence", 9)      # Last 9 columns ??? S
)

# **Create a mapping of condition names to their group labels**
condition_mapping <- data.frame(Condition = flux_columns, Group = condition_labels, stringsAsFactors = FALSE)

# **Fix pivot_longer() to retain correct condition grouping**
flux_long <- flux_data %>%
  pivot_longer(cols = all_of(flux_columns), names_to = "Condition", values_to = "Flux") %>%
  left_join(condition_mapping, by = "Condition")  # Correctly map Group labels


# **Run ANOVA to test for significant flux changes**
anova_results <- flux_long %>%
  group_by(ReactionID, Pathway) %>%
  summarise(
    p_value = summary(aov(Flux ~ Group))[[1]][["Pr(>F)"]][1], 
    .groups = "drop"
  )

anova_results <- anova_results %>%
  mutate(adj_p_value = p.adjust(p_value, method = "fdr"))

# Filter significant results (p < 0.05 after FDR correction)
significant_fluxes <- anova_results %>%
  filter(adj_p_value < 0.05) %>%
  arrange(adj_p_value)


write.table(significant_fluxes, "significant_fluxes_150.txt", sep = "\t", row.names = FALSE, quote = FALSE)

# Print summary
print(paste("Total significant fluxes (p < 0.05, FDR corrected):", nrow(significant_fluxes)))



