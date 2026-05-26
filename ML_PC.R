#install.packages("caret", dependencies = TRUE)
# --- Prerequisites ---
# install.packages(c("caret", "pROC", "e1071"), dependencies = TRUE)
library(caret)
library(pROC)
library(e1071)

## ==== INPUT / OUTPUT PATHS ====
pc_path_log     <- "F:/PostDoc_UMich/Cell_Death_Proj/Anova_input.txt"
pc_logistic_out <- "F:/PostDoc_UMich/Cell_Death_Proj/PC_LR_ATP_H.txt"
pc_svm_out      <- "F:/PostDoc_UMich/Cell_Death_Proj/PC_SVM_ATP_H.txt"

## ==== READ PCA DATA ====
pc_df <- read.table(pc_path_log,
                    header = TRUE,
                    sep = "\t",
                    stringsAsFactors = FALSE,
                    check.names = FALSE)

# Expect columns: Group, Condition, PC1, PC2, PC3
stopifnot(all(c("Group","PC1","PC2","PC3") %in% colnames(pc_df)))

pc_df$Group <- factor(pc_df$Group)
pcs    <- c("PC1","PC2","PC3")
groups <- levels(pc_df$Group)

## ==== trainControl: 5-fold CV, save predictions ====
ctrl <- trainControl(
  method = "cv",
  number = 5,
  classProbs = TRUE,        # so we can get probabilities
  savePredictions = "final" # needed to compute AUC manually
  # no summaryFunction here; we will compute AUC ourselves
)

logistic_results <- data.frame()
svm_results      <- data.frame()

## ==== LOOP OVER GROUPS (ONE-VS-REST) ====
for (g in groups) {
  cat("=== Group:", g, "vs Rest (PCs) ===\n")
  
  # One-vs-rest labels
  y <- ifelse(pc_df$Group == g, "Target", "Other")
  y <- factor(y, levels = c("Other","Target"))  # 'Target' is positive class
  
  X <- pc_df[, pcs, drop = FALSE]
  data_ml <- data.frame(X, Class = y)
  
  ## ---- Logistic Regression ----
  set.seed(123)
  glm_fit <- train(
    Class ~ .,
    data  = data_ml,
    method = "glm",
    family = "binomial",
    metric = "Accuracy",   # optimize Accuracy now
    trControl = ctrl
  )
  
  # Best Accuracy from caret
  best_row_glm <- glm_fit$results[which.max(glm_fit$results$Accuracy), ]
  acc_glm <- best_row_glm$Accuracy
  
  # Compute AUC manually from cross-val predictions
  auc_glm <- NA_real_
  if (!is.null(glm_fit$pred) && nrow(glm_fit$pred) > 0) {
    # glm_fit$pred has columns: obs, pred, Other, Target, etc.
    pred_df <- glm_fit$pred
    if ("Target" %in% colnames(pred_df)) {
      roc_obj <- try(
        roc(response  = pred_df$obs,
            predictor = pred_df$Target,
            levels    = c("Other","Target"),
            direction = "<"),
        silent = TRUE
      )
      if (!inherits(roc_obj, "try-error")) {
        auc_glm <- as.numeric(auc(roc_obj))
      }
    }
  }
  
  logistic_results <- rbind(
    logistic_results,
    data.frame(
      Group    = g,
      Model    = "Logistic",
      AUC      = auc_glm,
      Accuracy = acc_glm,
      stringsAsFactors = FALSE
    )
  )
  
  ## ---- SVM (linear kernel) ----
  set.seed(123)
  svm_fit <- train(
    Class ~ .,
    data  = data_ml,
    method = "svmLinear",
    metric = "Accuracy",
    trControl = ctrl
  )
  
  best_row_svm <- svm_fit$results[which.max(svm_fit$results$Accuracy), ]
  acc_svm <- best_row_svm$Accuracy
  
  auc_svm <- NA_real_
  if (!is.null(svm_fit$pred) && nrow(svm_fit$pred) > 0) {
    pred_df <- svm_fit$pred
    if ("Target" %in% colnames(pred_df)) {
      roc_obj2 <- try(
        roc(response  = pred_df$obs,
            predictor = pred_df$Target,
            levels    = c("Other","Target"),
            direction = "<"),
        silent = TRUE
      )
      if (!inherits(roc_obj2, "try-error")) {
        auc_svm <- as.numeric(auc(roc_obj2))
      }
    }
  }
  
  svm_results <- rbind(
    svm_results,
    data.frame(
      Group    = g,
      Model    = "SVM_linear",
      AUC      = auc_svm,
      Accuracy = acc_svm,
      stringsAsFactors = FALSE
    )
  )
}

## ==== SAVE RESULTS ====
write.table(logistic_results, pc_logistic_out,
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(svm_results, pc_svm_out,
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nPC-based Logistic results saved to:\n", pc_logistic_out, "\n")
cat("PC-based SVM results saved to:\n", pc_svm_out, "\n")

print(logistic_results)
print(svm_results)
