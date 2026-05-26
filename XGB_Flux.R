# --- Prerequisites ---
# install.packages(c("xgboost", "pROC", "caret"), dependencies = TRUE)

library(xgboost)
library(pROC)
library(caret)

#### ==== INPUT / OUTPUT PATHS (EDIT THESE) ====
flux_path    <- "F:/PostDoc_UMich/Cell_Death_Proj/Anova_input.txt"
flux_xgb_out <- "F:/PostDoc_UMich/Cell_Death_Proj/Flux_XGB_results.txt"

#### ==== READ FLUX DATA ====
flux_raw <- read.table(flux_path, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE)

# Expect: ReactionID, Pathway, then 56 condition columns
stopifnot(ncol(flux_raw) >= 58)

ReactionID <- flux_raw[[1]]
Pathway    <- flux_raw[[2]]
flux_mat   <- as.matrix(flux_raw[, 3:58])
rownames(flux_mat) <- ReactionID

stopifnot(ncol(flux_mat) == 56)

#### ==== BUILD GROUP LABELS BASED ON COLUMN ORDER ====
group_labels <- c(
  rep("Cell Death",    13),
  rep("Quiescence",    11),
  rep("Proliferation", 13),
  rep("Senescence",    15),
  rep("Aging",          4)
)
stopifnot(length(group_labels) == ncol(flux_mat))

groups <- unique(group_labels)

#### ==== TRANSPOSE: rows = conditions, columns = reactions ====
# 56 rows (conditions) x (#reactions) columns (features)
X_flux <- t(flux_mat)

#### ==== Helper: F1 and MCC ====
compute_f1_mcc <- function(obs, pred, positive = "Target") {
  obs  <- factor(obs,  levels = c("Other", "Target"))
  pred <- factor(pred, levels = c("Other", "Target"))
  
  TP <- sum(obs == positive & pred == positive)
  TN <- sum(obs != positive & pred != positive)
  FP <- sum(obs != positive & pred == positive)
  FN <- sum(obs == positive & pred != positive)
  
  precision <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
  recall    <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
  
  F1 <- ifelse(is.na(precision) || is.na(recall) || (precision + recall) == 0,
               NA,
               2 * precision * recall / (precision + recall))
  
  denom <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  if (denom == 0) {
    MCC <- NA
  } else {
    MCC <- ((TP * TN) - (FP * FN)) / denom
  }
  
  list(F1 = F1, MCC = MCC)
}

#### ==== STORAGE FOR RESULTS ====
xgb_results <- data.frame()

set.seed(123)

#### ==== HOW MANY RANDOM 80/20 SPLITS? ====
n_reps <- 10   # change to 10 if he wants 10 repetitions

#### ==== LOOP OVER GROUPS (ONE-VS-REST) ====
for (g in groups) {
  cat("=== Group:", g, "vs Rest (Fluxes, XGBoost 80/20 repeated) ===\n")
  
  # Binary labels: Target vs Other for this group
  y_factor <- ifelse(group_labels == g, "Target", "Other")
  y_factor <- factor(y_factor, levels = c("Other","Target"))
  
  # Numeric labels for XGBoost: 0 = Other, 1 = Target
  y_num <- ifelse(y_factor == "Target", 1, 0)
  
  # Feature matrix as numeric
  X <- as.matrix(X_flux)   # 56 x (#reactions)
  
  all_obs  <- c()
  all_prob <- c()
  all_pred <- c()
  
  # ----- repeated random 80/20 splits -----
  for (r in 1:n_reps) {
    # stratified random 80% training indices
    train_idx <- createDataPartition(y_factor, p = 0.8, list = FALSE)
    test_idx  <- setdiff(seq_len(nrow(X)), train_idx)
    
    dtrain <- xgb.DMatrix(data = X[train_idx, , drop = FALSE],
                          label = y_num[train_idx])
    dtest  <- xgb.DMatrix(data = X[test_idx,  , drop = FALSE],
                          label = y_num[test_idx])
    
    # Simple conservative XGBoost params
    params <- list(
      objective        = "binary:logistic",
      eval_metric      = "logloss",
      max_depth        = 2,
      eta              = 0.3,
      subsample        = 0.8,
      colsample_bytree = 0.8
    )
    
    set.seed(200 + r)
    bst <- xgb.train(
      params  = params,
      data    = dtrain,
      nrounds = 100,
      verbose = 0
    )
    
    # Predict probabilities on held-out test set
    prob <- predict(bst, dtest)
    
    # Convert to class labels using 0.5 threshold
    pred_class_num <- ifelse(prob >= 0.5, 1, 0)
    
    obs_fold  <- ifelse(y_num[test_idx] == 1, "Target", "Other")
    pred_fold <- ifelse(pred_class_num == 1, "Target", "Other")
    
    all_obs  <- c(all_obs,  obs_fold)
    all_prob <- c(all_prob, prob)
    all_pred <- c(all_pred, pred_fold)
  }
  
  # ---- Metrics over all repetitions ----
  # AUC
  AUC_xgb <- NA_real_
  roc_try <- try(
    roc(response = all_obs,
        predictor = all_prob,
        levels   = c("Other","Target"),
        direction = "<"),
    silent = TRUE
  )
  if (!inherits(roc_try, "try-error")) {
    AUC_xgb <- as.numeric(auc(roc_try))
  }
  
  # Accuracy
  acc_xgb <- mean(all_obs == all_pred)
  
  # F1 + MCC
  metrics <- compute_f1_mcc(all_obs, all_pred, positive = "Target")
  
  xgb_results <- rbind(
    xgb_results,
    data.frame(
      Group    = g,
      Model    = "XGBoost",
      AUC      = AUC_xgb,
      Accuracy = acc_xgb,
      F1       = metrics$F1,
      MCC      = metrics$MCC,
      stringsAsFactors = FALSE
    )
  )
}

#### ==== SAVE RESULTS ====
write.table(xgb_results, flux_xgb_out,
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nFlux-based XGBoost (80/20 repeated) results saved to:\n", flux_xgb_out, "\n")
print(xgb_results)
