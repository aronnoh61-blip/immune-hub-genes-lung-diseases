# ============================================================
# Reviewer points: feature-selection stability, nested CV, DeLong CIs
# Uses your existing files in data/ (lc_processed.rds, as_processed.rds,
# pn_processed.rds, immune_degs.rds, hub_genes.rds).
# Run: open file > Session > Set Working Directory > To Source File Location > Source
# FIRST RUN with QUICK <- TRUE (about 10-20 min). Then set QUICK <- FALSE for final numbers.
# ============================================================
QUICK <- TRUE
B <- if (QUICK) 10 else 100      # subsamples for stability
K <- 5; R <- if (QUICK) 1 else 3 # outer folds, repeats for nested CV

pk <- c("glmnet","randomForest","caret","pROC","dplyr","writexl","e1071","kernlab")
for (p in pk) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages(for (p in pk) library(p, character.only = TRUE))
library(parallel)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# ---- data ----
dat  <- list(LungCancer = readRDS("data/lc_processed.rds"),
             Asthma     = readRDS("data/as_processed.rds"),
             Pneumonia  = readRDS("data/pn_processed.rds"))
imm  <- readRDS("data/immune_degs.rds")
pool <- unique(c(imm$lc, imm$as, imm$pn))                 # pool used for the FINAL hub genes in astama.R
hubs <- readRDS("data/hub_genes.rds")
hub_final <- list(LungCancer = hubs$lc, Asthma = hubs$as, Pneumonia = hubs$pn)
cat("Candidate pool size:", length(pool), "\n")
cat("Final hub genes now stored in data/hub_genes.rds:\n"); print(hub_final)

mk <- function(d) {
  e <- dat[[d]]$expr; g <- intersect(pool, rownames(e))
  list(X = t(as.matrix(e[g, ])),
       y = factor(ifelse(dat[[d]]$group == "Disease", "Disease", "Control"),
                  levels = c("Control", "Disease")))
}

# ---- the same three selectors as astama.R, in one function ----
select_genes <- function(X, y) {
  yb <- as.numeric(y == "Disease")
  cv <- cv.glmnet(X, yb, alpha = 1, family = "binomial", nfolds = 10, type.measure = "auc")
  co <- as.matrix(coef(cv, s = "lambda.min"))
  las <- setdiff(rownames(co)[co[, 1] != 0], "(Intercept)")
  rf  <- randomForest(x = X, y = y, ntree = 500, importance = TRUE)
  imp <- importance(rf)[, "MeanDecreaseAccuracy"]
  rfg <- names(sort(imp, decreasing = TRUE))[seq_len(min(10, length(imp)))]
  sizes <- c(3, 5, 8, 10); sizes <- sizes[sizes <= ncol(X)]
  rr  <- rfe(x = as.data.frame(X), y = y, sizes = sizes,
             rfeControl = rfeControl(functions = caretFuncs, method = "cv", number = 5, verbose = FALSE),
             method = "svmLinear")
  svg <- predictors(rr)
  list(lasso = las, rf = rfg, svm = svg,
       consensus = names(which(table(c(las, rfg, svg)) >= 2)))   # >= 2 of 3 methods
}

# ridge logistic on chosen genes -> predicted probability (works for 1 gene too)
fit_predict <- function(Xtr, ytr, Xte, sel) {
  if (length(sel) == 1) {
    m <- glm(y ~ g, data = data.frame(y = as.numeric(ytr == "Disease"), g = Xtr[, sel]), family = binomial)
    return(as.numeric(predict(m, data.frame(g = Xte[, sel]), type = "response")))
  }
  f <- cv.glmnet(Xtr[, sel, drop = FALSE], as.numeric(ytr == "Disease"), alpha = 0,
                 family = "binomial", nfolds = 5)
  as.numeric(predict(f, Xte[, sel, drop = FALSE], s = "lambda.min", type = "response"))
}
auc_of <- function(y, p) { ok <- !is.na(p)
  as.numeric(auc(roc(y[ok], p[ok], levels = c("Control", "Disease"), direction = "<", quiet = TRUE))) }

# ---- 1. stability (80% stratified subsamples) ----
one_sub <- function(b, Xm, ym) {
  set.seed(1000 + b)
  idx <- unlist(lapply(split(seq_along(ym), ym), function(i) sample(i, ceiling(0.8 * length(i)))))
  tryCatch(select_genes(Xm[idx, , drop = FALSE], ym[idx]), error = function(e) NULL)
}
cl <- makeCluster(max(1, detectCores() - 1))
clusterEvalQ(cl, suppressPackageStartupMessages({library(glmnet); library(randomForest); library(caret)}))
clusterExport(cl, c("select_genes", "one_sub"))
jacc <- function(a, b) { u <- union(a, b); if (length(u) == 0) NA else length(intersect(a, b)) / length(u) }

stab <- list(); jac_out <- c()
for (d in names(dat)) {
  cat("\nStability:", d, "\n"); m <- mk(d)
  res <- Filter(Negate(is.null), parLapply(cl, seq_len(B), one_sub, Xm = m$X, ym = m$y))
  genes <- union(sort(unique(unlist(lapply(res, `[[`, "consensus")))), hub_final[[d]])
  fr <- function(k) sapply(genes, function(g) mean(sapply(res, function(r) g %in% r[[k]])))
  tab <- data.frame(Gene = genes, Freq_consensus = fr("consensus"), Freq_LASSO = fr("lasso"),
                    Freq_RF = fr("rf"), Freq_SVM = fr("svm"), In_final_hub_list = genes %in% hub_final[[d]])
  stab[[d]] <- tab[order(-tab$Freq_consensus), ]
  sets <- lapply(res, `[[`, "consensus")
  pr <- combn(length(sets), 2); pr <- pr[, sample(ncol(pr), min(200, ncol(pr)))]
  jac_out[d] <- mean(apply(pr, 2, function(i) jacc(sets[[i[1]]], sets[[i[2]]])), na.rm = TRUE)
  print(head(stab[[d]], 15)); cat("Mean pairwise Jaccard:", round(jac_out[d], 2), "\n")
}
stopCluster(cl)

# ---- 2. nested CV (selection inside each training fold) vs apparent AUC ----
ncv <- do.call(rbind, lapply(names(dat), function(d) {
  m <- mk(d); cat("\nNested CV:", d, "\n")
  a <- sapply(seq_len(R), function(r) {
    set.seed(500 + r); folds <- createFolds(m$y, k = K); pred <- rep(NA_real_, length(m$y))
    for (f in folds) {
      tr  <- setdiff(seq_along(m$y), f)
      sel <- tryCatch(select_genes(m$X[tr, , drop = FALSE], m$y[tr])$consensus, error = function(e) character(0))
      if (length(sel) > 0) pred[f] <- fit_predict(m$X[tr, , drop = FALSE], m$y[tr], m$X[f, , drop = FALSE], sel)
    }
    auc_of(m$y, pred) })
  hg <- intersect(hub_final[[d]], colnames(m$X))
  app <- if (length(hg) > 0) auc_of(m$y, fit_predict(m$X, m$y, m$X, hg)) else NA
  data.frame(Disease = d, Apparent_AUC_final_hubs = round(app, 3),
             NestedCV_AUC_mean = round(mean(a), 3), NestedCV_AUC_min = round(min(a), 3),
             NestedCV_AUC_max = round(max(a), 3), Stability_Jaccard = round(jac_out[d], 2))
}))
print(ncv)

# ---- 3. per-gene training AUC with DeLong 95% CI (replaces the bootstrap CI) ----
gauc <- do.call(rbind, lapply(names(dat), function(d) {
  e <- dat[[d]]$expr
  y <- factor(ifelse(dat[[d]]$group == "Disease", "Disease", "Control"), levels = c("Control", "Disease"))
  do.call(rbind, lapply(intersect(hub_final[[d]], rownames(e)), function(g) {
    r <- roc(y, as.numeric(e[g, ]), levels = c("Control", "Disease"), direction = "auto", quiet = TRUE)
    ci <- ci.auc(r, method = "delong")
    data.frame(Disease = d, Gene = g, AUC = round(as.numeric(auc(r)), 3),
               CI_low = round(ci[1], 3), CI_high = round(ci[3], 3))
  }))
}))
print(gauc)

write_xlsx(c(list(NestedCV_summary = ncv, DeLong_gene_AUC = gauc),
             setNames(stab, paste0("Stability_", names(stab)))),
           "results/tables/Stability_NestedCV_DeLong.xlsx")
cat("\nDone -> results/tables/Stability_NestedCV_DeLong.xlsx\n")
