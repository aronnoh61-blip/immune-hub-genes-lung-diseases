# ============================================================
# [REPRODUCTION VERSION - original astama.R data handling]
# Survival for the CORRECTED lung-cancer hub genes (data/hub_lc_CORRECT.rds), TCGA-LUAD + TCGA-LUSC
# Same data source for every test (Xena expression + GDC clinical),
# HR is ALWAYS High vs Low expression (reference = Low), BH-adjusted p-values.
# Run exactly like cxcl12_cox_corrected.R (set working directory, then Source).
# ============================================================
library(dplyr); library(survival); library(writexl); library(TCGAbiolinks)
dir.create("data", showWarnings = FALSE); dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)
genes <- if (file.exists("data/hub_lc_CORRECT.rds")) readRDS("data/hub_lc_CORRECT.rds") else c("CFD","HLA-E","ICAM2","MIF","PECAM1")
cat("Genes tested:", genes, "\n")

get_cohort <- function(proj, short) {
  f <- sprintf("data/TCGA.%s.HiSeqV2.gz", short)
  if (!file.exists(f))
    download.file(sprintf("https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.%s.sampleMap%%2FHiSeqV2.gz", short),
                  destfile = f, mode = "wb")
  ex <- read.table(f, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  ex <- ex[, grepl("-01$", colnames(ex))]   # tumour samples only
  colnames(ex) <- substr(colnames(ex), 1, 12); ex <- ex[, !duplicated(colnames(ex))]

  # SAME clinical source as the original astama.R (GDC harmonised clinical)
  cl <- GDCquery_clinic(proj, type = "clinical")
  cl <- data.frame(id = cl$submitter_id,
                   OS.time = as.numeric(cl$days_to_death),
                   OS = as.numeric(cl$vital_status == "Dead"))
  fu <- GDCquery_clinic(proj, type = "clinical")$days_to_last_follow_up
  cl$OS.time[is.na(cl$OS.time)] <- as.numeric(fu[is.na(cl$OS.time)])
  cl <- cl %>% filter(!is.na(OS.time), OS.time > 0)
  list(expr = ex, clin = cl)
}

run <- function(proj, short) {
  d <- get_cohort(proj, short)
  out <- lapply(genes, function(g) {
    if (!g %in% rownames(d$expr)) return(NULL)
    df <- inner_join(d$clin, data.frame(id = colnames(d$expr), x = as.numeric(d$expr[g, ])), by = "id")
    df$grp <- factor(ifelse(df$x >= median(df$x), "High", "Low"), levels = c("Low","High"))
    cx <- summary(coxph(Surv(OS.time, OS) ~ grp, data = df))
    lr <- survdiff(Surv(OS.time, OS) ~ grp, data = df)
    data.frame(Cohort = short, Gene = g, n = nrow(df), events = sum(df$OS),
               HR_High_vs_Low = cx$conf.int[1, 1], CI_low = cx$conf.int[1, 3], CI_high = cx$conf.int[1, 4],
               logrank_p = 1 - pchisq(lr$chisq, 1))
  })
  do.call(rbind, out)
}

res <- rbind(run("TCGA-LUAD", "LUAD"), run("TCGA-LUSC", "LUSC"))
res$p_BH <- p.adjust(res$logrank_p, method = "BH")           # across all tests together
res$p_Bonferroni <- p.adjust(res$logrank_p, method = "bonferroni")
res[, 5:7] <- round(res[, 5:7], 2); res[, 8:10] <- signif(res[, 8:10], 3)
print(res)
write_xlsx(res, "results/tables/Survival_LC_newhubs_BH.xlsx")
cat("\nDone -> results/tables/Survival_LC_newhubs_BH.xlsx\n")
