# ============================================================
# Survival for the 8 detectable lung-cancer hub genes, TCGA-LUAD + TCGA-LUSC
# Same data source for every test (Xena expression + GDC clinical),
# HR is ALWAYS High vs Low expression (reference = Low), BH-adjusted p-values.
# Run exactly like cxcl12_cox_corrected.R (set working directory, then Source).
# ============================================================
library(dplyr); library(survival); library(writexl); library(TCGAbiolinks)
dir.create("data", showWarnings = FALSE); dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)
genes <- c("IFNG","CCL13","C5","RELB","CXCL12","SELE","CD8A","HAVCR2")

get_cohort <- function(proj, short) {
  f <- sprintf("data/TCGA.%s.HiSeqV2.gz", short)
  if (!file.exists(f))
    download.file(sprintf("https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.%s.sampleMap%%2FHiSeqV2.gz", short),
                  destfile = f, mode = "wb")
  ex <- read.table(f, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  ex <- ex[, grepl("-01$", colnames(ex))]
  colnames(ex) <- substr(colnames(ex), 1, 12); ex <- ex[, !duplicated(colnames(ex))]

  q <- GDCquery(project = proj, data.category = "Clinical",
                data.type = "Clinical Supplement", data.format = "BCR Biotab")
  GDCdownload(q)
  cl <- GDCprepare(q)[[paste0("clinical_patient_", tolower(short))]]
  cl <- cl %>% mutate(
      id = toupper(bcr_patient_barcode),
      OS.time = suppressWarnings(as.numeric(ifelse(vital_status == "Dead", death_days_to, last_contact_days_to))),
      OS = ifelse(vital_status == "Dead", 1, 0)) %>%
    filter(vital_status %in% c("Dead","Alive"), !is.na(OS.time), OS.time > 0)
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
write_xlsx(res, "results/tables/Survival_all_hubs_BH.xlsx")
cat("\nDone -> results/tables/Survival_all_hubs_BH.xlsx\n")
