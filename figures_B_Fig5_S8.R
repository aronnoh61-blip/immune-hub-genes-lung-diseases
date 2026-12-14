# ============================================================
# FIGURES B: Fig 5 (Kaplan-Meier, MIF in TCGA-LUAD and TCGA-LUSC) and S8 Fig (proportional-hazards check)
# Same data handling as survival_LC_newhubs.R: Xena expression (primary tumour only, median split, High vs Low),
# survival from GDC harmonised clinical data. Needs the folder with data/ (Xena files already downloaded) and internet (GDC).
# Run: Session > Set Working Directory > Choose Directory (folder with data/ and results/), then Source. 5-15 minutes.
# ============================================================
pk <- c("dplyr", "survival", "survminer", "ggplot2", "patchwork", "TCGAbiolinks", "writexl")
for (p in pk) if (!requireNamespace(p, quietly = TRUE)) stop("install package: ", p)
suppressPackageStartupMessages(for (p in pk) library(p, character.only = TRUE))
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE); dir.create("results/tables", recursive = TRUE, showWarnings = FALSE); options(timeout = 600)
genes <- readRDS("data/hub_lc_CORRECT.rds"); focus <- "MIF"

get_cohort <- function(proj, short) {
  f <- sprintf("data/TCGA.%s.HiSeqV2.gz", short)
  if (!file.exists(f)) download.file(sprintf("https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/TCGA.%s.sampleMap%%2FHiSeqV2.gz", short), destfile = f, mode = "wb")
  ex <- read.table(f, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE); ex <- ex[, grepl("-01$", colnames(ex))]
  colnames(ex) <- substr(colnames(ex), 1, 12); ex <- ex[, !duplicated(colnames(ex))]
  cl0 <- GDCquery_clinic(proj, type = "clinical")
  cl <- data.frame(id = cl0$submitter_id, OS.time = as.numeric(cl0$days_to_death), OS = as.numeric(cl0$vital_status == "Dead"))
  fu <- as.numeric(cl0$days_to_last_follow_up); cl$OS.time[is.na(cl$OS.time)] <- fu[is.na(cl$OS.time)]
  list(expr = ex, clin = cl %>% filter(!is.na(OS.time), OS.time > 0)) }
coh <- list(LUAD = get_cohort("TCGA-LUAD", "LUAD"), LUSC = get_cohort("TCGA-LUSC", "LUSC"))
prep <- function(short, g) { d <- coh[[short]]; df <- inner_join(d$clin, data.frame(id = colnames(d$expr), x = as.numeric(d$expr[g, ])), by = "id")
  df$grp <- factor(ifelse(df$x >= median(df$x), "High", "Low"), levels = c("Low", "High")); df$months <- df$OS.time / 30.44; df }

# ---- all tests: HR, log-rank p, BH across the whole family, and the proportional-hazards test ----
res <- do.call(rbind, lapply(names(coh), function(s) do.call(rbind, lapply(genes, function(g) { df <- prep(s, g); fit <- coxph(Surv(OS.time, OS) ~ grp, data = df); sm <- summary(fit)
  lr <- survdiff(Surv(OS.time, OS) ~ grp, data = df); data.frame(Cohort = s, Gene = g, n = nrow(df), events = sum(df$OS), HR = round(sm$conf.int[1, 1], 2), CI_low = round(sm$conf.int[1, 3], 2), CI_high = round(sm$conf.int[1, 4], 2),
    logrank_p = 1 - pchisq(lr$chisq, 1), PH_test_p = cox.zph(fit)$table["grp", "p"]) }))))
res$p_BH <- p.adjust(res$logrank_p, "BH"); res$p_Bonferroni <- p.adjust(res$logrank_p, "bonferroni")
res[, c("logrank_p", "PH_test_p", "p_BH", "p_Bonferroni")] <- lapply(res[, c("logrank_p", "PH_test_p", "p_BH", "p_Bonferroni")], signif, 3)
print(res); write_xlsx(res, "results/tables/Survival_LC_genes_BH_PHtest.xlsx")

# ---- Fig 5: Kaplan-Meier for the gene with the smallest nominal p (MIF) in both cohorts ----
km <- function(s, tag) { df <- prep(s, focus); r <- res[res$Cohort == s & res$Gene == focus, ]
  fit <- survfit(Surv(months, OS) ~ grp, data = df)
  p <- ggsurvplot(fit, data = df, conf.int = TRUE, pval = FALSE, risk.table = FALSE, palette = c("#378ADD", "#E24B4A"), legend.labs = c(paste0("Low ", focus), paste0("High ", focus)), legend.title = "",
                  xlab = "Time (months)", ylab = "Overall survival probability", ggtheme = theme_bw(base_size = 11))$plot
  p + labs(title = sprintf("(%s) TCGA-%s (n = %d, %d events)", tag, s, r$n, r$events)) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.4, size = 3.4, label = sprintf("HR (high vs low) = %.2f (%.2f-%.2f)\nlog-rank p = %.3f; BH-adjusted p = %.2f", r$HR, r$CI_low, r$CI_high, r$logrank_p, r$p_BH)) }
fig5 <- km("LUAD", "a") + km("LUSC", "b")
ggsave("results/figures/Fig5_KM_MIF_CORRECT.tiff", fig5, width = 12, height = 5, dpi = 300, compression = "lzw"); ggsave("results/figures/Fig5_KM_MIF_CORRECT.pdf", fig5, width = 12, height = 5)

# ---- S8 Fig: scaled Schoenfeld residuals of the univariate Cox models of MIF (LUAD and LUSC) ----
for (dev in c("tiff", "pdf")) {
  if (dev == "tiff") tiff("results/figures/S8Fig_Schoenfeld_MIF_CORRECT.tiff", width = 10, height = 5, units = "in", res = 300, compression = "lzw") else pdf("results/figures/S8Fig_Schoenfeld_MIF_CORRECT.pdf", width = 10, height = 5)
  par(mfrow = c(1, 2))
  for (s in c("LUAD", "LUSC")) { z <- cox.zph(coxph(Surv(OS.time, OS) ~ grp, data = prep(s, focus))); plot(z, main = sprintf("TCGA-%s, MIF: PH test p = %.2f", s, z$table["grp", "p"]), xlab = "Time (days)") }
  dev.off() }
cat("\nDone. Figures: results/figures/Fig5_KM_MIF_CORRECT and S8Fig_Schoenfeld_MIF_CORRECT; table: results/tables/Survival_LC_genes_BH_PHtest.xlsx\n")
