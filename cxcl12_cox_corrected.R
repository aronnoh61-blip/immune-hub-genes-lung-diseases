# ============================================================
# CXCL12 multivariable Cox - TCGA-LUSC (corrected stage coding)
# Self-contained: no earlier code from astama.R is needed.
# RStudio: File > Open, then click "Source" (top-right of editor)
# or Ctrl+Shift+S.  First set the working folder:
#   Session > Set Working Directory > To Source File Location
# ============================================================

pk <- c("dplyr", "survival", "survminer", "broom", "writexl")
for (p in pk) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) BiocManager::install("TCGAbiolinks")
library(dplyr); library(survival); library(survminer)
library(broom); library(writexl); library(TCGAbiolinks)

dir.create("data", showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)

# ---- 1. CXCL12 expression: UCSC Xena (same source as the Methods) ----
f <- "data/TCGA.LUSC.HiSeqV2.gz"
if (!file.exists(f)) {
  download.file(paste0("https://tcga-xena-hub.s3.us-east-1.amazonaws.com/",
                       "download/TCGA.LUSC.sampleMap%2FHiSeqV2.gz"),
                destfile = f, mode = "wb")
}
expr <- read.table(f, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
expr <- expr[, grepl("-01$", colnames(expr))]                 # primary tumours only
colnames(expr) <- substr(colnames(expr), 1, 12)
expr <- expr[, !duplicated(colnames(expr))]
cxcl12_df <- data.frame(bcr_patient_barcode = colnames(expr),
                        CXCL12 = as.numeric(expr["CXCL12", ]))   # already log2 scale

# ---- 2. Clinical data (GDC biotab, small download) ----
q <- GDCquery(project = "TCGA-LUSC", data.category = "Clinical",
              data.type = "Clinical Supplement", data.format = "BCR Biotab")
GDCdownload(q)
lusc_clin <- GDCprepare(q)$clinical_patient_lusc

cat("\n--- raw stage values ---\n")
print(table(lusc_clin$ajcc_pathologic_tumor_stage, useNA = "ifany"))
cat("\n--- gender ---\n")
print(table(lusc_clin$gender, useNA = "ifany"))

clin <- lusc_clin %>%
  mutate(
    bcr_patient_barcode = toupper(bcr_patient_barcode),
    OS.time = suppressWarnings(as.numeric(ifelse(vital_status == "Dead",
                               death_days_to, last_contact_days_to))),
    OS      = ifelse(vital_status == "Dead", 1, 0),
    age     = abs(suppressWarnings(as.numeric(birth_days_to))) / 365.25,
    sex     = factor(toupper(gender)),
    stage_chr = toupper(trimws(ajcc_pathologic_tumor_stage)),
    stage = case_when(
      grepl("^STAGE (I|IA|IB|II|IIA|IIB)$", stage_chr) ~ 0,
      grepl("^STAGE (III|IIIA|IIIB|IV)$",   stage_chr) ~ 1,
      TRUE ~ NA_real_),
    pack_years_raw = suppressWarnings(as.numeric(tobacco_smoking_pack_years_smoked)),
    pack_years = ifelse(is.na(pack_years_raw),
                        median(pack_years_raw, na.rm = TRUE), pack_years_raw)
  ) %>%
  filter(!is.na(OS.time), OS.time > 0, vital_status %in% c("Dead", "Alive"))

merged <- inner_join(clin, cxcl12_df, by = "bcr_patient_barcode") %>%
  mutate(CXCL12_group = ifelse(CXCL12 >= median(CXCL12), "High", "Low"))

cat("\nMerged n =", nrow(merged), "\n")
cat("Stage (0 = I-II, 1 = III-IV):\n"); print(table(merged$stage, useNA = "ifany"))
cat("Pack-years imputed for:", sum(is.na(merged$pack_years_raw)), "patients\n")

# ---- 3. Models ----
cox_uni  <- coxph(Surv(OS.time, OS) ~ CXCL12_group, data = merged)
cox_multi <- coxph(Surv(OS.time, OS) ~ CXCL12_group + stage + age + sex + pack_years,
                   data = merged)
cox_cc   <- coxph(Surv(OS.time, OS) ~ CXCL12_group + stage + age + sex + pack_years_raw,
                  data = merged)                       # no imputation
cox_cont <- coxph(Surv(OS.time, OS) ~ CXCL12 + stage + age + sex + pack_years,
                  data = merged)                       # continuous CXCL12

cat("\n===== UNIVARIATE =====\n");        print(summary(cox_uni))
cat("\n===== MULTIVARIABLE =====\n");     print(summary(cox_multi))
cat("n used =", cox_multi$n, " events =", cox_multi$nevent, "\n")
cat("\n===== PROPORTIONAL HAZARDS =====\n"); print(cox.zph(cox_multi))
cat("\n===== NO IMPUTATION =====\n");     print(summary(cox_cc))
cat("\n===== CONTINUOUS CXCL12 =====\n"); print(summary(cox_cont))

cat("\n===== CXCL12 by stage =====\n")
print(aggregate(CXCL12 ~ stage, data = merged, FUN = median))
print(wilcox.test(CXCL12 ~ stage, data = merged))
pdf("results/CXCL12_by_stage.pdf", width = 5, height = 5)
boxplot(CXCL12 ~ stage, data = merged, names = c("Stage I-II", "Stage III-IV"),
        ylab = "CXCL12 (log2)", main = "TCGA-LUSC")
dev.off()

write_xlsx(list(
  univariate = tidy(cox_uni,  exponentiate = TRUE, conf.int = TRUE),
  multivariable = tidy(cox_multi, exponentiate = TRUE, conf.int = TRUE),
  no_imputation = tidy(cox_cc, exponentiate = TRUE, conf.int = TRUE),
  continuous = tidy(cox_cont, exponentiate = TRUE, conf.int = TRUE)),
  "results/tables/Cox_multivariable_LUSC_corrected.xlsx")
cat("\nDone. Results saved in results/tables/\n")
