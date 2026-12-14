# ============================================================
# CXCL12 multivariable Cox, TCGA-LUSC, SAME data as Table 2
# (Xena expression + GDC harmonised clinical via GDCquery_clinic)
# HR is High vs Low (reference = Low). Stage coded correctly.
# Run: open file > Session > Set Working Directory > To Source File Location > Source
# ============================================================
library(dplyr); library(survival); library(broom); library(writexl); library(TCGAbiolinks)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# ---- expression (same file and same handling as the original Table 2) ----
ex <- read.table("data/TCGA.LUSC.HiSeqV2.gz", header = TRUE, sep = "\t",
                 row.names = 1, check.names = FALSE)
ex <- ex[, grepl("-01$", colnames(ex))]      # TUMOUR samples only (original code also picked 21 normal samples)
ids <- substr(colnames(ex), 1, 12)
keep <- !duplicated(ids)
cat("Tumour samples used:", sum(keep), "\n")
cx <- data.frame(id = ids[keep], CXCL12 = as.numeric(ex["CXCL12", keep]))

# ---- clinical: survival times from GDC harmonised (same as Table 2) ----
cl <- GDCquery_clinic("TCGA-LUSC", type = "clinical")
cat("Harmonised clinical rows:", nrow(cl), "\n")
g <- function(col) if (col %in% names(cl)) as.numeric(cl[[col]]) else rep(NA_real_, nrow(cl))
surv <- data.frame(id = cl$submitter_id,
                   OS.time = g("days_to_death"),
                   OS = as.numeric(cl$vital_status == "Dead"),
                   fu = g("days_to_last_follow_up"))
surv$OS.time[is.na(surv$OS.time)] <- surv$fu[is.na(surv$OS.time)]
surv <- surv %>% filter(!is.na(OS.time), OS.time > 0)

# ---- covariates (stage, age, sex, pack-years) from BCR Biotab (known column names) ----
q <- GDCquery(project = "TCGA-LUSC", data.category = "Clinical",
              data.type = "Clinical Supplement", data.format = "BCR Biotab")
GDCdownload(q)
bt <- GDCprepare(q)$clinical_patient_lusc
st <- toupper(trimws(bt$ajcc_pathologic_tumor_stage))
cov <- data.frame(
  id = toupper(bt$bcr_patient_barcode),
  age = abs(suppressWarnings(as.numeric(bt$birth_days_to))) / 365.25,
  sex = toupper(bt$gender),
  stage = case_when(
    grepl("^STAGE (I|IA|IB|II|IIA|IIB)$", st) ~ 0,
    grepl("^STAGE (III|IIIA|IIIB|IV)$",   st) ~ 1,
    TRUE ~ NA_real_),
  pack_raw = suppressWarnings(as.numeric(bt$tobacco_smoking_pack_years_smoked))
) %>% filter(sex %in% c("MALE", "FEMALE")) %>% mutate(sex = factor(sex))

d <- inner_join(surv, cov, by = "id")
d$pack_years <- ifelse(is.na(d$pack_raw), median(d$pack_raw, na.rm = TRUE), d$pack_raw)

m <- inner_join(d, cx, by = "id")
m$grp <- factor(ifelse(m$CXCL12 >= median(m$CXCL12), "High", "Low"), levels = c("Low", "High"))
cat("\nn =", nrow(m), " events =", sum(m$OS), "\n")
cat("Stage (0 = I-II, 1 = III-IV):\n"); print(table(m$stage, useNA = "ifany"))
cat("Pack-years missing (imputed) for:", sum(is.na(m$pack_raw)), "patients\n")

uni  <- coxph(Surv(OS.time, OS) ~ grp, data = m)
multi <- coxph(Surv(OS.time, OS) ~ grp + stage + age + sex + pack_years, data = m)
cc   <- coxph(Surv(OS.time, OS) ~ grp + stage + age + sex + pack_raw, data = m)
cont <- coxph(Surv(OS.time, OS) ~ CXCL12 + stage + age + sex + pack_years, data = m)

cat("\n===== UNIVARIATE (High vs Low) =====\n");     print(summary(uni))
cat("\n===== MULTIVARIABLE (High vs Low) =====\n");  print(summary(multi))
cat("n used =", multi$n, " events =", multi$nevent, "\n")
cat("\n===== PROPORTIONAL HAZARDS =====\n");         print(cox.zph(multi))
cat("\n===== NO IMPUTATION =====\n");                print(summary(cc))
cat("\n===== CONTINUOUS CXCL12 =====\n");            print(summary(cont))
cat("\n===== CXCL12 by stage =====\n")
print(aggregate(CXCL12 ~ stage, data = m, FUN = median)); print(wilcox.test(CXCL12 ~ stage, data = m))

write_xlsx(list(univariate = tidy(uni, exponentiate = TRUE, conf.int = TRUE),
                multivariable = tidy(multi, exponentiate = TRUE, conf.int = TRUE),
                no_imputation = tidy(cc, exponentiate = TRUE, conf.int = TRUE),
                continuous = tidy(cont, exponentiate = TRUE, conf.int = TRUE)),
           "results/tables/Cox_multivariable_LUSC_tumourOnly.xlsx")
cat("\nDone.\n")
