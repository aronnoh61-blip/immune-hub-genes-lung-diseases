# ============================================================
# Pull age, sex, smoking, severity, treatment columns for the six GEO cohorts
# so that S2 Table can be completed. Needs internet. Send me the console output
# or open the CSV files that are written in the working folder.
# Run: Session > Set Working Directory > Choose Directory (the folder that has data/), then Source.
# ============================================================
library(GEOquery); options(timeout = 900); dir.create("data", showWarnings = FALSE)
ids <- c("GSE19804", "GSE74986", "GSE40012", "GSE30219", "GSE41861", "GSE65682", "GSE69683")
pat <- "age|sex|gender|smok|pack|severity|gina|treat|steroid|stage|histolog|diagnos|cohort|disease|group|time|day"
for (id in ids) {
  cat("\n==================", id, "==================\n")
  g <- tryCatch(getGEO(id, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = "data/")[[1]], error = function(e) NULL)
  if (is.null(g)) { cat("download failed - run again\n"); next }
  pd <- pData(g); cat("samples:", nrow(pd), " platform:", annotation(g), "\n")
  keep <- grep(pat, colnames(pd), ignore.case = TRUE, value = TRUE); keep <- keep[!grepl("protocol|contact|date|status|file|url", keep)]
  for (k in keep) { v <- pd[[k]]
    if (length(unique(v)) <= 15) { cat("\n--", k, "\n"); print(table(v, useNA = "ifany")) }
    else if (grepl("age", k, ignore.case = TRUE)) { a <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", as.character(v))))
      cat("\n--", k, "(numeric summary: median, IQR, range)\n"); print(round(c(median = median(a, na.rm = TRUE), quantile(a, c(.25, .75), na.rm = TRUE), min = min(a, na.rm = TRUE), max = max(a, na.rm = TRUE)), 1)) } }
  write.csv(pd[, c("title", "geo_accession", "source_name_ch1", keep)], paste0(id, "_phenotype.csv"), row.names = FALSE)
}
cat("\nDone. CSV files with the phenotype tables are in the working folder.\n")
