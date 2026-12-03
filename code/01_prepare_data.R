# Analysis tables for TCGA-UCEC (development) and CPTAC-3 (validation)
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))

tc <- fread(file.path(RAW, "tcga_analysis.csv"))
cp <- fread(file.path(RAW, "cptac3_analysis.csv"))
ex <- fread(file.path(RAW, "tcga_extra_genes_log2.csv"))
genes <- c("KLRB1", "IRF5", "STAT6", "TSC22D3")

# TCGA: progression-free interval (TCGA-CDR), from initial pathological diagnosis
tc <- merge(tc, ex, by.x = "patient", by.y = "patientId", all.x = TRUE)
pro <- c("MKI67", "TOP2A", "PCNA", "CCNB1", "MCM2")
tc[, PROLIF := rowMeans(scale(.SD)), .SDcols = pro]
tr <- tc[Cohort == "Training"]
mu <- sapply(genes, function(g) mean(tr[[g]]))
sdv <- sapply(genes, function(g) sd(tr[[g]]))
for (g in genes) tc[, (paste0("z_", g)) := (get(g) - mu[g]) / sdv[g]] # standardised with the training-set mean and SD
# CPTAC-3: standardised within the cohort (different platform)
for (g in genes) cp[, (paste0("z_", g)) := as.numeric(scale(get(g)))]
tc[
  ,
  `:=`(
    time = pfs_t,
    event = pfs_e,
    cohort = fifelse(Cohort == "Training", "TCGA-train", "TCGA-valid")
  )
]
cp[, `:=`(time = rfs_t, event = rfs_e, cohort = "CPTAC-3", serous = as.numeric(serous))]
keep <- c(
  "cohort",
  "time",
  "event",
  "os_t",
  "os_e",
  paste0("z_", genes),
  "score_z",
  "group",
  "stage34",
  "g3",
  "serous",
  "age65",
  "CYT"
)
A <- tc[
  ,
  c(
    "patient",
    keep,
    "dss_t",
    "dss_e",
    "subtype",
    "PROLIF",
    "cb_CD163",
    "cb_CD8A",
    "ESR1",
    "PGR",
    "MKI67"
  ),
  with = FALSE
]
B <- cp[, c("submitter_id", keep, "CD163", "CD8A"), with = FALSE]
setnames(B, "submitter_id", "patient")
A <- A[!is.na(time) & time > 0 & !is.na(stage34) & !is.na(g3)]
B <- B[!is.na(time) & time > 0 & !is.na(stage34) & !is.na(g3)]
fwrite(A, file.path(DER, "tcga_model_data.csv"))
fwrite(B, file.path(DER, "cptac_model_data.csv"))
cat(
  sprintf(
    "TCGA n=%d events=%d (train %d / valid %d); CPTAC n=%d events=%d\n",
    nrow(A),
    sum(A$event),
    sum(A$cohort == "TCGA-train"),
    sum(A$cohort == "TCGA-valid"),
    nrow(B),
    sum(B$event)
  )
)
cat(
  "median follow-up (years): TCGA",
  round(median(A$time), 2),
  " CPTAC",
  round(median(B$time), 2),
  "\n"
)
