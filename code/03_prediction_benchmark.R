# Prediction benchmark: DG-PT, Cox, mixture cure, random survival forest, KM baseline

.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
suppressPackageStartupMessages({
  library(timeROC)
  library(ranger)
})

D <- load_data()
A <- D$tcga
B <- D$cptac
TT <- c(1, 2, 3, 5) # evaluation times (years)
XV <- c("score_z", "stage34", "g3") # covariates of the parametric models
RV <- c(GENES, "stage34", "g3", "serous", "age65") # covariates of the random survival forest
KM <- "Kaplan-Meier (no covariates)"

# IPCW Brier score, censoring survival bounded below by 0.05
brier <- function(time, event, S, times) {
  G <- survfit(Surv(time, 1 - event) ~ 1)
  Gf <- stepfun(G$time, c(1, G$surv))
  Gt <- pmax(Gf(pmax(time - 1e-8, 0)), 0.05)
  sapply(seq_along(times), function(j) {
    t <- times[j]
    mean((time <= t & event == 1) / Gt * S[, j]^2 +
      (time > t) / max(Gf(t), 0.05) * (1 - S[, j])^2)
  })
}

# fit all models on tr and predict survival at TT for te
predict_all <- function(tr, te) {
  out <- list()

  out[["DG-PT (mechanistic)"]] <- surv_matrix(fit_dgpt(tr, XV, hess = FALSE), te, TT)

  cx <- coxph(Surv(time, event) ~ score_z + stage34 + g3, tr)
  out[["Cox PH"]] <- t(summary(survfit(cx, newdata = te), times = TT, extend = TRUE)$surv)

  out[["Mixture cure"]] <- surv_mix(fit_mix(tr, XV), te, TT)

  rf <- ranger(
    Surv(time, event) ~ .,
    data = as.data.frame(tr[, c("time", "event", RV), with = FALSE]),
    num.trees = 500, min.node.size = 15, seed = 1
  )
  pr <- predict(rf, as.data.frame(te[, RV, with = FALSE]))
  idx <- sapply(TT, function(t) max(1, sum(pr$unique.death.times <= t)))
  out[["Random survival forest"]] <- pr$survival[, idx, drop = FALSE]

  km <- summary(survfit(Surv(time, event) ~ 1, tr), times = TT, extend = TRUE)$surv
  out[[KM]] <- matrix(km, nrow(te), length(TT), byrow = TRUE)

  out
}

# C-index, AUC at 3 and 5 years, mean Brier score
metrics <- function(te, P) {
  rbindlist(lapply(names(P), function(m) {
    S <- P[[m]]
    risk <- 1 - S[, 4]
    res <- data.table(
      model = m, C = NA_real_, AUC3 = NA_real_, AUC5 = NA_real_,
      IBS = mean(brier(te$time, te$event, S, TT))
    )
    if (m != KM) {
      auc <- sapply(c(3, 5), function(t) {
        tryCatch(
          timeROC(te$time, te$event, risk, cause = 1, times = t, iid = FALSE)$AUC[2],
          error = function(e) NA_real_
        )
      })
      res[, `:=`(C = cindex(te$time, te$event, risk), AUC3 = auc[1], AUC5 = auc[2])]
    }
    res
  }))
}

# repeated 10-fold cross-validation in TCGA-UCEC
set.seed(2026)
REP <- 5
cv <- list()
for (r in seq_len(REP)) {
  fold <- sample(rep(1:10, length.out = nrow(A)))
  P <- NULL
  for (k in 1:10) {
    te <- A[fold == k]
    pk <- predict_all(A[fold != k], te)
    if (is.null(P)) {
      P <- lapply(pk, function(x) matrix(NA_real_, nrow(A), length(TT)))
    }
    for (m in names(pk)) {
      P[[m]][fold == k, ] <- pk[[m]]
    }
  }
  cv[[r]] <- cbind(rep = r, metrics(A, P))
}
CV <- rbindlist(cv)
cv_mean <- CV[, .(C = mean(C), AUC3 = mean(AUC3), AUC5 = mean(AUC5), IBS = mean(IBS)), by = model]
cv_mean[, setting := "TCGA 10-fold CV (5 repeats)"]

# training -> validation split, and TCGA -> CPTAC-3
tr <- A[cohort == "TCGA-train"]
va <- A[cohort == "TCGA-valid"]
split <- cbind(metrics(va, predict_all(tr, va)), setting = "TCGA train -> validation")
ext <- cbind(metrics(B, predict_all(A, B)), setting = "TCGA -> CPTAC-3 (external)")

R <- rbind(cv_mean, split, ext, fill = TRUE)
fwrite(R, file.path(RES, "T5_prediction_benchmark.csv"))
print(
  R[
    ,
    .(
      setting,
      model,
      C = round(C, 3),
      AUC3 = round(AUC3, 3),
      AUC5 = round(AUC5, 3),
      IBS = round(IBS, 4)
    )
  ]
)
