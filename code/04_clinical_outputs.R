# Cure probability, conditional cure, time to cure and relapse timing
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
D <- load_data()
A <- D$tcga
B <- D$cptac
XV <- c("score_z", "stage34", "g3")
A[, stratum := paste0(group, " risk, stage ", fifelse(stage34 == 1, "III-IV", "I-II"))]
B[, stratum := paste0(group, " risk, stage ", fifelse(stage34 == 1, "III-IV", "I-II"))]
fit <- fit_dgpt(A, XV)
q <- predict_dgpt(fit, A)
qB <- predict_dgpt(fit, B)
est <- data.table(parameter = names(fit$par), estimate = fit$par, se = fit$se)[
  ,
  `:=`(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se)
]
fwrite(est, file.path(RES, "T6_score_model_estimates.csv"))
print(est[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
A[
  ,
  `:=`(
    Lambda = q$Lambda,
    cure_prob = q$cure,
    ttc95 = time_to_cure(q$Lambda, q$alpha[1], q$omega, 0.05),
    ttc90 = time_to_cure(q$Lambda, q$alpha[1], q$omega, 0.10)
  )
]
B[
  ,
  `:=`(
    Lambda = qB$Lambda,
    cure_prob = qB$cure,
    ttc95 = time_to_cure(qB$Lambda, qB$alpha[1], qB$omega, 0.05),
    ttc90 = time_to_cure(qB$Lambda, qB$alpha[1], qB$omega, 0.10)
  )
]
fwrite(
  A[, .(patient, cohort, stratum, score_z, stage34, g3, Lambda, cure_prob, ttc90, ttc95)],
  file.path(RES, "T7_patient_level_predictions_TCGA.csv")
)
fwrite(
  B[, .(patient, cohort, stratum, score_z, stage34, g3, Lambda, cure_prob, ttc90, ttc95)],
  file.path(RES, "T7_patient_level_predictions_CPTAC.csv")
)
tgrid <- c(0, 1, 2, 3, 5)
summ <- function(f, d) {
  qq <- predict_dgpt(f, d)
  al <- qq$alpha[1]
  om <- qq$omega
  S <- d[
    ,
    .(
      n = .N,
      Lambda = median(qq$Lambda[.I]),
      cure = mean(qq$cure[.I]),
      pfs5 = mean(surv_dgpt(rep(5, .N), qq$Lambda[.I], al, om))
    ),
    by = stratum
  ]
  S[, `:=`(ttc90 = time_to_cure(Lambda, al, om, 0.10), ttc95 = time_to_cure(Lambda, al, om, 0.05))]
  for (t in tgrid) {
    S[
      ,
      (paste0("cc_", t)) := if (t == 0) exp(-Lambda) else cond_cure(rep(t, .N), Lambda, al, om)
    ]
  }
  # lesion-level latency cdf
  Fl <- function(t) sum(GH$w * sapply(GH$x, function(x) lat(t, al * exp(om * x))$F))
  den <- sum(1 - exp(-qq$Lambda))
  # time to first relapse among patients who relapse
  Fp <- function(t) sum(1 - surv_dgpt(rep(t, nrow(d)), qq$Lambda, al, om)) / den
  qf <- function(p) uniroot(function(t) Fl(t) - p, c(1e-3, 80))$root
  list(
    S = S[order(stratum)],
    timing = c(
      lesion_t50 = qf(.5),
      lesion_t80 = qf(.8),
      lesion_t90 = qf(.9),
      lesion_t95 = qf(.95),
      F1 = Fp(1),
      F2 = Fp(2),
      F3 = Fp(3),
      F5 = Fp(5),
      lesion2 = Fl(2),
      lesion3 = Fl(3),
      lesion5 = Fl(5)
    )
  )
}
S0 <- summ(fit, A)

# marginal hazard ratio between two burdens
{
  q0 <- predict_dgpt(fit, A)
  hz <- function(t, Lam) {
    e <- 1e-3
    -(
      log(
        surv_dgpt(t + e, Lam, q0$alpha[1], q0$omega)
      ) - log(surv_dgpt(t - e, Lam, q0$alpha[1], q0$omega))
    ) / (2 * e)
  }
  MH <- data.table(t = c(0.5, 1, 2, 3, 5))
  MH[, HR_1.2_vs_0.3 := sapply(t, function(x) hz(x, 1.2) / hz(x, 0.3))]
  MH[, burden_ratio := 4]
  fwrite(MH, file.path(RES, "T18_marginal_hazard_ratio.csv"))
  print(MH)
}
set.seed(2026)
NB <- 200
bs <- lapply(seq_len(NB), function(b) {
  Ab <- A[sample(.N, replace = TRUE)]
  fb <- fit_dgpt(Ab, XV, start = fit$par, hess = FALSE)
  summ(fb, A)
})
num <- setdiff(names(S0$S), c("stratum", "n"))
arr <- simplify2array(lapply(bs, function(x) as.matrix(x$S[, num, with = FALSE])))
lo <- apply(arr, 1:2, quantile, 0.025, na.rm = TRUE)
hi <- apply(arr, 1:2, quantile, 0.975, na.rm = TRUE)
ST <- copy(S0$S)
for (v in num) {
  ST[, (paste0(v, "_lo")) := lo[, v]]
  ST[, (paste0(v, "_hi")) := hi[, v]]
}
km5 <- A[,
  {
    s <- summary(survfit(Surv(time, event) ~ 1), times = 5, extend = TRUE)
    .(km5 = s$surv, km5_lo = s$lower, km5_hi = s$upper, events = sum(event))
  },
  by = stratum
]
ST <- merge(ST, km5, by = "stratum")
fwrite(ST, file.path(RES, "T8_strata_cure_and_time_to_cure.csv"))
print(ST[, .(stratum, n, events,
  cure = sprintf(
    "%.2f (%.2f-%.2f)",
    cure,
    cure_lo,
    cure_hi
  ), pfs5_model = round(pfs5, 2), km5 = sprintf("%.2f (%.2f-%.2f)", km5, km5_lo, km5_hi),
  ttc90 = sprintf(
    "%.1f (%.1f-%.1f)",
    ttc90,
    ttc90_lo,
    ttc90_hi
  ), ttc95 = sprintf(
    "%.1f (%.1f-%.1f)",
    ttc95,
    ttc95_lo,
    ttc95_hi
  ), cc_2 = round(
    cc_2,
    2
  ), cc_5 = round(
    cc_5,
    2
  )
)])
tm <- sapply(bs, `[[`, "timing")
TM <- data.table(
  quantity = names(S0$timing),
  estimate = S0$timing,
  lo = apply(tm, 1, quantile, .025),
  hi = apply(tm, 1, quantile, .975)
)
fwrite(TM, file.path(RES, "T9_relapse_timing.csv"))
print(TM[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

# external calibration in CPTAC-3 at 3 years
exc <- B[,
  {
    s <- summary(survfit(Surv(time, event) ~ 1), times = 3, extend = TRUE)
    .(
      n = .N,
      events = sum(event),
      km3 = s$surv,
      km3_lo = s$lower,
      km3_hi = s$upper,
      model3 = mean(surv_dgpt(rep(3, .N), Lambda, qB$alpha[1], qB$omega))
    )
  },
  by = stratum
][order(stratum)]
fwrite(exc, file.path(RES, "T10_external_calibration_CPTAC.csv"))
print(exc[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

# landmark check: relapse-free at 2 years, prediction at 5 years
lm <- function(d, qq, lab) {
  L <- d[time > 2]
  pr <- surv_dgpt(
    rep(5, nrow(L)),
    L$Lambda,
    qq$alpha[1],
    qq$omega
  ) / surv_dgpt(rep(2, nrow(L)), L$Lambda, qq$alpha[1], qq$omega)
  g <- cut(
    pr,
    quantile(pr, c(0, .5, 1)),
    include.lowest = TRUE,
    labels = c("lower half", "upper half")
  )
  L[,
    {
      s <- summary(survfit(Surv(time - 2, event) ~ 1), times = 3, extend = TRUE)
      .(
        cohort = lab,
        n = .N,
        events = sum(event),
        observed = s$surv,
        obs_lo = s$lower,
        obs_hi = s$upper,
        predicted = mean(pr[.I])
      )
    },
    by = .(half = g)
  ]
}
LM <- rbind(lm(A, q, "TCGA"), lm(B, qB, "CPTAC-3"))
fwrite(LM, file.path(RES, "T11_landmark_2y_conditional.csv"))
print(LM[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

# molecular subtype (not used in the model)
sub <- A[!is.na(subtype) & subtype != "",
  {
    s <- summary(survfit(Surv(time, event) ~ 1), times = 5, extend = TRUE)
    .(
      n = .N,
      events = sum(event),
      km5 = s$surv,
      km5_lo = s$lower,
      km5_hi = s$upper,
      model_pfs5 = mean(surv_dgpt(rep(5, .N), Lambda, q$alpha[1], q$omega)),
      mean_cure = mean(cure_prob)
    )
  },
  by = subtype
][order(-mean_cure)]
fwrite(sub, file.path(RES, "T12_molecular_subtype_check.csv"))
print(sub[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
saveRDS(
  list(fit = fit, A = A, B = B, boot = lapply(bs, `[[`, "timing")),
  file.path(RES, "fit_score_model.rds")
)
