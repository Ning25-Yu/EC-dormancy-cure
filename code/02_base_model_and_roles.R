# Base model, latency comparison and covariate roles (Lambda or alpha)
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
D <- load_data()
A <- D$tcga
ws <- function(p, nL, nA) c(p[1], rep(0, nL), p[2], rep(0, nA), p[3])
base <- fit_dgpt(A)
q <- predict_dgpt(base, A)
emp <- lapply(c("weibull", "gamma", "lnorm"), function(f) fit_ptm(A, character(0), f))
mix0 <- fit_mix(A, character(0))
T1 <- data.table(
  model = c(
    "DG-PT, mechanistic latency",
    "Promotion-time, Weibull latency",
    "Promotion-time, gamma latency",
    "Promotion-time, log-normal latency",
    "Logistic/Weibull mixture cure"
  ),
  n_par = c(base$np, sapply(emp, `[[`, "np"), mix0$np), logLik = -c(
    base$nll,
    sapply(emp, `[[`, "nll"),
    mix0$nll
  ), AIC = c(base$aic, sapply(emp, `[[`, "aic"), mix0$aic),
  cure_fraction = c(q$cure[1], sapply(emp, `[[`, "cure0"), plogis(mix0$par[1]))
)
fwrite(T1, file.path(RES, "T1_base_models.csv"))
print(T1[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat(
  sprintf(
    "base: Lambda=%.3f alpha=%.4f/day (tau_vis %.2f y) omega=%.2f\n",
    q$Lambda[1],
    q$alpha[1],
    q$tau[1],
    q$omega
  )
)
# sensitivity to the seeding-profile constant c
sens <- rbindlist(lapply(list(c(3.5, 1), c(3.5, 2 / 3), c(5, 2 / 3), c(2, 2 / 3), c(3.5, 0.5)), function(v) {
  assign("C_PRIM", v[2] * c_from_diam(v[1]), envir = .GlobalEnv)
  f <- fit_dgpt(A, start = base$par, hess = FALSE)
  data.table(
    diameter_cm = v[1],
    gamma = v[2],
    c = C_PRIM,
    logLik = -f$nll,
    cure_fraction = exp(-exp(f$par[1])),
    alpha_day = exp(f$par[2]),
    omega = exp(f$par[3])
  )
}))
assign("C_PRIM", GAMMA_DISS * c_from_diam(D_PRIM), envir = .GlobalEnv)
fwrite(sens, file.path(RES, "S2_sensitivity_seeding_constant.csv"))
print(sens[, lapply(.SD, round, 3)])

# univariate role analysis (LR tests against the base model)
vars <- c(GENES, "score_z", CLIN, "serous", "age65")
# three starting values for the coefficient, since a start at zero can stall
ms <- function(on, v) {
  best <- NULL
  for (b0 in c(0, 0.3, -0.3)) {
    st <- if (on == "L") c(base$par[1], b0, base$par[2:3]) else c(base$par[1:2], b0, base$par[3])
    f <- if (on == "L") {
      fit_dgpt(
        A,
        varsL = v,
        start = st,
        hess = FALSE
      )
    } else {
      fit_dgpt(A, varsA = v, start = st, hess = FALSE)
    }
    if (is.null(best) || f$nll < best$nll) best <- f
  }
  if (on == "L") {
    fit_dgpt(
      A,
      varsL = v,
      start = best$par
    )
  } else {
    fit_dgpt(A, varsA = v, start = best$par)
  }
}
U <- rbindlist(lapply(vars, function(v) {
  fL <- ms("L", v)
  fA <- ms("A", v)
  data.table(
    covariate = v,
    beta_Lambda = fL$par[2],
    se_L = fL$se[2],
    LR_L = 2 * (base$nll - fL$nll),
    beta_alpha = fA$par[3],
    LR_A = 2 * (base$nll - fA$nll),
    AIC_L = fL$aic,
    AIC_A = fA$aic
  )
}))
U[
  ,
  `:=`(
    p_L = pchisq(pmax(LR_L, 0), 1, lower.tail = FALSE),
    p_A = pchisq(pmax(LR_A, 0), 1, lower.tail = FALSE)
  )
]
U[
  ,
  role := fifelse(
    pmin(p_L, p_A) > 0.05,
    "none",
    fifelse(AIC_L <= AIC_A, "dissemination (Lambda)", "growth (alpha)")
  )
]
fwrite(U, file.path(RES, "T2_univariate_roles.csv"))
print(
  U[
    ,
    .(
      covariate,
      beta_Lambda = round(beta_Lambda, 3),
      p_L = signif(p_L, 2),
      beta_alpha = round(beta_alpha, 3),
      p_A = signif(p_A, 2),
      dAIC_A_minus_L = round(AIC_A - AIC_L, 1),
      role
    )
  ]
)

# multivariable gene-level model and backward elimination by BIC
cand <- setdiff(vars, "score_z")
sig <- cand[U[match(cand, covariate), pmin(p_L, p_A)] < 0.05]
sL <- sig[U[match(sig, covariate), AIC_L <= AIC_A]]
sA <- setdiff(sig, sL)
cur <- fit_dgpt(A, sL, sA, start = ws(base$par, length(sL), length(sA)), hess = FALSE)
path <- list(
  data.table(
    step = 0,
    on_Lambda = paste(sL, collapse = "+"),
    on_alpha = paste(sA, collapse = "+"),
    BIC = cur$bic,
    AIC = cur$aic
  )
)
repeat {
  cands <- c(
    lapply(seq_along(cur$varsL), function(i) list(L = cur$varsL[-i], A = cur$varsA)),
    lapply(seq_along(cur$varsA), function(i) list(L = cur$varsL, A = cur$varsA[-i]))
  )
  if (!length(cands)) break
  fits <- lapply(
    cands,
    function(cc) {
      fit_dgpt(
        A,
        cc$L,
        cc$A,
        start = ws(base$par, length(cc$L), length(cc$A)),
        hess = FALSE
      )
    }
  )
  b <- which.min(sapply(fits, `[[`, "bic"))
  if (fits[[b]]$bic < cur$bic) {
    cur <- fits[[b]]
    path[[length(path) + 1]] <- data.table(
      step = length(path),
      on_Lambda = paste(cur$varsL, collapse = "+"),
      on_alpha = paste(cur$varsA, collapse = "+"),
      BIC = cur$bic,
      AIC = cur$aic
    )
  } else {
    break
  }
}
fwrite(rbindlist(path), file.path(RES, "T3_backward_selection_path.csv"))
print(rbindlist(path))
final <- fit_dgpt(A, cur$varsL, cur$varsA, start = cur$par)
fwrite(
  data.table(parameter = names(final$par), estimate = final$par, se = final$se),
  file.path(RES, "T4_gene_level_model_estimates.csv")
)
print(round(rbind(final$par, final$se), 3))
saveRDS(list(base = base, final = final, U = U), file.path(RES, "fits_main.rds"))
