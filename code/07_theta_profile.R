# Profile likelihood over the immune level theta
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
D <- load_data()
A <- D$tcga
h <- 1e4
L <- LK
yd <- log(V_DET)
phi <- function(y) (L - y) * (h + exp(y))
K0ref <- K0
Tth <- function(th) {
  integrate(
    function(y) (h + exp(y)) / (phi(y) - th),
    0,
    yd,
    rel.tol = 1e-10
  )$value
}
base <- readRDS(file.path(RES, "fits_main.rds"))$base
XV <- c("score_z", "stage34", "g3")
out <- rbindlist(lapply(c(0, 0.5e5, 1.0e5, 1.5e5, 2.0e5), function(th) {
  k <- exp(Tth(th))
  assign("K0", k, envir = .GlobalEnv)
  assign("C_VIS", LK * log(k), envir = .GlobalEnv)
  f0 <- fit_dgpt(A, hess = FALSE)
  f1 <- fit_dgpt(A, XV, start = c(f0$par[1], 0.3, 1, 0.4, f0$par[2:3]))
  data.table(
    theta = th,
    kappa_theta = k,
    logLik_base = -f0$nll,
    cure_base = exp(-exp(f0$par[1])),
    alpha_day = exp(f0$par[2]),
    tau_years = tau_years(exp(f0$par[2])),
    omega = exp(f0$par[3]),
    logLik_score_model = -f1$nll,
    coef_score = f1$par[2],
    se_score = f1$se[2],
    coef_stage = f1$par[3],
    coef_grade = f1$par[4]
  )
}))
assign("K0", K0ref, envir = .GlobalEnv)
assign("C_VIS", LK * log(K0ref), envir = .GlobalEnv)
fwrite(out, file.path(RES, "N9_theta_profile.csv"))
print(out)
