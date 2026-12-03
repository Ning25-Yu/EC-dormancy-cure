# Numerical checks of the closed-form results
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
suppressPackageStartupMessages(library(deSolve))
set.seed(2026)
fit <- readRDS(file.path(RES, "fits_main.rds"))$base
al <- exp(fit$par[2])
om <- exp(fit$par[3])
Lam <- exp(fit$par[1])
cc <- C_PRIM
# (1) Gompertz ODE: time to the detection size
gomp <- function(t, y, p) list((p["a"] - p["b"] * y) * 1) # y = ln V, dy/dt = alpha - b y
chk1 <- rbindlist(lapply(c(0.01, 0.02, 0.05), function(a) {
  b <- a / LK
  tau <- C_VIS / a
  rbindlist(lapply(c(0, 0.3, 0.7) * tau, function(u) {
    y0 <- LK * (1 - exp(-b * u))
    sol <- ode(
      c(y = y0),
      seq(0, tau, length.out = 20001),
      gomp,
      c(a = a, b = b),
      method = "lsoda",
      rtol = 1e-10,
      atol = 1e-12
    )
    tdet <- approx(sol[, "y"], sol[, "time"], xout = log(V_DET))$y
    data.table(
      alpha_day = a,
      age_at_surgery_days = u,
      analytic_days = tau - u,
      ode_days = tdet,
      abs_error_days = abs(tdet - (tau - u))
    )
  }))
}))
fwrite(chk1, file.path(RES, "V1_gompertz_detection_time_check.csv"))
cat("max error of detection time (days):", signif(max(chk1$abs_error_days), 3), "\n")
# (2) expected number of occult foci: closed form vs quadrature
chk2 <- rbindlist(lapply(c(1, 2.531, 3.8), function(c0) {
  rbindlist(lapply(c(0.01, 0.03), function(a) {
    b <- a / LK
    tau <- C_VIS / a
    data.table(
      c = c0,
      alpha_day = a,
      closed_form = (E1_exact(c0) - E1_exact(c0 * K0)) / b,
      quadrature = integrate(function(u) exp(-c0 * exp(b * u)), 0, tau, rel.tol = 1e-10)$value
    )
  }))
}))
chk2[, rel_error := abs(closed_form / quadrature - 1)]
fwrite(chk2, file.path(RES, "V2_seeding_integral_check.csv"))
cat("max relative error of the seeding integral:", signif(max(chk2$rel_error), 3), "\n")
# (3) Monte Carlo of the full process vs S(t) = E[exp(-Lambda F(t))]
N <- 200000
a_i <- al * exp(om * rnorm(N))
b_i <- a_i * 365.25 / LK
tau_i <- log(K0) / b_i
n_i <- rpois(N, Lam)
T <- rep(Inf, N)
idx <- which(n_i > 0)
umax <- function(n) n # ages by inverse cdf on a fine grid
sg <- seq(0, log(K0), length.out = 4001)
dens <- exp(-cc * exp(sg))
cdf <- cumsum(dens)
cdf <- cdf / cdf[length(cdf)]
for (i in idx) {
  s <- approx(cdf, sg, xout = runif(n_i[i]), rule = 2)$y
  T[i] <- min(tau_i[i] - s / b_i[i])
}
tg <- seq(0.25, 12, by = 0.25)
V3 <- data.table(
  t = tg,
  monte_carlo = sapply(tg, function(t) mean(T > t)),
  formula = sapply(tg, function(t) surv_dgpt(t, Lam, al, om))
)
V3[, abs_error := abs(monte_carlo - formula)]
fwrite(V3, file.path(RES, "V3_monte_carlo_vs_formula.csv"))
cat(
  sprintf(
    "Monte Carlo (N=%d): max |S_mc - S_formula| = %.4f ; cure fraction mc %.4f vs exp(-Lambda) %.4f\n",
    N,
    max(V3$abs_error),
    mean(is.infinite(T)),
    exp(-Lam)
  )
)
