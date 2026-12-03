# Simulation of the role analysis (effect on Lambda vs effect on alpha)
# one binary covariate, prevalence 0.28, simulated from the fitted base model
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
# optional arguments: number of replicates and seed
args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 40L
seed <- if (length(args) >= 2) as.integer(args[2]) else 2026L
D <- load_data()
A <- D$tcga
base <- readRDS(file.path(RES, "fits_main.rds"))$base
p0 <- base$par
n <- nrow(A)
cens <- A$time[A$event == 0] # censoring times from patients without progression
xg <- exp(seq(log(C_PRIM), log(C_PRIM * K0), length.out = 4000))
E1inv <- approxfun(E1_exact(xg), xg, rule = 2) # inverse of E1 on [c, c*kappa0]
rlat <- function(m, alpha_day) {
  b <- alpha_day * 365.25 / LK
  Z <- E1_exact(C_PRIM) - E1_exact(C_PRIM * K0)
  x <- E1inv(runif(m) * Z + E1_exact(C_PRIM * K0))
  -log(x / (C_PRIM * K0)) / b
}
sim <- function(bL, bA) {
  x <- rbinom(n, 1, 0.28)
  Lam <- exp(p0[1] + bL * x)
  al <- exp(p0[2] + bA * x + exp(p0[3]) * rnorm(n))
  N <- rpois(n, Lam)
  T <- sapply(seq_len(n), function(i) if (N[i] == 0) Inf else min(rlat(N[i], al[i])))
  C <- sample(cens, n, replace = TRUE)
  data.table(time = pmax(pmin(T, C), 1e-3), event = as.integer(T <= C), x = x)
}
effects <- list(burden = c(1.0, 0), growth = c(0, 0.5), null = c(0, 0))
run_scenario <- function(scen) {
  eff <- effects[[scen]]
  set.seed(seed)
  rbindlist(lapply(seq_len(R), function(r) {
    d <- sim(eff[1], eff[2])
    f0 <- fit_dgpt(d, start = p0, hess = FALSE)
    one <- function(on) {
      best <- NULL
      for (b0 in c(0.3, -0.3)) {
        st <- if (on == "L") c(f0$par[1], b0, f0$par[2:3]) else c(f0$par[1:2], b0, f0$par[3])
        f <- if (on == "L") {
          fit_dgpt(d, varsL = "x", start = st, hess = FALSE)
        } else {
          fit_dgpt(d, varsA = "x", start = st, hess = FALSE)
        }
        if (is.null(best) || f$nll < best$nll) best <- f
      }
      best
    }
    fL <- one("L")
    fA <- one("A")
    data.table(
      scenario = scen,
      rep = r,
      events = sum(d$event),
      LR_L = 2 * (f0$nll - fL$nll),
      LR_A = 2 * (f0$nll - fA$nll),
      bL = fL$par[2],
      bA = fA$par[3]
    )
  }))
}
out <- rbindlist(lapply(names(effects), run_scenario))

# role: significant at 5% on at least one parameter, then the parameter with the lower AIC
crit <- qchisq(0.95, 1)
out[, `:=`(sigL = LR_L > crit, sigA = LR_A > crit)]
out[, role := fifelse(!sigL & !sigA, "none", fifelse(LR_L >= LR_A, "Lambda", "alpha"))]
fwrite(out, file.path(RES, "T17_role_assignment_simulation_replicates.csv"))
T17 <- out[, .(
  replicates = .N,
  mean_events = mean(events),
  reject_on_Lambda = mean(sigL),
  reject_on_alpha = mean(sigA),
  assigned_Lambda = mean(role == "Lambda"),
  assigned_alpha = mean(role == "alpha"),
  assigned_none = mean(role == "none")
), by = scenario]
fwrite(T17, file.path(RES, "T17_role_assignment_simulation.csv"))
print(T17)
