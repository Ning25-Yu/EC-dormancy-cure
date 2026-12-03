# First-order model: equilibria, finite-volume scheme, stability, survival, simulation
# dy/dt = b[(L - y) - theta/(h + e^y)], elimination hazard eps * b * theta/(h + e^y)
# theta' = mu(theta0 - theta) + rho * theta * W/(eta + W), rho = mu(1 - theta0/thetamax)
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
fit <- readRDS(file.path(RES, "fits_main.rds"))$base
Lam0 <- unname(exp(fit$par[1]))
b <- unname(exp(fit$par[2])) * 365.25 / LK
L <- LK
yd <- log(V_DET)
h <- 1e4
gam <- GAMMA_DISS
ydiag <- L - C_PRIM / gam
td <- log(L / (L - ydiag)) / b
cP <- C_PRIM
beta0_real <- Lam0 * b / (E1_exact(cP) - E1_exact(cP * K0))
phi <- function(y) (L - y) * (h + exp(y))
G <- function(y, th) b * ((L - y) - th / (h + exp(y)))
mfun <- function(y, th) b * th / (h + exp(y))
yp <- function(t) L - (L - ydiag) * exp(-b * t)
Wp <- function(t) ifelse(t < 0, exp(yp(pmin(t, 0))), 0)
beta <- function(y, b0) b0 * exp(gam * (y - L))

# (1) equilibria and fold points
ym <- uniroot(function(y) exp(y) * (L - y - 1) - h, c(0, L - 2), tol = 1e-12)$root
yM <- uniroot(function(y) exp(y) * (L - y - 1) - h, c(L - 2, L - 1), tol = 1e-12)$root
phimin <- phi(ym)
phi0 <- phi(0)
phimax <- phi(yM)
eqs <- function(th) {
  r <- c(y1 = NA, y2 = NA, yplus = NA)
  f <- function(y) phi(y) - th
  if (th > phimin && th < phi0) {
    r["y1"] <- uniroot(f, c(0, ym), tol = 1e-12)$root
  }
  if (th > phimin && th < phimax) r["y2"] <- uniroot(f, c(ym, yM), tol = 1e-12)$root
  if (th < phimax) r["yplus"] <- uniroot(f, c(yM, L), tol = 1e-13)$root
  r
}
thg <- exp(seq(log(2e4), log(phi0 * 1.5), length.out = 400))
BIF <- rbindlist(lapply(thg, function(t) data.table(theta = t, t(eqs(t)))))
fwrite(
  data.table(
    h = h,
    y_m = ym,
    y_M = yM,
    phi_min = phimin,
    phi_0 = phi0,
    phi_max = phimax,
    b = b,
    t_d = td,
    beta0_real = beta0_real
  ),
  file.path(RES, "N1_fold_points.csv")
)
cat(
  sprintf(
    "fold: y_m=%.3f (%.0f cells) phi_min=%.4g; phi(0)=%.4g; y_M=%.3f phi_max=%.4g; b=%.4f t_d=%.2f beta0=%.3f\n",
    ym,
    exp(ym),
    phimin,
    phi0,
    yM,
    phimax,
    b,
    td,
    beta0_real
  )
)

# (2) finite-volume scheme for the coupled system
fv <- function(J, T0, T1, P, u0 = NULL, primary = TRUE, snaps = NULL, cfl = 0.9, feedback = TRUE) {
  dy <- L / J
  yc <- (seq_len(J) - 0.5) * dy
  yf <- (0:J) * dy
  ey <- exp(yc)
  bet <- beta(yc, P$beta0)
  dt <- cfl / (2 * b * L / dy + P$eps * b * P$thmax / (h + 1))
  nst <- ceiling((T1 - T0) / dt)
  dt <- (T1 - T0) / nst
  u <- if (is.null(u0)) numeric(J) else u0(yc)
  th <- P$th_init
  t <- T0
  out <- vector("list", nst + 1)
  minu <- Inf # minimum of u over all steps
  def <- 0
  SN <- list()
  rho <- P$mu * (1 - P$th0 / P$thmax)
  thmin <- th
  thmaxobs <- th
  for (n in 0:nst) {
    Wm <- sum(ey * u) * dy
    N <- sum(u) * dy
    out[[n + 1]] <- c(
      t = t,
      theta = th,
      Wm = Wm,
      N = N,
      B = if (primary) {
        beta(yp(min(t, 0)), P$beta0) * (t < 0) +
          sum(bet * u) * dy
      } else {
        sum(bet * u) * dy
      }
    )
    if (
      !is.null(snaps) && any(abs(snaps - t) < dt / 2)
    ) {
      SN[[length(SN) + 1]] <- data.table(t = round(t, 2), y = yc, u = u)
    }
    if (n == nst) break
    Gf <- G(yf, th)
    Gp <- pmax(Gf, 0)
    Gm <- pmin(Gf, 0)
    d <- P$eps * mfun(yc, th)
    inflow <- out[[n + 1]]["B"]
    Fl <- numeric(J + 1)
    Fl[1] <- inflow
    Fl[2:J] <- Gp[2:J] * u[1:(J - 1)] + Gm[2:J] * u[2:J]
    Fl[J + 1] <- Gp[J + 1] * u[J]
    un <- u - dt / dy * (Fl[-1] - Fl[-(J + 1)]) - dt * d * u
    def <- max(
      def,
      abs(sum(un) * dy - (N + dt * (inflow - Fl[J + 1] - sum(d * u) * dy))) / max(N, 1e-300)
    )
    W <- (if (primary) Wp(t) else 0) + (if (feedback) Wm else 0)
    th <- th + dt * (P$mu * (P$th0 - th) + rho * th * W / (P$eta + W))
    u <- un
    t <- t + dt
    minu <- min(minu, min(u))
    thmin <- min(thmin, th)
    thmaxobs <- max(thmaxobs, th)
  }
  list(
    tr = as.data.table(do.call(rbind, out)),
    y = yc,
    u = u,
    minu = minu,
    defect = def,
    snaps = rbindlist(SN),
    dy = dy,
    th_range = c(thmin, thmaxobs)
  )
}
# dormancy scenario
PD <- list(
  beta0 = beta0_real,
  eps = 0.1,
  th0 = 2.0e5,
  thmax = 2.7e5,
  mu = 1,
  eta = 1e5,
  th_init = 2.0e5
)
# no dormant state
PG <- modifyList(PD, list(th0 = 1.0e5, thmax = 1.6e5, th_init = 1.0e5, eta = 1e7))
r1 <- fv(1600, -td, 8, PD, snaps = c(-3, -1, 0, 0.5, 1, 1.5, 2, 3, 4))
cat(
  sprintf(
    "coupled run: min u %.2e; relative mass defect %.2e; theta range [%.4g, %.4g]\n",
    r1$minu,
    r1$defect,
    r1$th_range[1],
    r1$th_range[2]
  )
)
# heat map data
rh <- fv(800, -td, 8, PD, snaps = seq(-4, 8, by = 0.05))
th_surg <- r1$tr[which.min(abs(t))]$theta
tc <- log((th_surg - PD$th0) / (phimin - PD$th0)) / PD$mu
cat(sprintf("dormancy scenario: theta at surgery %.4g; escape time t_c = %.3f y\n", th_surg, tc))

# (3) grid convergence against the exact solution for frozen theta
conv_test <- function(th, eps, Tend = 1.5) {
  yy <- seq(0, 20, length.out = 200001)
  tauv <- c(0, cumsum((1 / G(yy[-1], th) + 1 / G(yy[-length(yy)], th)) / 2 * diff(yy)))
  Hv <- c(
    0,
    cumsum(
      (
        eps * mfun(yy[-1], th) / G(yy[-1], th) +
          eps * mfun(yy[-length(yy)], th) / G(yy[-length(yy)], th)
      ) / 2 * diff(yy)
    )
  )
  tau <- approxfun(yy, tauv, rule = 2)
  tinv <- approxfun(tauv, yy, rule = 2)
  Hc <- approxfun(yy, Hv, rule = 2)
  u0 <- function(y) exp(-(y - 4)^2 / (2 * 0.6^2))
  exact <- function(y) {
    a <- tau(y) - Tend
    y0 <- tinv(pmax(a, 0))
    ifelse(a > 0 & y < 20, G(y0, th) * u0(y0) / G(y, th) * exp(-(Hc(y) - Hc(y0))), 0)
  }
  P <- list(beta0 = 0, eps = eps, th0 = th, thmax = th * 1.0000001, mu = 1, eta = 1e7, th_init = th)
  rbindlist(lapply(c(100, 200, 400, 800, 1600, 3200), function(J) {
    r <- fv(J, 0, Tend, P, u0 = u0, primary = FALSE)
    data.table(
      J = J,
      dy = r$dy,
      L1 = sum(abs(r$u - exact(r$y))) * r$dy,
      min_u = r$minu,
      defect = r$defect
    )
  }))
}
CV <- conv_test(1.5e5, 0.1)
CV[, order := c(NA, log2(L1[-.N] / L1[-1]))]
fwrite(CV, file.path(RES, "N2_fv_convergence.csv"))
print(CV)

# (4) linear stability of the disease-free state
char <- function(th, b0, eps, A = 400, n = 400000) {
  a <- seq(0, A, length.out = n + 1)
  da <- A / n
  y <- numeric(n + 1)
  for (i in 1:n) {
    k1 <- G(y[i], th)
    k2 <- G(y[i] + da * k1 / 2, th)
    y[i + 1] <- y[i] + da * k2
  } # midpoint rule
  dd <- eps * mfun(y, th)
  H <- c(0, cumsum((dd[-1] + dd[-(n + 1)]) / 2 * da))
  k <- beta(y, b0) * exp(-H)
  dinf <- dd[n + 1]
  kinf <- beta(y[n + 1], b0) * exp(-H[n + 1])
  chi <- function(r) {
    sum((k[-1] * exp(-r * a[-1]) + k[-(n + 1)] * exp(-r * a[-(n + 1)])) / 2 * da) +
      kinf * exp(-r * A) / (r + dinf)
  }
  list(
    R0 = chi(0),
    rstar = uniroot(function(r) chi(r) - 1, c(-dinf + 1e-9, 50), tol = 1e-12)$root,
    dinf = dinf,
    yinf = y[n + 1]
  )
}
u0s <- function(y) 1e-6 * exp(-(y - 1)^2 / (2 * 0.3^2))
stab <- rbindlist(lapply(list(c(0.5e5, 5), c(1.0e5, 5), c(1.5e5, 5), c(2.4e5, 5), c(2.6e5, 5)), function(v) {
  ch <- char(v[1], v[2], 0.1)
  P <- list(
    beta0 = v[2],
    eps = 0.1,
    th0 = v[1],
    thmax = max(2.7e5, v[1] * 1.01),
    mu = 1,
    eta = 1e7,
    th_init = v[1]
  )
  Tend <- if (v[1] > phimin) 12 else 60
  r <- fv(if (v[1] > phimin) 800 else 1600, 0, Tend, P, u0 = u0s, primary = FALSE, feedback = FALSE)
  k <- r$tr$t > 0.6 * Tend & r$tr$B > 0
  rn <- unname(coef(lm(log(r$tr$B[k]) ~ r$tr$t[k]))[2])
  data.table(
    theta0 = v[1],
    regime = ifelse(v[1] > phimin, "dormant", "escape"),
    R0 = ch$R0,
    r_star = ch$rstar,
    r_numerical = rn,
    d_inf = ch$dinf,
    y_inf = ch$yinf
  )
}))
fwrite(stab, file.path(RES, "N3_linear_stability.csv"))
print(stab)
# escape at baseline, dormancy at maximal stimulation
Psat <- list(beta0 = 5, eps = 0.1, th0 = 1.0e5, thmax = 2.6e5, mu = 1, eta = 1e7, th_init = 1.0e5)
rs <- fv(1600, 0, 45, Psat, u0 = u0s, primary = FALSE)
rsl <- fv(1600, 0, 45, Psat, u0 = u0s, primary = FALSE, feedback = FALSE)

# (5) relapse-free survival: formula vs simulation of the full model
thbar <- function(P, tt) {
  f <- function(t, th, p) {
    list(
      P$mu * (P$th0 - th) + P$mu * (1 - P$th0 / P$thmax) * th * Wp(t) / (P$eta + Wp(t))
    )
  }
  deSolve::ode(P$th_init, c(-td, tt), f, NULL, method = "lsoda", rtol = 1e-10, atol = 1e-8)[-1, 2]
}
lesion_paths <- function(P, w, tmax = 12, dt = 0.002) {
  tg <- seq(-td, tmax, by = dt)
  thv <- approxfun(tg, thbar(P, tg), rule = 2)
  nw <- length(w)
  y <- rep(NA_real_, nw)
  H <- numeric(nw)
  D <- rep(Inf, nw)
  Hd <- rep(NA_real_, nw)
  for (i in seq_along(tg)[-length(tg)]) {
    t <- tg[i]
    born <- which(is.na(y) & -w <= t + 1e-12)
    y[born] <- 0
    act <- which(!is.na(y) & !is.finite(D))
    if (!length(act)) next
    th1 <- thv(t)
    th2 <- thv(t + dt / 2)
    k1 <- G(y[act], th1)
    ymid <- y[act] + dt * k1 / 2
    k2 <- G(ymid, th2)
    H[act] <- H[act] + dt * P$eps * mfun(ymid, th2)
    ynew <- y[act] + dt * k2
    hit <- ynew >= yd
    D[act[hit]] <- t + dt * (yd - y[act[hit]]) / pmax(ynew[hit] - y[act[hit]], 1e-12)
    Hd[act[hit]] <- H[act[hit]]
    y[act] <- ynew
  }
  data.table(w = w, D = D, surv = exp(-Hd))
}
S_formula <- function(P, tt, nw = 3000) {
  w <- (seq_len(nw) - 0.5) / nw * td
  lp <- lesion_paths(P, w)
  lam <- beta(yp(-w), P$beta0)
  sapply(
    tt,
    function(t) {
      exp(
        -sum(lam * ifelse(is.finite(lp$D) & lp$D > 0 & lp$D <= t, lp$surv, 0)) * td / nw
      )
    }
  )
}
mc_full <- function(P, Np, tmax = 10, dt = 0.004, seed = 1) {
  set.seed(seed)
  tg <- seq(-td, tmax, by = dt)
  rho <- P$mu * (1 - P$th0 / P$thmax)
  th <- rep(P$th_init, Np)
  pid <- integer(0)
  y <- numeric(0)
  first <- rep(Inf, Np)
  for (t in tg) {
    nb <- if (t < 0) rpois(Np, beta(yp(t), P$beta0) * dt) else integer(Np)
    ns <- rpois(length(y), beta(y, P$beta0) * dt)
    newp <- c(rep(seq_len(Np), nb), rep(pid, ns))
    pid <- c(pid, newp)
    y <- c(y, numeric(length(newp)))
    Wm <- numeric(Np)
    if (length(y)) {
      s <- rowsum(exp(y), pid)
      Wm[as.integer(rownames(s))] <- s[, 1]
    }
    W <- Wp(t) + Wm
    if (length(y)) {
      thl <- th[pid]
      kill <- runif(length(y)) < 1 - exp(-dt * P$eps * mfun(y, thl))
      y <- y + dt * G(y + dt * G(y, thl) / 2, thl)
      det <- y >= yd & !kill
      if (any(det)) {
        fp <- tapply(rep(t + dt, sum(det)), pid[det], min)
        first[as.integer(names(fp))] <- pmin(first[as.integer(names(fp))], fp)
      }
      keep <- !kill & y < yd
      pid <- pid[keep]
      y <- y[keep]
    }
    th <- th + dt * (P$mu * (P$th0 - th) + rho * th * W / (P$eta + W))
  }
  first
}
tg <- c(0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)
SC <- list(
  `no stimulation` = modifyList(PG, list(beta0 = 4 * beta0_real, thmax = 1.0e5 * 1.000001)),
  `weak stimulation` = modifyList(PG, list(beta0 = 4 * beta0_real)),
  `dormancy and release` = modifyList(PD, list(beta0 = 20 * beta0_real, eps = 0.05))
)
V <- rbindlist(lapply(names(SC), function(nm) {
  P <- SC[[nm]]
  Tm <- mc_full(P, 30000, seed = 11)
  Tm <- Tm[Tm > 0]
  data.table(
    set = nm,
    t = tg,
    S_formula = S_formula(P, tg),
    S_mc = sapply(tg, function(t) mean(Tm > t)),
    n = length(Tm)
  )
}))
V[, abs_err := abs(S_formula - S_mc)]
fwrite(V, file.path(RES, "N4_survival_formula_vs_full_simulation.csv"))
print(V[, .(max_err = max(abs_err), n = n[1]), by = set])
# frozen-theta reduction vs time-dependent formula
Tth <- function(th) {
  integrate(
    function(y) (h + exp(y)) / (phi(y) - th),
    0,
    yd,
    rel.tol = 1e-10
  )$value
}
Pith <- function(th, eps) {
  exp(
    -eps * integrate(function(y) th / (phi(y) - th), 0, yd, rel.tol = 1e-10)$value
  )
}
S_frozen <- function(P, tt) {
  kth <- exp(Tth(P$th0))
  tau <- log(kth) / b
  LamT <- P$beta0 / b * (E1_exact(cP) - E1_exact(cP * kth))
  Fv <- ifelse(
    tt >= tau,
    1,
    (
      E1_exact(cP * kth * exp(-b * pmin(tt, tau))) - E1_exact(cP * kth)
    ) / (E1_exact(cP) - E1_exact(cP * kth))
  )
  exp(-Pith(P$th0, P$eps) * LamT * Fv)
}
tf <- seq(0.05, 10, by = 0.05)
FR <- rbindlist(lapply(c(1.000001, 1.05, 1.2, 1.6, 2.2), function(m) {
  P <- modifyList(PG, list(beta0 = 4 * beta0_real, thmax = 1e5 * m))
  data.table(mu = m, t = tf, S = S_formula(P, tf, 1500), S_frozen = S_frozen(P, tf))
}))
fwrite(
  FR[
    ,
    .(max_abs_diff = max(abs(S - S_frozen)), cure = S[.N], cure_frozen = S_frozen[.N]),
    by = .(stimulation_ratio = mu)
  ],
  file.path(RES, "N5_frozen_reduction_error.csv")
)
print(
  FR[
    ,
    .(max_abs_diff = max(abs(S - S_frozen)), cure = S[.N], cure_frozen = S_frozen[.N]),
    by = .(stimulation_ratio = mu)
  ]
)
# decoupling bound: sup |theta - theta_bar| <= rho * thetamax * sup W_m / (eta (mu - rho))
r1b <- fv(1600, -td, 8, PD, feedback = FALSE)
rhoD <- PD$mu * (1 - PD$th0 / PD$thmax)
k4 <- r1$tr$t <= 4 # feedback of occult lesions switched off
DEC <- data.table(
  sup_diff = max(abs(r1$tr$theta[k4] - r1b$tr$theta[k4])),
  bound = rhoD * PD$thmax * max(r1$tr$Wm[k4]) / (PD$eta * (PD$mu - rhoD)),
  sup_Wm = max(r1$tr$Wm[k4]),
  min_diff = min(r1$tr$theta[k4] - r1b$tr$theta[k4])
)
fwrite(DEC, file.path(RES, "N6_decoupling_error.csv"))
print(DEC)
# cure probability over (thetamax, eps), mu = 1, theta0 = 1e5
TT <- data.table(theta = c(0, 0.5e5, 1.0e5, 1.5e5, 2.0e5, 2.2e5))
TT[
  ,
  `:=`(
    T_theta = sapply(theta, Tth),
    tau_years = sapply(theta, Tth) / b,
    Pi_eps0.1 = sapply(theta, Pith, eps = 0.1)
  )
]
fwrite(TT, file.path(RES, "N8_detection_age_and_escape_fraction.csv"))
print(TT)
gr <- CJ(thmax = seq(1.05e5, 2.75e5, length.out = 18), eps = seq(0, 0.3, length.out = 13))
gr[, cure := mapply(function(tm, e) {
  P <- list(
    beta0 = 8 * beta0_real,
    eps = e,
    th0 = 1.0e5,
    thmax = tm,
    mu = 1,
    eta = 1e7,
    th_init = 1.0e5
  )
  S_formula(P, 11.9, 600)
}, thmax, eps)]
fwrite(gr, file.path(RES, "N7_cure_probability_map.csv"))
saveRDS(
  list(
    TT = TT,
    th_surg = th_surg,
    BIF = BIF,
    r1 = r1,
    rh = rh$snaps,
    CV = CV,
    stab = stab,
    rs = rs$tr,
    rsl = rsl$tr,
    V = V,
    FR = FR,
    gr = gr,
    tc = tc,
    fold = c(ym = ym, yM = yM, phimin = phimin, phi0 = phi0, phimax = phimax),
    PD = PD,
    PG = PG,
    SC = SC,
    b = b,
    td = td,
    h = h,
    yd = yd,
    L = L
  ),
  file.path(RES, "nonlinear_runs.rds")
)
