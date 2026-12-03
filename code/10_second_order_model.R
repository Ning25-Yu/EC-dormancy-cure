# Second-order model with size diffusion D(y) = sigma * exp(-y)
# du/dt + d/dy [G u - D du/dy] = -d u, births at y = 0, zero flux at y = L
# single lesion: dy = [G - D] dt + sqrt(2 D) dB, reflected at y = 0
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
suppressPackageStartupMessages({
  library(Matrix)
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
cP <- C_PRIM
ydiag <- L - cP / gam
td <- log(L / (L - ydiag)) / b
beta0_real <- Lam0 * b / (E1_exact(cP) - E1_exact(cP * K0))
phi <- function(y) (L - y) * (h + exp(y))
G <- function(y, th) b * ((L - y) - th / (h + exp(y)))
mfun <- function(y, th) b * th / (h + exp(y))
Dc <- function(y, sg) sg * exp(-y)
yp <- function(t) L - (L - ydiag) * exp(-b * t)
Wp <- function(t) ifelse(t < 0, exp(yp(pmin(t, 0))), 0)
beta <- function(y, b0) b0 * exp(gam * (y - L))
ym <- uniroot(function(y) exp(y) * (L - y - 1) - h, c(0, L - 2), tol = 1e-12)$root
yM <- uniroot(function(y) exp(y) * (L - y - 1) - h, c(L - 2, L - 1), tol = 1e-12)$root
th1 <- phi(ym)
th2 <- phi(0)
y1f <- function(th) uniroot(function(y) phi(y) - th, c(0, ym), tol = 1e-12)$root
y2f <- function(th) uniroot(function(y) phi(y) - th, c(ym, yM), tol = 1e-12)$root

# discrete operators on [0, ymax], right end zero-flux or absorbing
ops <- function(J, ymax, sg, absorb = FALSE) {
  dy <- ymax / J
  yc <- (seq_len(J) - 0.5) * dy
  yf <- (0:J) * dy
  Df <- Dc(yf, sg)
  Df[1] <- 0
  cond <- Df / dy^2
  cond[J + 1] <- if (absorb) 2 * Dc(ymax, sg) / dy^2 else 0
  LamD <- bandSparse(
    J,
    J,
    k = c(-1, 0, 1),
    diagonals = list(cond[2:J], -(cond[1:J] + cond[2:(J + 1)]), cond[2:J])
  )
  list(J = J, dy = dy, yc = yc, yf = yf, LamD = LamD, absorb = absorb, ymax = ymax)
}
advflux <- function(O, u, th, inflow) {
  Gf <- G(O$yf, th)
  Fl <- numeric(O$J + 1)
  Fl[1] <- inflow
  j <- 2:O$J
  Fl[j] <- pmax(Gf[j], 0) * u[j - 1] + pmin(Gf[j], 0) * u[j]
  Fl[O$J + 1] <- if (O$absorb) pmax(Gf[O$J + 1], 0) * u[O$J] else 0
  Fl
}

# IMEX scheme: explicit upwind transport and reaction, implicit diffusion
fv2 <- function(J, T0, T1, P, u0 = NULL, primary = TRUE, feedback = TRUE, snaps = NULL, cfl = 0.9) {
  O <- ops(J, L, P$sg)
  dy <- O$dy
  yc <- O$yc
  ey <- exp(yc)
  bet <- beta(yc, P$beta0)
  dt <- cfl / (2 * b * L / dy + P$eps * b * P$thmax / (h + 1))
  nst <- ceiling((T1 - T0) / dt)
  dt <- (T1 - T0) / nst
  M <- Diagonal(J) - dt * O$LamD
  ch <- Cholesky(forceSymmetric(M))
  u <- if (is.null(u0)) numeric(J) else u0(yc)
  th <- P$th_init
  t <- T0
  rho <- P$mu * (1 - P$th0 / P$thmax)
  tr <- matrix(NA_real_, nst + 1, 5, dimnames = list(NULL, c("t", "theta", "Wm", "N", "B")))
  minu <- Inf # minimum of u over all steps
  def <- 0
  SN <- list()
  thr <- c(th, th)
  for (n in 0:nst) {
    Wm <- sum(ey * u) * dy
    N <- sum(u) * dy
    B <- (if (primary && t < 0) beta(yp(t), P$beta0) else 0) + sum(bet * u) * dy
    tr[n + 1, ] <- c(t, th, Wm, N, B)
    if (
      !is.null(snaps) && any(abs(snaps - t) < dt / 2)
    ) {
      SN[[length(SN) + 1]] <- data.table(t = round(t, 2), y = yc, u = u)
    }
    if (n == nst) break
    d <- P$eps * mfun(yc, th)
    Fl <- advflux(O, u, th, B)
    rhs <- u - dt / dy * (Fl[-1] - Fl[-(J + 1)]) - dt * d * u
    un <- as.numeric(solve(ch, rhs))
    def <- max(
      def,
      abs(sum(un) * dy - (N + dt * (B - sum(d * u) * dy))) / max(sum(un) * dy, 1e-300)
    )
    W <- (if (primary) Wp(t) else 0) + (if (feedback) Wm else 0)
    th <- th + dt * (P$mu * (P$th0 - th) + rho * th * W / (P$eta + W))
    u <- un
    t <- t + dt
    minu <- min(minu, min(u))
    thr <- range(c(thr, th))
  }
  list(
    tr = as.data.table(tr),
    y = yc,
    u = u,
    minu = minu,
    defect = def,
    snaps = rbindlist(SN),
    dy = dy,
    th_range = thr
  )
}

# stationary resolvent problem, chi(r) = int beta g
# Scharfetter-Gummel fluxes for the stationary problems (upwind adds diffusion |G| dy / 2)
bern <- function(x) {
  o <- x / expm1(x)
  o[abs(x) < 1e-8] <- 1 - x[abs(x) < 1e-8] / 2
  o[x > 600] <- 0
  o[x < -600] <- -x[x < -600]
  o
}
# flux = "sg" or "upwind" (upwind only for the comparison in 2b)
resolv <- function(th, sg, eps, r = 0, J = 1600, ymax = L, absorb = FALSE, flux = c("sg", "upwind")) {
  flux <- match.arg(flux)
  O <- ops(J, ymax, sg, absorb)
  dy <- O$dy
  yi <- O$yf[2:J]
  Di <- Dc(yi, sg)
  Gi <- G(yi, th)
  if (flux == "sg") {
    Pe <- Gi * dy / Di
    a <- Di / dy * bern(-Pe)
    cc <- Di / dy * bern(Pe) # flux = a u_left - cc u_right
  } else {
    a <- pmax(Gi, 0) + Di / dy
    cc <- -pmin(Gi, 0) + Di / dy
  }
  oc <- if (!absorb) {
    0
  } else if (flux == "sg") {
    Dn <- Dc(ymax, sg)
    Dn / (dy / 2) * bern(-G(ymax, th) * (dy / 2) / Dn)
  } else {
    max(G(ymax, th), 0) + 2 * Dc(ymax, sg) / dy
  }
  dg <- r + eps * mfun(O$yc, th) + c(a, oc) / dy + c(0, cc) / dy
  A <- bandSparse(J, J, k = c(-1, 0, 1), diagonals = list(-a / dy, dg, -cc / dy))
  g <- as.numeric(solve(A, c(1 / dy, rep(0, J - 1))))
  list(O = O, g = g, out = oc * g[J])
}
chi <- function(r, th, sg, eps, b0) {
  R <- resolv(th, sg, eps, r)
  sum(beta(R$O$yc, b0) * R$g) * R$O$dy
}
# detection probability of a one-cell lesion
qesc <- function(th, sg, eps) resolv(th, sg, eps, 0, J = 1200, ymax = yd, absorb = TRUE)$out

# (1) mean escape time: formula vs simulation
Phi <- function(y, th, sg) {
  sapply(
    y,
    function(z) -integrate(function(s) G(s, th) / Dc(s, sg), 0, z, rel.tol = 1e-10)$value
  )
}
mfpt <- function(th, sg, n = 20000) {
  y2 <- y2f(th)
  z <- seq(0, y2, length.out = n + 1)
  dz <- y2 / n
  Gz <- G(z, th) / Dc(z, sg)
  P <- -c(0, cumsum((Gz[-1] + Gz[-(n + 1)]) / 2 * dz))
  I <- c(0, cumsum((exp(-P[-1]) + exp(-P[-(n + 1)])) / 2 * dz))
  f <- exp(P) / Dc(z, sg) * I
  Tz <- rev(c(0, cumsum(rev((f[-1] + f[-(n + 1)]) / 2 * dz))))
  list(
    T_from_0 = Tz[1],
    T_from_y1 = approx(z, Tz, y1f(th))$y,
    barrier = approx(z, P, y2)$y - approx(z, P, y1f(th))$y
  )
}
sde_exit <- function(th, sg, n, y0, ystop, tmax, dt = 2e-4, eps = 0, seed = 1) {
  set.seed(seed)
  y <- rep(y0, n)
  tex <- rep(NA_real_, n)
  st <- rep(0L, n)
  act <- seq_len(n)
  t <- 0
  while (length(act) && t < tmax) {
    ya <- y[act]
    Dv <- Dc(ya, sg)
    yn <- abs(ya + (G(ya, th) - Dv) * dt + sqrt(2 * Dv * dt) * rnorm(length(act)))
    t <- t + dt
    kill <- if (eps > 0) runif(length(act)) < 1 - exp(-dt * eps * mfun(ya, th)) else rep(FALSE, length(act))
    hit <- yn >= ystop & !kill
    tex[act[hit]] <- t
    st[act[hit]] <- 1L
    st[act[kill]] <- 2L
    y[act] <- yn
    act <- act[!(hit | kill)]
  }
  list(t = tex, status = st)
}
sg0 <- 10
E1t <- rbindlist(lapply(list(c(2.252e5, 50), c(2.256e5, 50), c(2.26e5, 50), c(2.26e5, 10), c(2.30e5, 10), c(2.50e5, 10)), function(v) {
  th <- v[1]
  sg <- v[2]
  m <- mfpt(th, sg)
  sim <- sg == 50
  s <- if (sim) {
    sde_exit(
      th,
      sg,
      2000,
      y1f(th),
      y2f(th),
      tmax = 15 * m$T_from_y1,
      dt = 1e-3,
      seed = 3
    )
  } else {
    list(t = NA_real_, status = NA)
  }
  data.table(
    theta = th,
    sigma = sg,
    y1 = y1f(th),
    y2 = y2f(th),
    barrier = m$barrier,
    mfpt_formula = m$T_from_y1,
    mfpt_sim = if (sim) mean(s$t, na.rm = TRUE) else NA_real_,
    se_sim = if (sim) sd(s$t, na.rm = TRUE) / sqrt(sum(!is.na(s$t))) else NA_real_,
    exited = if (sim) mean(s$status == 1) else NA_real_
  )
}))
MC <- CJ(theta = seq(2.2505e5, 2.36e5, length.out = 40), sigma = c(10, 50))
MC[, mfpt := mapply(function(t, s) mfpt(t, s, 8000)$T_from_y1, theta, sigma)]
fwrite(E1t, file.path(RES, "M1_escape_time_formula_vs_simulation.csv"))
print(E1t)

# (2) detection probability vs immune level for several sigma (eps = 0.1)
Pith <- function(th, eps) {
  if (th < th1) {
    exp(
      -eps * integrate(function(y) th / (phi(y) - th), 0, yd, rel.tol = 1e-9)$value
    )
  } else {
    0
  }
}
Q <- CJ(theta = seq(0.2e5, 2.7e5, length.out = 51), sigma = c(1, 10, 50))
Q[, q := mapply(qesc, theta, sigma, MoreArgs = list(eps = 0.1))]
Q0 <- data.table(theta = unique(Q$theta))
Q0[, q := sapply(theta, Pith, eps = 0.1)]
fwrite(Q, file.path(RES, "M2_detection_probability.csv"))

# (2b) fitted vs upwind fluxes under grid refinement (sigma = 10)
QF <- CJ(theta = c(1.0e5, 2.4e5), flux = c("sg", "upwind"), J = c(1200L, 4800L, 19200L))
QF[, q := mapply(
  function(t, f, j) resolv(t, sg0, 0.1, 0, J = j, ymax = yd, absorb = TRUE, flux = f)$out,
  theta,
  flux,
  J
)]
QF[, rel_change_from_J1200 := q / q[J == 1200L] - 1, by = .(theta, flux)]
fwrite(QF, file.path(RES, "M2b_detection_probability_flux_refinement.csv"))
print(QF)

# (3) detection-age law H(t): scheme vs simulation
Hlaw <- function(th, sg, eps, tmax = 14, J = 1200) {
  O <- ops(J, yd, sg, TRUE)
  dy <- O$dy
  dt <- 0.9 / (2 * b * L / dy + eps * b * th / (h + 1))
  nst <- ceiling(tmax / dt)
  dt <- tmax / nst
  M <- Diagonal(J) - dt * O$LamD
  ch <- Cholesky(forceSymmetric(M))
  u <- c(1 / dy, rep(0, J - 1))
  d <- eps * mfun(O$yc, th)
  Hc <- numeric(nst + 1)
  out <- 0
  Gout <- max(G(yd, th), 0)
  kd <- 2 * Dc(yd, sg) / dy
  for (n in seq_len(nst)) {
    Fl <- advflux(O, u, th, 0)
    rhs <- u - dt / dy * (Fl[-1] - Fl[-(J + 1)]) - dt * d * u
    un <- as.numeric(solve(ch, rhs))
    out <- out + dt * (Fl[J + 1] + kd * un[J])
    u <- un
    Hc[n + 1] <- out
  }
  approxfun(seq(0, tmax, length.out = nst + 1), Hc, rule = 2)
}
thH <- 1.0e5
HH <- lapply(c(1, 10, 50), function(s) Hlaw(thH, s, 0.1))
names(HH) <- c("1", "10", "50")
sH <- sde_exit(thH, sg0, 40000, 0, yd, tmax = 14, dt = 2.5e-4, eps = 0.1, seed = 7)
ta <- c(2, 3, 3.5, 4, 5, 6, 8, 12)
V3 <- data.table(
  age = ta,
  H_scheme = HH[["10"]](ta),
  H_sim = sapply(ta, function(a) mean(sH$status == 1 & sH$t <= a))
)
V3[, abs_err := abs(H_scheme - H_sim)]
fwrite(V3, file.path(RES, "M3_detection_age_law.csv"))
print(V3)
# time from 10% to 90% of H
HW <- rbindlist(lapply(names(HH), function(s) {
  f <- HH[[s]]
  m <- f(14)
  t10 <- uniroot(function(a) f(a) - 0.1 * m, c(0, 14), tol = 1e-8)$root
  t90 <- uniroot(function(a) f(a) - 0.9 * m, c(0, 14), tol = 1e-8)$root
  data.table(sigma = as.numeric(s), H_final = m, t10 = t10, t90 = t90, width_10_90 = t90 - t10)
}))
fwrite(HW, file.path(RES, "M3b_detection_age_spread.csv"))
print(HW)
cat(
  sprintf(
    "detection probability: resolvent %.5f, time-dependent scheme %.5f, simulation %.5f (se %.5f); deterministic limit %.5f\n",
    qesc(thH, sg0, 0.1),
    HH[["10"]](14),
    mean(sH$status == 1),
    sqrt(mean(sH$status == 1) * mean(sH$status != 1) / 40000),
    Pith(thH, 0.1)
  )
)

# (4) relapse-free survival at constant immune level, sigma = 0 vs sigma > 0
Tth <- function(th) {
  integrate(
    function(y) (h + exp(y)) / (phi(y) - th),
    0,
    yd,
    rel.tol = 1e-10
  )$value
}
S_det <- function(tt, th, eps, b0) {
  kth <- exp(Tth(th))
  tau <- log(kth) / b
  Z <- E1_exact(cP) - E1_exact(cP * kth)
  exp(
    -Pith(th, eps) * b0 / b * Z * ifelse(
      tt >= tau,
      1,
      (E1_exact(cP * kth * exp(-b * pmin(tt, tau))) - E1_exact(cP * kth)) / Z
    )
  )
}
S_H <- function(tt, Hf, b0, nw = 4000) {
  w <- (seq_len(nw) - 0.5) / nw * td
  lam <- beta(yp(-w), b0)
  sapply(tt, function(t) exp(-sum(lam * (Hf(t + w) - Hf(w))) * td / nw))
}
tf <- seq(0.1, 8, by = 0.1)
b04 <- 4 * beta0_real
SS <- rbind(
  data.table(t = tf, S = S_det(tf, thH, 0.1, b04), sigma = "0 (closed form)"),
  rbindlist(lapply(names(HH), function(s) data.table(t = tf, S = S_H(tf, HH[[s]], b04), sigma = s)))
)
RD <- SS[
  sigma != "0 (closed form)",
  .(max_abs_diff = max(abs(S - SS[sigma == "0 (closed form)"]$S)), cure = S[.N]),
  by = sigma
]
RD <- rbind(data.table(sigma = "0", max_abs_diff = 0, cure = S_det(8, thH, 0.1, b04)), RD)
fwrite(RD, file.path(RES, "M4_deterministic_reduction_error.csv"))
print(RD)

# (5) convergence to exp(-Phi), positivity, mass
th_s <- 2.4e5
ysm <- 6.5
conv <- rbindlist(lapply(c(100, 200, 400, 800, 1600), function(J) {
  O <- ops(J, ysm, sg0)
  dy <- O$dy
  us <- exp(-Phi(O$yc, th_s, sg0))
  us <- us / (sum(us) * dy)
  dt <- 0.9 / (2 * b * L / dy)
  nst <- ceiling(10 / dt)
  dt <- 10 / nst
  ch <- Cholesky(forceSymmetric(Diagonal(J) - dt * O$LamD))
  u <- us
  mn <- Inf # minimum of u over all steps
  for (n in seq_len(nst)) {
    Fl <- advflux(O, u, th_s, 0)
    u <- as.numeric(solve(ch, u - dt / dy * (Fl[-1] - Fl[-(J + 1)])))
    mn <- min(mn, min(u))
  }
  data.table(
    J = J,
    dy = dy,
    L1 = sum(abs(u - us)) * dy,
    min_u = mn,
    mass_error = abs(sum(u) * dy - 1)
  )
}))
conv[, order := c(NA, log2(L1[-.N] / L1[-1]))]
fwrite(conv, file.path(RES, "M5_scheme_convergence.csv"))
print(conv)

# (6) coupled system, dormancy scenario, with and without noise
PD <- list(
  beta0 = beta0_real,
  eps = 0.1,
  th0 = 2.0e5,
  thmax = 2.7e5,
  mu = 1,
  eta = 1e5,
  th_init = 2.0e5,
  sg = sg0
)
r1 <- fv2(1600, -td, 8, PD, snaps = c(-1, 0, 0.5, 1, 2, 3, 4))
rh <- fv2(800, -td, 8, PD, snaps = seq(-4, 8, by = 0.05))
r1b <- fv2(1600, -td, 8, PD, feedback = FALSE)
cat(
  sprintf(
    "coupled run (sigma = %g): min u %.2e; relative mass defect %.2e; theta in [%.4g, %.4g]\n",
    sg0,
    r1$minu,
    r1$defect,
    r1$th_range[1],
    r1$th_range[2]
  )
)
k4 <- r1$tr$t <= 4
rhoD <- PD$mu * (1 - PD$th0 / PD$thmax)
DEC <- data.table(
  sup_diff = max(abs(r1$tr$theta[k4] - r1b$tr$theta[k4])),
  min_diff = min(r1$tr$theta[k4] - r1b$tr$theta[k4]),
  bound = rhoD * PD$thmax * max(r1$tr$Wm[k4]) / (PD$eta * (PD$mu - rhoD))
)
fwrite(DEC, file.path(RES, "M6_decoupling_error.csv"))
print(DEC)

# (7) linear stability: R0, r* and the boundary R0 = 1 in the (theta0, sigma) plane
b05 <- 5
u0s <- function(y) 1e-6 * exp(-(y - 1)^2 / (2 * 0.3^2))
ST <- rbindlist(lapply(list(c(1.0e5, 10), c(1.5e5, 10), c(2.4e5, 10), c(2.6e5, 10), c(2.4e5, 1)), function(v) {
  R0 <- chi(0, v[1], v[2], 0.1, b05)
  rs <- if (R0 > 1) {
    uniroot(
      function(r) chi(r, v[1], v[2], 0.1, b05) - 1,
      c(1e-6, b05),
      tol = 1e-10
    )$root
  } else {
    NA_real_
  }
  P <- list(
    beta0 = b05,
    eps = 0.1,
    th0 = v[1],
    thmax = 2.7e5,
    mu = 1,
    eta = 1e7,
    th_init = v[1],
    sg = v[2]
  )
  rn <- NA_real_
  if (R0 > 1) {
    r <- fv2(1600, 0, 60, P, u0 = u0s, primary = FALSE, feedback = FALSE)
    k <- r$tr$t > 36 & r$tr$B > 0
    rn <- unname(coef(lm(log(r$tr$B[k]) ~ r$tr$t[k]))[2])
  }
  data.table(
    theta0 = v[1],
    sigma = v[2],
    R0 = R0,
    r_star = rs,
    r_numerical = rn,
    q_detect = qesc(v[1], v[2], 0.1)
  )
}))
fwrite(ST, file.path(RES, "M7_linear_stability.csv"))
print(ST)
RM <- CJ(
  theta0 = seq(2.15e5, 2.36e5, length.out = 43),
  sigma = exp(seq(log(0.5), log(60), length.out = 25))
)
RM[, R0 := mapply(function(t, s) chi(0, t, s, 0.1, beta0_real), theta0, sigma)]
fwrite(RM, file.path(RES, "M8_R0_map.csv"))
saveRDS(list(
  MC = MC, HHt = rbindlist(
    lapply(
      names(HH),
      function(s) {
        data.table(
          age = seq(0, 10, by = 0.02),
          H = HH[[s]](seq(0, 10, by = 0.02)),
          sigma = s
        )
      }
    )
  ), sHsim = data.table(age = seq(0, 10, by = 0.25))[, H := sapply(
    age,
    function(a) mean(sH$status == 1 & sH$t <= a)
  )], E1t = E1t, Q = Q, Q0 = Q0, QF = QF, V3 = V3, HW = HW, SS = SS, RD = RD, conv = conv, r1 = r1, rh = rh$snaps, DEC = DEC, ST = ST, RM = RM, th1 = th1, th2 = th2, ym = ym, b = b, td = td, yd = yd, L = L, h = h, sg0 = sg0, PD = PD,
  pot = rbindlist(lapply(c(2.26e5, 2.35e5, 2.5e5), function(t) {
    z <- seq(0, 9.5, length.out = 300)
    data.table(y = z, Phi = Phi(z, t, sg0), theta = t)
  }))
), file.path(RES, "second_order_runs.rds"))
