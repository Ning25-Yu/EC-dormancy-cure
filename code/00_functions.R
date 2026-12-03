# Shared functions: constants, the reduced cure model (DG-PT), comparison models, plotting helpers

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(numDeriv)
})
.args <- commandArgs(FALSE)
.f <- sub("--file=", "", .args[grep("--file=", .args)])
HERE <- if (length(.f)) dirname(normalizePath(.f)) else getwd()
ROOT <- dirname(HERE)

# folders (names set in paths.R)
source(file.path(HERE, "paths.R"))
RAW <- file.path(ROOT, DIR_DATA, "raw")
DER <- file.path(ROOT, DIR_DATA, "derived")
RES <- file.path(ROOT, DIR_RESULTS)
FIG <- file.path(ROOT, DIR_FIGURES)
for (.d in c(DER, RES, FIG)) dir.create(.d, showWarnings = FALSE, recursive = TRUE)

# biological constants (Nicolo et al. 2020; Bigarre et al. 2023)
K_CELLS <- 1e12 # Gompertz carrying capacity
V_DET <- (4 / 3) * pi * 2.5^3 * 1e6 # 5 mm lesion, 1 mm^3 = 1e6 cells
LK <- log(K_CELLS)
K0 <- LK / (LK - log(V_DET)) # exp(b * tau_vis) = K0 for every growth rate
C_VIS <- LK * log(K0) # tau_vis = C_VIS / alpha (days)
D_PRIM <- 3.5 # primary-tumour diameter at surgery (cm)
c_from_diam <- function(d_cm) LK - log((4 / 3) * pi * (10 * d_cm / 2)^3 * 1e6) # c = ln(K / V_diag)
GAMMA_DISS <- 2 / 3 # seeding proportional to V^(2/3) (Iwata et al. 2000)
# seeding-profile constant c = gamma * ln(K / V_diag)
C_PRIM <- GAMMA_DISS * c_from_diam(D_PRIM)
tau_years <- function(alpha) C_VIS / alpha / 365.25
GENES <- c("z_KLRB1", "z_IRF5", "z_STAT6", "z_TSC22D3")
CLIN <- c("stage34", "g3")

# exponential integral E1, tabulated once
E1_exact <- function(x) {
  out <- numeric(length(x))
  s <- x <= 1
  if (any(s)) {
    xs <- x[s]
    r <- -0.5772156649015329 - log(xs)
    term <- rep(1, length(xs))
    for (k in 1:40) {
      term <- -term * xs / k
      r <- r - term / k
    }
    out[s] <- r
  }
  if (any(!s)) {
    xl <- x[!s]
    b <- xl + 1
    cc <- rep(1e300, length(xl))
    d <- 1 / b
    h <- d
    for (i in 1:80) {
      an <- -i * i
      b <- b + 2
      d <- 1 / (an * d + b)
      cc <- b + an / cc
      h <- h * cc * d
    }
    out[!s] <- h * exp(-xl)
  }
  out
}
.lx <- seq(log(1e-8), log(700), length.out = 6000)
.E1s <- splinefun(.lx, log(E1_exact(exp(.lx))), method = "natural")
E1 <- function(x) exp(.E1s(log(pmin(pmax(x, 1e-8), 700))))

# latency of one occult focus (years after surgery)
# seeding intensity at age u: V_p(t_diag - u) = K exp(-c e^{bu})
lat <- function(t, alpha_day, cc = C_PRIM) {
  b <- alpha_day * 365.25 / LK
  tau <- log(K0) / b
  Z <- E1(cc) - E1(cc * K0)
  tt <- pmin(t, tau)
  list(
    F = ifelse(t >= tau, 1, (E1(cc * K0 * exp(-b * tt)) - E1(cc * K0)) / Z),
    f = ifelse(t >= tau, 0, b * exp(-cc * K0 * exp(-b * tt)) / Z)
  )
}
.gh <- function(n) {
  i <- 1:(n - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- sqrt(i / 2)
  J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values * sqrt(2), w = e$vectors[1, ]^2)
}
.nq <- 201
# equal-probability nodes (population latency curve)
GH <- list(x = qnorm((seq_len(.nq) - 0.5) / .nq), w = rep(1 / .nq, .nq))

# integration over the random effect eta ~ N(0,1). For eta > eta* every lesion is
# already visible (F = 1, f = 0). The remaining part is integrated by Gauss-Legendre
# quadrature on (-8, min(eta*, 8)).
.gl <- function(n) {
  i <- 1:(n - 1)
  J <- matrix(0, n, n)
  bb <- i / sqrt(4 * i^2 - 1)
  J[cbind(i, i + 1)] <- bb
  J[cbind(i + 1, i)] <- bb
  e <- eigen(J, symmetric = TRUE)
  list(x = rev(e$values), w = rev(2 * e$vectors[1, ]^2))
}
GL <- .gl(48)
.ETA_LO <- -8
eta_int <- function(t, Lam, alpha, omega, event = NULL, cc = C_PRIM) {
  n <- max(length(t), length(Lam), length(alpha))
  t <- rep_len(t, n)
  Lam <- rep_len(Lam, n)
  alpha <- rep_len(alpha, n)
  es <- log(tau_years(alpha) / pmax(t, 1e-12)) / omega
  up <- pmin(pmax(es, .ETA_LO), 8)
  h <- (up - .ETA_LO) / 2
  out <- numeric(n)
  for (k in seq_along(GL$x)) {
    eta <- .ETA_LO + h * (GL$x[k] + 1)
    g <- lat(t, alpha * exp(omega * eta), cc)
    out <- out +
      GL$w[k] * h * dnorm(eta) * (
        if (is.null(event)) exp(-Lam * g$F) else ifelse(event == 1, Lam * g$f, 1) * exp(-Lam * g$F)
      )
  }
  # eta > eta*: survival exp(-Lambda), density 0
  tail_p <- pnorm(up, lower.tail = FALSE)
  out +
    (if (is.null(event)) exp(-Lam) * tail_p else ifelse(event == 1, 0, exp(-Lam) * tail_p)) +
    (if (is.null(event)) pnorm(.ETA_LO) else ifelse(event == 1, 0, pnorm(.ETA_LO)))
}

# model: N ~ Poisson(Lambda_i) occult foci, growth rate alpha_i * exp(omega * eta)
# log Lambda_i = l0 + XL beta_L, log alpha_i = a0 + XA beta_A
unpack <- function(par, XL, XA) {
  pL <- ncol(XL)
  pA <- ncol(XA)
  list(
    l0 = par[1],
    bL = par[1 + seq_len(pL)],
    a0 = par[2 + pL],
    bA = par[2 + pL + seq_len(pA)],
    omega = exp(par[3 + pL + pA]),
    cc = C_PRIM
  )
}
indiv <- function(par, XL, XA) {
  p <- unpack(par, XL, XA)
  Lam <- exp(p$l0 + drop(XL %*% p$bL))
  alpha <- exp(p$a0 + drop(XA %*% p$bA))
  list(
    Lambda = Lam,
    alpha = alpha,
    omega = p$omega,
    cc = p$cc,
    cure = exp(-Lam),
    tau = tau_years(alpha)
  )
}
surv_dgpt <- function(t, Lam, alpha, omega, cc = C_PRIM) eta_int(t, Lam, alpha, omega, NULL, cc)
nll_dgpt <- function(par, time, event, XL, XA) {
  q <- indiv(par, XL, XA)
  L <- eta_int(time, q$Lambda, q$alpha, q$omega, event, q$cc)
  v <- -sum(log(L + 1e-300))
  if (!is.finite(v)) 1e10 else v
}
mm <- function(d, vars) if (length(vars)) as.matrix(d[, vars, with = FALSE]) else matrix(0, nrow(d), 0)
fit_dgpt <- function(d, varsL = character(0), varsA = character(0), start = NULL, hess = TRUE) {
  XL <- mm(d, varsL)
  XA <- mm(d, varsA)
  np <- 3 + ncol(XL) + ncol(XA)
  inits <- if (!is.null(start)) {
    list(start)
  } else {
    lapply(
      list(c(-1.4, log(0.025), log(0.8)), c(-1.0, log(0.04), log(0.5))),
      function(s) c(s[1], rep(0, ncol(XL)), s[2], rep(0, ncol(XA)), s[3])
    )
  }
  best <- NULL
  f <- function(p) nll_dgpt(p, d$time, d$event, XL, XA)
  for (s in inits) {
    o <- try(
      {
        o1 <- optim(
          s,
          f,
          method = "Nelder-Mead",
          control = list(maxit = if (is.null(start)) 1500 else 400, reltol = 1e-9)
        )
        o2 <- try(
          optim(o1$par, f, method = "BFGS", control = list(maxit = 200, reltol = 1e-10)),
          silent = TRUE
        )
        if (!inherits(o2, "try-error") && o2$value <= o1$value) o2 else o1
      },
      silent = TRUE
    )
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  # restart until the likelihood stops improving (Nelder-Mead can stall on the alpha-omega ridge)
  for (it in seq_len(if (is.null(start)) 10 else 4)) {
    o1 <- optim(best$par, f, method = "Nelder-Mead", control = list(maxit = 600, reltol = 1e-10))
    o2 <- try(
      optim(o1$par, f, method = "BFGS", control = list(maxit = 200, reltol = 1e-10)),
      silent = TRUE
    )
    o <- if (!inherits(o2, "try-error") && o2$value <= o1$value) o2 else o1
    gain <- best$value - o$value
    if (gain > 0) best <- o
    if (gain < 1e-4) break
  }
  names(best$par) <- c(
    "log_Lambda0",
    if (length(varsL)) paste0("L:", varsL),
    "log_alpha0",
    if (length(varsA)) paste0("A:", varsA),
    "log_omega"
  )
  out <- list(
    par = best$par,
    nll = best$value,
    np = np,
    aic = 2 * best$value + 2 * np,
    bic = 2 * best$value + log(sum(d$event)) * np,
    varsL = varsL,
    varsA = varsA
  )
  if (hess) {
    H <- try(
      hessian(nll_dgpt, best$par, time = d$time, event = d$event, XL = XL, XA = XA),
      silent = TRUE
    )
    V <- if (inherits(H, "try-error")) NULL else try(solve(H), silent = TRUE)
    out$se <- if (is.null(V) || inherits(V, "try-error")) rep(NA_real_, np) else sqrt(pmax(diag(V), 0))
    out$vcov <- V
  }
  out
}
predict_dgpt <- function(fit, d) indiv(fit$par, mm(d, fit$varsL), mm(d, fit$varsA))
surv_matrix <- function(fit, d, times) {
  q <- predict_dgpt(fit, d)
  sapply(times, function(t) surv_dgpt(rep(t, nrow(d)), q$Lambda, q$alpha, q$omega, q$cc))
}

# clinical quantities
# P(cured | relapse-free at t)
cond_cure <- function(
  t,
  Lam,
  alpha,
  omega,
  cc = C_PRIM
) {
  exp(-Lam) / surv_dgpt(t, Lam, alpha, omega, cc)
}
time_to_cure <- function(Lam, alpha, omega, eps = 0.05, cc = C_PRIM) {
  sapply(seq_along(Lam), function(i) {
    a <- if (length(alpha) > 1) alpha[i] else alpha
    if (exp(-Lam[i]) >= 1 - eps) {
      return(0)
    }
    g <- function(t) cond_cure(t, Lam[i], a, omega, cc) - (1 - eps)
    if (g(60) < 0) {
      return(NA_real_)
    }
    uniroot(g, c(1e-4, 60))$root
  })
}

# comparison models
fit_ptm <- function(d, vars, fam) {
  X <- mm(d, vars)
  p <- ncol(X) # promotion-time models with Weibull, log-normal or gamma latency
  nll <- function(par) {
    Lam <- exp(par[1] + drop(X %*% par[1 + seq_len(p)]))
    t <- d$time
    a <- par[2 + p]
    s <- exp(par[3 + p])
    Fv <- switch(fam,
      weibull = pweibull(t, s, exp(a)),
      lnorm = plnorm(t, a, s),
      gamma = pgamma(t, s, scale = exp(a))
    )
    fv <- switch(fam,
      weibull = dweibull(t, s, exp(a)),
      lnorm = dlnorm(t, a, s),
      gamma = dgamma(t, s, scale = exp(a))
    )
    v <- -sum(d$event * (log(Lam) + log(fv)) - Lam * Fv)
    if (!is.finite(v)) 1e10 else v
  }
  o <- optim(c(-1, rep(0, p), 0.5, 0), nll, method = "BFGS", control = list(maxit = 2000))
  list(
    par = o$par,
    nll = o$value,
    np = 3 + p,
    aic = 2 * o$value + 2 * (3 + p),
    fam = fam,
    cure0 = exp(-exp(o$par[1]))
  )
}
nll_mix <- function(par, time, event, X) {
  p <- ncol(X)
  pi <- plogis(par[1] + drop(X %*% par[1 + seq_len(p)]))
  k <- exp(par[2 + p])
  b <- exp(par[3 + p])
  Su <- pweibull(time, k, b, lower.tail = FALSE)
  fu <- dweibull(time, k, b)
  -sum(event * log((1 - pi) * fu + 1e-300) + (1 - event) * log(pi + (1 - pi) * Su))
}
fit_mix <- function(d, vars) {
  X <- mm(d, vars)
  p <- ncol(X)
  o <- optim(
    c(0.8, rep(0, p), 0.3, 0.6),
    nll_mix,
    time = d$time,
    event = d$event,
    X = X,
    method = "BFGS",
    control = list(maxit = 2000)
  )
  list(par = o$par, nll = o$value, np = 3 + p, aic = 2 * o$value + 2 * (3 + p), vars = vars)
}
surv_mix <- function(fit, d, times) {
  X <- mm(d, fit$vars)
  p <- ncol(X)
  par <- fit$par
  pi <- plogis(par[1] + drop(X %*% par[1 + seq_len(p)]))
  sapply(
    times,
    function(t) pi + (1 - pi) * pweibull(t, exp(par[2 + p]), exp(par[3 + p]), lower.tail = FALSE)
  )
}
cindex <- function(time, event, risk) {
  unname(
    concordance(Surv(time, event) ~ risk, reverse = TRUE)$concordance
  )
}
load_data <- function() {
  list(
    tcga = fread(file.path(DER, "tcga_model_data.csv")),
    cptac = fread(file.path(DER, "cptac_model_data.csv"))
  )
}

# font sizes (pt)
FONT_PT <- list(axis_text = 8.5, axis_title = 9.5, legend_text = 8.5, legend_title = 9, strip = 9)

# panel sizes (cm): text width 13.86, full page width 18.47
LINE_CM <- c(text = 13.860, full = 18.470)
PANEL_LAYOUT <- list(
  FigN1_growth_law_bifurcation = list(line = "full", n = 3, h = 5.4),
  FigM1_potential_escape = list(line = "text", n = 2, h = 5.8),
  FigM2_space_time_density = list(line = "full", n = 3, h = 5.4),
  FigM3_scheme_detection_survival = list(line = "text", n = 2, h = 5.8),
  FigM4_stability_map = list(line = "full", n = 2, h = 5.8),
  Fig1_base_model_and_latency = list(line = "text", n = 2, h = 5.8),
  Fig3_strata_development_external = list(line = "text", n = 2, h = 5.8),
  Fig5_conditional_cure_and_time_to_cure = list(line = "text", n = 2, h = 5.8, align = "v"),
  Fig0_signature_context = list(line = "text", rows = list(1:2, 3), h = c(5.8, 5.2), align = "v")
)
# single-panel figures (cm)
SINGLE_LAYOUT <- list(Fig2_covariate_roles = c(w = 9, h = 5.4))
panel_size_cm <- function(name, n = PANEL_LAYOUT[[name]]$n, h = PANEL_LAYOUT[[name]]$h) {
  L <- PANEL_LAYOUT[[name]]
  # page size rounded to whole points
  bp <- function(cm) cm / 2.54 * 72
  h_bp <- round(bp(h))
  w_bp <- floor(bp(LINE_CM[[L$line]]) / n * h_bp / bp(h))
  c(w = w_bp / 72 * 2.54, h = h_bp / 72 * 2.54)
}
# whole figure
save_figure <- function(p, name, w_in, h_in) {
  if (!is.null(PANEL_LAYOUT[[name]])) {
    L <- PANEL_LAYOUT[[name]]
    np <- length(flat_panels(p))
    w <- LINE_CM[[L$line]] / 2.54
    h_in <- if (is.null(L$rows)) ceiling(np / L$n) * L$h / 2.54 else sum(L$h) / 2.54
    w_in <- w
  } else if (!is.null(SINGLE_LAYOUT[[name]])) {
    w_in <- SINGLE_LAYOUT[[name]][["w"]] / 2.54
    h_in <- SINGLE_LAYOUT[[name]][["h"]] / 2.54
  }
  ggplot2::ggsave(
    file.path(FIG, paste0(name, ".pdf")),
    p,
    width = w_in,
    height = h_in,
    device = grDevices::cairo_pdf
  )
  ggplot2::ggsave(file.path(FIG, paste0(name, ".png")), p, width = w_in, height = h_in, dpi = 300)
}

# common theme for all figures
fin <- function(p, legend = "bottom", top = TRUE) {
  tm <- ggplot2::theme(
    legend.position = legend,
    legend.box = "vertical",
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.spacing.y = grid::unit(1, "pt"),
    legend.background = ggplot2::element_blank(),
    text = ggplot2::element_text(family = "serif"),
    panel.border = ggplot2::element_rect(
      colour = "black",
      fill = NA,
      linewidth = .6
    ), plot.title = ggplot2::element_blank(), plot.tag = ggplot2::element_text(size = 11),
    axis.text = ggplot2::element_text(colour = "black", size = FONT_PT$axis_text),
    axis.title = ggplot2::element_text(size = FONT_PT$axis_title),
    legend.text = ggplot2::element_text(size = FONT_PT$legend_text),
    legend.title = ggplot2::element_text(size = FONT_PT$legend_title),
    strip.text = ggplot2::element_text(size = FONT_PT$strip)
  )
  if (inherits(p, "patchwork")) {
    for (i in seq_len(length(p))) p[[i]] <- fin(p[[i]], legend, top = FALSE)
    if (top) {
      p <- p +
        patchwork::plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
    }
    p
  } else {
    p + ggplot2::labs(title = NULL) + tm
  }
}

# save each panel of a multi-panel figure separately (<name>_a, <name>_b, ...)
flat_panels <- function(p) {
  if (inherits(p, "patchwork")) {
    unlist(
      lapply(seq_len(length(p)), function(i) flat_panels(p[[i]])),
      recursive = FALSE
    )
  } else {
    list(p)
  }
}
save_panels <- function(p, name, pw = 3.5, ph = 3.5, wide = integer(0), pw_wide = pw * 1.3) {
  P <- flat_panels(p)
  if (length(P) < 2) {
    return(invisible(NULL))
  }
  if (!is.null(PANEL_LAYOUT[[name]])) {
    # align the panels so that their plotting regions have the same size
    L <- PANEL_LAYOUT[[name]]
    # rows: panels printed side by side
    rows <- if (is.null(L$rows)) list(seq_along(P)) else L$rows
    hs <- rep_len(L$h, length(rows))
    SZ <- vector("list", length(P))
    for (r in seq_along(rows)) {
      ix <- rows[[r]]
      n_r <- if (is.null(L$rows)) L$n else length(ix)
      for (i in ix) SZ[[i]] <- panel_size_cm(name, n = n_r, h = hs[r])
      if (length(ix) < 2) next
      if (identical(L$align, "v")) {
        mx <- do.call(patchwork::get_max_dim, P[ix])
        P[ix] <- lapply(P[ix], function(q) {
          d <- patchwork::get_dim(q)
          d$t <- mx$t
          d$b <- mx$b
          patchwork::set_dim(q, d)
        })
      } else {
        P[ix] <- patchwork::align_patches(plotlist = P[ix])
      }
    }
    for (i in seq_along(P)) {
      sz <- SZ[[i]]
      f <- file.path(FIG, paste0(name, "_", letters[i]))
      ggplot2::ggsave(
        paste0(f, ".pdf"),
        P[[i]],
        width = sz[["w"]],
        height = sz[["h"]],
        units = "cm",
        device = grDevices::cairo_pdf
      )
      ggplot2::ggsave(
        paste0(f, ".png"),
        P[[i]],
        width = sz[["w"]],
        height = sz[["h"]],
        units = "cm",
        dpi = 300
      )
    }
    return(invisible(NULL))
  }
  for (i in seq_along(P)) {
    w <- if (i %in% wide) pw_wide else pw
    f <- file.path(FIG, paste0(name, "_", letters[i]))
    ggplot2::ggsave(
      paste0(f, ".pdf"),
      P[[i]],
      width = w,
      height = ph,
      device = grDevices::cairo_pdf
    )
    ggplot2::ggsave(paste0(f, ".png"), P[[i]], width = w, height = ph, dpi = 300)
  }
}
