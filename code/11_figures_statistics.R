# Figures of the statistical analysis
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
th <- theme_bw(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    legend.key.size = unit(0.35, "cm"),
    plot.title = element_text(size = 9, face = "bold")
  )
g2 <- guides(
  colour = guide_legend(nrow = 2, title = NULL),
  linetype = guide_legend(nrow = 2, title = NULL)
)
sv <- function(p, name, w, h, mods = list()) {
  w <- .82 * w
  h <- .82 * h
  P <- lapply(flat_panels(fin(p)), function(q) q + g2)
  # per-panel changes
  for (i in seq_along(mods)) if (!is.null(mods[[i]])) P[[i]] <- P[[i]] + mods[[i]]
  if (length(P) > 1) {
    n <- if (is.null(PANEL_LAYOUT[[name]])) length(P) else PANEL_LAYOUT[[name]]$n
    p <- wrap_plots(P, ncol = n) +
      plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
  } else {
    p <- P[[1]]
  }
  h <- h + .45
  save_figure(p, name, w, h)
  save_panels(p, name, 3.9, 3.6)
}
# legend inside the panel at (x, y)
inside <- function(x, y, just = c(x, y)) {
  list(
    theme(
      legend.position = "inside",
      legend.position.inside = c(x, y),
      legend.justification = just,
      legend.background = element_rect(fill = scales::alpha("white", .85), colour = NA),
      legend.key.size = unit(.38, "cm"),
      legend.margin = margin(2, 3, 2, 3)
    ),
    guides(
      colour = guide_legend(ncol = 1),
      linetype = guide_legend(ncol = 1),
      fill = guide_legend(ncol = 1)
    )
  )
}
no_legend <- theme(legend.position = "none")
D <- load_data()
A <- D$tcga
B <- D$cptac
M <- readRDS(file.path(RES, "fits_main.rds"))
SM <- readRDS(file.path(RES, "fit_score_model.rds"))
fit <- SM$fit
kmdf <- function(d, by = NULL) {
  f <- if (is.null(by)) {
    survfit(Surv(time, event) ~ 1, d)
  } else {
    survfit(
      as.formula(paste("Surv(time, event) ~", by)),
      d
    )
  }
  data.table(
    t = f$time,
    S = f$surv,
    lo = f$lower,
    hi = f$upper,
    g = if (is.null(by)) "all" else sub(".*=", "", rep(names(f$strata), f$strata))
  )
}
tg <- seq(0.02, 10, length.out = 200)

# Fig 1: base model fit and latency
b <- M$base
qb <- predict_dgpt(b, A[1])
emp <- lapply(c(weibull = "weibull", lnorm = "lnorm"), function(f) fit_ptm(A, character(0), f))
Sptm <- function(e, t) {
  Fv <- if (e$fam == "weibull") {
    pweibull(
      t,
      exp(e$par[3]),
      exp(e$par[2])
    )
  } else {
    plnorm(t, e$par[2], exp(e$par[3]))
  }
  exp(-exp(e$par[1]) * Fv)
}
cur <- rbind(
  data.table(
    t = tg,
    S = surv_dgpt(tg, qb$Lambda, qb$alpha, qb$omega),
    model = "DG-PT (mechanistic latency)"
  ),
  data.table(t = tg, S = Sptm(emp$weibull, tg), model = "Promotion-time, Weibull"),
  data.table(t = tg, S = Sptm(emp$lnorm, tg), model = "Promotion-time, log-normal")
)
k <- kmdf(A)
p1 <- ggplot() +
  geom_ribbon(data = k, aes(t, ymin = lo, ymax = hi), fill = "grey80", alpha = .6) +
  geom_step(data = k, aes(t, S), colour = "black") +
  geom_line(data = cur, aes(t, S, colour = model, linetype = model), linewidth = .7) +
  geom_hline(yintercept = qb$cure, linetype = 3) +
  annotate(
    "text",
    x = 9.9,
    y = qb$cure - .03,
    hjust = 1,
    vjust = 1,
    size = 3,
    family = "serif",
    label = sprintf("estimated cure fraction %.2f", qb$cure)
  ) +
  coord_cartesian(xlim = c(0, 10), ylim = c(0, 1)) +
  labs(
    x = "Follow-up time (years)",
    y = "Progression-free probability",
    colour = NULL,
    linetype = NULL,
    title = "a  Base model, TCGA-UCEC (n = 502)"
  ) +
  th +
  theme(legend.position = c(.35, .2))
Fpop <- function(t) {
  sapply(
    t,
    function(x) sum(GH$w * sapply(GH$x, function(z) lat(x, qb$alpha * exp(qb$omega * z))$F))
  )
}
ld <- rbind(
  data.table(t = tg, F = Fpop(tg), model = "DG-PT (mechanistic latency)"),
  data.table(
    t = tg,
    F = pweibull(tg, exp(emp$weibull$par[3]), exp(emp$weibull$par[2])),
    model = "Promotion-time, Weibull"
  ),
  data.table(
    t = tg,
    F = plnorm(tg, emp$lnorm$par[2], exp(emp$lnorm$par[3])),
    model = "Promotion-time, log-normal"
  )
)
ev <- ecdf(A[event == 1, time])
p2 <- ggplot(ld, aes(t, F, colour = model, linetype = model)) +
  geom_line(linewidth = .7) +
  labs(
    x = "Years after surgery",
    y = "Latency distribution F(t)",
    colour = NULL,
    linetype = NULL,
    title = "b  Latency distribution of an occult focus"
  ) +
  th +
  theme(legend.position = "none")
sv(
  p1 + p2,
  "Fig1_base_model_and_latency",
  9,
  3.8,
  mods = list(inside(.03, .03, c(0, 0)), no_legend)
)

# Fig 2: role analysis
U <- copy(M$U)
U[, lab := sub("z_", "", covariate)]
nice <- c(
  score_z = "Risk score",
  stage34 = "Stage III-IV",
  g3 = "Grade 3",
  serous = "Serous histology",
  age65 = "Age >= 65"
)
U[lab %in% names(nice), lab := nice[lab]]
U2 <- melt(
  U[, .(lab, `Burden` = pmax(LR_L, 0), `Growth rate` = pmax(LR_A, 0))],
  id.vars = "lab"
)
U2[, lab := factor(lab, levels = rev(U$lab))]
p <- ggplot(U2, aes(value, lab, fill = variable)) +
  geom_col(position = position_dodge(.7), width = .65) +
  geom_vline(xintercept = qchisq(.95, 1), linetype = 2) +
  labs(
    x = "Likelihood-ratio statistic",
    y = NULL,
    fill = "Placed on",
    title = "Which mechanistic parameter does each covariate act on?"
  ) +
  th +
  scale_fill_manual(values = c("#0072BD", "#D95319"))
sv(p, "Fig2_covariate_roles", 6, 3.6, mods = list(inside(.97, .04, c(1, 0))))

# Fig 3: strata, development and external cohorts
st <- function(d) paste0(d$group, " risk, stage ", ifelse(d$stage34 == 1, "III-IV", "I-II"))
A[, stratum := st(A)]
B[, stratum := st(B)]
mk <- function(d, ttl, xmax, ylab) {
  q <- predict_dgpt(fit, d)
  k <- kmdf(d, "stratum")
  tt <- seq(0.02, xmax, length.out = 120)
  md <- rbindlist(lapply(unique(d$stratum), function(s) {
    i <- d$stratum == s
    data.table(
      t = tt,
      S = sapply(tt, function(x) mean(surv_dgpt(rep(x, sum(i)), q$Lambda[i], q$alpha[1], q$omega))),
      g = s
    )
  }))
  ggplot() +
    geom_step(data = k, aes(t, S, colour = g), linewidth = .4) +
    geom_line(data = md, aes(t, S, colour = g), linewidth = .9, alpha = .85) +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1)) +
    labs(
      x = "Follow-up time (years)",
      y = ylab,
      colour = NULL,
      title = ttl
    ) +
    th +
    theme(legend.position = c(.3, .2)) +
    scale_colour_manual(values = c("#d7301f", "#7f0000", "#3690c0", "#034e7b"))
}
sv(
  mk(A, "a  TCGA-UCEC (development): steps = Kaplan-Meier, curves = model", 8, "Progression-free probability") +
    mk(B, "b  CPTAC-3 (external validation)", 5, "Recurrence-free probability"),
  "Fig3_strata_development_external",
  9.5,
  4,
  mods = list(inside(.03, .03, c(0, 0)), no_legend)
)

# Fig 4: prediction benchmark
R <- fread(file.path(RES, "T5_prediction_benchmark.csv"))[!is.na(C)]
p <- ggplot(R, aes(model, C, fill = model)) +
  geom_col(width = .7) +
  facet_wrap(~setting) +
  geom_text(aes(label = sprintf("%.3f", C)), vjust = -0.3, size = 2.5) +
  coord_cartesian(ylim = c(0.5, 0.75)) +
  labs(
    x = NULL,
    y = "Concordance index",
    title = "Discrimination of the mechanistic model and comparators"
  ) +
  th +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank()
  )
sv(p, "Fig4_prediction_benchmark", 8, 3.6)

# Fig 5: conditional cure and time to cure
ST <- fread(file.path(RES, "T8_strata_cure_and_time_to_cure.csv"))
q <- predict_dgpt(fit, A)
t5 <- seq(0, 8, by = 0.1)
cc <- rbindlist(
  lapply(
    seq_len(nrow(ST)),
    function(i) {
      data.table(
        t = t5,
        p = c(exp(-ST$Lambda[i]), cond_cure(t5[-1], ST$Lambda[i], q$alpha[1], q$omega)),
        g = ST$stratum[i]
      )
    }
  )
)
# short stratum labels
short <- function(x) sub(" risk, stage ", ", ", x)
# strata from most to least favourable
lev <- c("Low, I-II", "High, I-II", "Low, III-IV", "High, III-IV")
pal <- c("Low, I-II" = "#3690c0", "High, I-II" = "#d7301f", "Low, III-IV" = "#034e7b", "High, III-IV" = "#7f0000")
cc[, g := factor(short(g), levels = lev)]
ST[, stratum := factor(short(stratum), levels = rev(lev))] # coord_flip puts the first level at the bottom
pa <- ggplot(cc, aes(t, p, colour = g)) +
  geom_line(linewidth = .8) +
  geom_hline(yintercept = c(.9, .95), linetype = 3) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Years survived without relapse",
    y = "Probability of being cured",
    colour = "Risk, stage",
    title = "a  Conditional cure probability"
  ) +
  th +
  theme(legend.position = c(.68, .22)) +
  scale_colour_manual(values = pal, breaks = lev)
pb <- ggplot(ST, aes(stratum, ttc90, colour = stratum)) +
  geom_pointrange(aes(ymin = ttc90_lo, ymax = ttc90_hi)) +
  coord_flip() +
  labs(x = NULL, y = "Years to 90% cure probability", title = "b  Time to cure") +
  th +
  theme(legend.position = "none") +
  scale_colour_manual(values = pal)
sv(
  pa + pb,
  "Fig5_conditional_cure_and_time_to_cure",
  9.5,
  3.8,
  mods = list(inside(.97, .03, c(1, 0)), no_legend)
)

# Fig 6: numerical verification
V3 <- fread(file.path(RES, "V3_monte_carlo_vs_formula.csv"))
p <- ggplot(V3) +
  geom_line(aes(t, formula), colour = "#2c7fb8", linewidth = .8) +
  geom_point(aes(t, monte_carlo), size = .8) +
  labs(
    x = "Years after surgery",
    y = "Relapse-free probability",
    title = sprintf(
      "Closed-form survival (line) vs stochastic simulation of the full process (points); max error %.4f",
      max(V3$abs_error)
    )
  ) +
  th
sv(p, "Fig6_simulation_verification", 6.5, 3.4)
cat("figures written\n")
