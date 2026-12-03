# Figures of the mathematical model
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(data.table)
})
R <- readRDS(file.path(RES, "second_order_runs.rds"))
l10 <- log(10)
th1 <- R$th1
th2 <- R$th2
yd <- R$yd
b <- unname(R$b)
L <- unname(R$L)
h <- unname(R$h)
ym <- R$ym
# MATLAB colour order
col <- c("#0072BD", "#D95319", "#EDB120", "#7E2F8E", "#77AC30", "#4DBEEE", "#A2142F")
th <- theme_bw(base_size = 10, base_family = "serif") + theme(
  panel.grid.minor = element_blank(), panel.grid.major = element_line(
    colour = "grey88",
    linewidth = .3
  ), panel.border = element_rect(colour = "black", linewidth = .6),
  plot.title = element_text(
    size = 10,
    face = "plain",
    hjust = 0
  ), legend.key.size = unit(.42, "cm"), legend.background = element_rect(
    fill = scales::alpha("white", .85),
    colour = NA
  ), legend.title = element_text(size = 9), legend.text = element_text(size = 8.5), axis.text = element_text(colour = "black")
)
.PANELS <- list()
# align_with: earlier figure whose panels are aligned with these
sv <- function(nm, p, w, hh, right = integer(0), mods = list(), align_with = NULL) {
  P <- flat_panels(fin(p))
  for (i in right) P[[i]] <- P[[i]] + theme(legend.position = "right")
  # per-panel changes
  for (i in seq_along(mods)) if (!is.null(mods[[i]])) P[[i]] <- P[[i]] + mods[[i]]
  .PANELS[[nm]] <<- P
  n <- if (is.null(PANEL_LAYOUT[[nm]])) length(P) else PANEL_LAYOUT[[nm]]$n
  p <- wrap_plots(P, ncol = n) +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
  save_figure(p, nm, w, hh)
  save_panels(p, nm, 3.5, 3.5, wide = right, pw_wide = 4.5)
  if (!is.null(align_with)) save_joint(.PANELS[c(align_with, nm)])
}
save_joint <- function(L) {
  A <- align_patches(plotlist = unlist(L, recursive = FALSE))
  k <- 0
  for (nm in names(L)) {
    sz <- panel_size_cm(nm)
    for (i in seq_along(L[[nm]])) {
      k <- k + 1
      f <- file.path(FIG, paste0(nm, "_", letters[i]))
      ggsave(paste0(f, ".pdf"), A[[k]], width = sz[["w"]], height = sz[["h"]], units = "cm",
             device = grDevices::cairo_pdf)
      ggsave(paste0(f, ".png"), A[[k]], width = sz[["w"]], height = sz[["h"]], units = "cm", dpi = 300)
    }
  }
}
# legend inside the panel at (x, y)
inside <- function(x, y, just = c(x, y)) {
  theme(
    legend.position = "inside",
    legend.position.inside = c(x, y),
    legend.justification = just,
    legend.background = element_rect(fill = scales::alpha("white", .85), colour = NA),
    legend.key.size = unit(.38, "cm"),
    legend.margin = margin(2, 3, 2, 3)
  )
}
lab10 <- function(x) parse(text = paste0("10^", round(log10(x))))
G <- function(y, t) b * ((L - y) - t / (h + exp(y)))
phi <- function(y) (L - y) * (h + exp(y))
y1f <- function(t) uniroot(function(y) phi(y) - t, c(0, ym))$root
y2f <- function(t) uniroot(function(y) phi(y) - t, c(ym, L - 2))$root
ypf <- function(t) uniroot(function(y) phi(y) - t, c(L - 1.2, L))$root
xl <- expression(log[10] ~ "lesion size (cells)")

# FigN1: growth law, bifurcation diagram, immune history
yy <- seq(0, 7.2 * l10, length.out = 600)
tv <- c(1.5e5, th1, 2.6e5)
tl <- c("1.5 %*% 10^5", "theta[1]", "2.6 %*% 10^5")
dG <- rbindlist(lapply(1:3, function(i) data.table(y = yy, G = G(yy, tv[i]) / b, k = tl[i])))
dG[, k := factor(k, levels = tl)]
eqp <- rbind(
  data.table(y = ym, k = tl[2], s = "saddle-node"),
  data.table(y = y1f(2.6e5), k = tl[3], s = "stable"),
  data.table(y = y2f(2.6e5), k = tl[3], s = "unstable")
)
eqp[, k := factor(k, levels = tl)]
a <- ggplot(dG, aes(y / l10, G, colour = k)) +
  geom_hline(yintercept = 0, colour = "black", linewidth = .4) +
  geom_line(linewidth = .8) +
  geom_point(
    data = eqp,
    aes(y / l10, 0, shape = s),
    colour = col[7],
    fill = "white",
    size = 2.4,
    stroke = .8
  ) +
  # curves labelled directly
  annotate(
    "text",
    x = c(.12, .12, .12),
    y = c(14.3, 6.9, -4.9),
    label = c("theta == 1.5 %*% 10^5", "theta == theta[1]", "theta == 2.6 %*% 10^5"),
    parse = TRUE,
    hjust = 0,
    colour = col[c(1, 3, 2)],
    family = "serif",
    size = 3
  ) +
  scale_colour_manual(values = col[c(1, 3, 2)], guide = "none") +
  scale_shape_manual(values = c("saddle-node" = 23, stable = 16, unstable = 21), name = NULL) +
  coord_cartesian(xlim = c(0, 7.9), ylim = c(-6, 15.3)) +
  scale_x_continuous(breaks = 0:7) +
  labs(x = xl, y = expression(G(y, theta) / b), title = "(a) Mean growth law of one lesion") +
  th +
  theme(legend.position = c(.5, .86), legend.box = "horizontal", legend.spacing.y = unit(0, "pt"))
ts <- seq(th1 * 1.00001, th2 * 0.9999, length.out = 300)
tall <- seq(0.2e5, 3.0e5, length.out = 200)
dB <- rbind(
  data.table(th = ts, y = sapply(ts, y1f), br = "dormant"),
  data.table(th = ts, y = sapply(ts, y2f), br = "threshold"),
  data.table(th = tall, y = sapply(tall, ypf), br = "escaped")
)
bb <- ggplot(dB, aes(th / 1e5, y / l10, colour = br, linetype = br)) +
  annotate(
    "rect",
    xmin = th1 / 1e5,
    xmax = th2 / 1e5,
    ymin = -Inf,
    ymax = Inf,
    fill = col[6],
    alpha = .15
  ) +
  geom_line(linewidth = .9) +
  annotate("point", x = th1 / 1e5, y = ym / l10, shape = 23, fill = "white", size = 2.4) +
  annotate(
    "text",
    x = (th1 + th2) / 2e5,
    y = 8,
    label = "dormancy\nwindow",
    family = "serif",
    size = 3,
    lineheight = .9
  ) +
  annotate(
    "text",
    x = th1 / 1e5 - .09,
    y = 10.6,
    label = "theta[1]",
    parse = TRUE,
    family = "serif",
    size = 3.4
  ) +
  annotate(
    "text",
    x = th2 / 1e5 + .09,
    y = 10.6,
    label = "theta[2]",
    parse = TRUE,
    family = "serif",
    size = 3.4
  ) +
  scale_colour_manual(
    breaks = c("dormant", "threshold", "escaped"),
    values = c(
      "dormant" = col[1],
      "threshold" = col[2],
      "escaped" = col[5]
    ),
    name = NULL
  ) +
  scale_linetype_manual(
    breaks = c("dormant", "threshold", "escaped"),
    values = c(
      "dormant" = 1,
      "threshold" = 2,
      "escaped" = 1
    ),
    name = NULL
  ) +
  coord_cartesian(ylim = c(-0.4, 12.6)) +
  scale_y_continuous(breaks = seq(0, 12, 2)) +
  labs(
    x = expression("immune level " * theta ~ (10^5)),
    y = expression(log[10] ~ "size (cells)"),
    title = "(b) Equilibria and saddle-node point"
  ) +
  th +
  guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1))
tr <- R$r1$tr
tc <- log((max(tr$theta) - R$PD$th0) / (th1 - R$PD$th0)) / R$PD$mu
cc <- ggplot(tr, aes(t, theta / 1e5)) +
  annotate(
    "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = th1 / 1e5,
    ymax = Inf,
    fill = col[6],
    alpha = .15
  ) +
  geom_hline(yintercept = th1 / 1e5, linetype = 2, colour = "grey30") +
  geom_vline(xintercept = 0, linetype = 2, colour = col[2]) +
  geom_vline(xintercept = tc, linetype = 3, colour = col[4]) +
  geom_line(colour = col[1], linewidth = .9) +
  annotate(
    "text",
    x = -4.9,
    y = th1 / 1e5 + .025,
    label = "theta[1]",
    parse = TRUE,
    family = "serif",
    size = 3.2
  ) +
  annotate(
    "text",
    x = -0.2,
    y = 2.03,
    label = "surgery",
    angle = 90,
    family = "serif",
    size = 3,
    colour = col[2],
    vjust = 0,
    hjust = 0
  ) +
  annotate(
    "text",
    x = tc + .25,
    y = 2.6,
    label = "t[c]",
    parse = TRUE,
    family = "serif",
    size = 3.2,
    colour = col[4],
    hjust = 0
  ) +
  annotate("text", x = 5.2, y = 2.5, label = "lesions arrested", family = "serif", size = 3) +
  annotate("text", x = 5.2, y = 2.1, label = "lesions escape", family = "serif", size = 3) +
  labs(
    x = "years relative to surgery",
    y = expression(theta(t) ~ (10^5)),
    title = "(c) Immune level: stimulation and relaxation"
  ) +
  th
sv(
  "FigN1_growth_law_bifurcation",
  a + bb + cc,
  9.6,
  3.7,
  mods = list(
    inside(.98, .03, c(1, 0)),
    inside(.03, .62, c(0, .5)) + theme(legend.key.width = unit(.6, "cm")),
    NULL,
    NULL
  )
)

# FigM1: potential, sample paths, escape time, detection probability
sg0 <- R$sg0
Phi <- function(y, t, sg) {
  sapply(
    y,
    function(z) -integrate(function(x) G(x, t) * exp(x) / sg, 0, z, rel.tol = 1e-9)$value
  )
}
tp <- c(2.26e5, 2.28e5, 2.30e5)
yp <- seq(0, 7.6, length.out = 400)
dP <- rbindlist(lapply(tp, function(t) {
  p <- Phi(yp, t, sg0)
  y1 <- y1f(t)
  y2 <- y2f(t)
  p0 <- Phi(y1, t, sg0)
  data.table(y = yp, P = p - p0, th = sprintf("%.2f", t / 1e5), keep = yp <= y2 + 0.35)
}))
dP <- dP[keep == TRUE]
mk <- rbindlist(lapply(tp, function(t) {
  p0 <- Phi(y1f(t), t, sg0)
  data.table(
    y = c(y1f(t), y2f(t)),
    P = c(0, Phi(y2f(t), t, sg0) - p0),
    th = sprintf("%.2f", t / 1e5),
    s = c("dormant size", "threshold")
  )
}))
a <- ggplot(dP, aes(y / l10, P, colour = th)) +
  geom_line(linewidth = .85) +
  geom_point(data = mk, aes(shape = s), size = 2.3, fill = "white", stroke = .8) +
  scale_colour_manual(values = col[c(1, 5, 2)], name = expression(theta ~ (10^5))) +
  scale_shape_manual(values = c("dormant size" = 16, threshold = 24), name = NULL) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  scale_y_continuous(breaks = seq(0, 12, 4)) +
  coord_cartesian(ylim = c(0, 14.5)) +
  labs(
    x = xl,
    y = expression(Phi(y, theta) - Phi(y[1], theta)),
    title = expression("(a) Quasi-potential: well and barrier (" * sigma == 10 * ")")
  ) +
  th +
  theme(legend.position = c(.55, .7), legend.spacing.y = unit(0, "pt"))
set.seed(11)
tS <- 2.256e5
sS <- 50
dt <- 1e-3
nT <- 60000
nP <- 5
y <- rep(y1f(tS), nP)
keep <- seq(1, nT, by = 25)
out <- matrix(NA_real_, length(keep), nP)
k <- 0
for (i in seq_len(nT)) {
  D <- sS * exp(-y)
  y <- abs(y + (G(y, tS) - D) * dt + sqrt(2 * D * dt) * rnorm(nP))
  y <- pmin(y, 12 * l10)
  if (i %in% keep) {
    k <- k + 1
    out[k, ] <- y
  }
}
dS <- data.table(
  t = rep(keep * dt, nP),
  y = as.vector(out),
  path = factor(rep(seq_len(nP), each = length(keep)))
)
bb <- ggplot(dS, aes(t, y / l10, colour = path)) +
  geom_line(linewidth = .35) +
  geom_hline(yintercept = y1f(tS) / l10, linetype = 2) +
  geom_hline(yintercept = y2f(tS) / l10, linetype = 3) +
  annotate(
    "text",
    x = 61,
    y = y1f(tS) / l10 - .12,
    label = "y[1]",
    parse = TRUE,
    family = "serif",
    size = 3.4,
    hjust = 0
  ) +
  annotate(
    "text",
    x = 61,
    y = y2f(tS) / l10 + .14,
    label = "y[2]",
    parse = TRUE,
    family = "serif",
    size = 3.4,
    hjust = 0
  ) +
  scale_colour_manual(values = col[1:5], guide = "none") +
  coord_cartesian(ylim = c(0, 6), xlim = c(0, 64)) +
  labs(
    x = "time (years)",
    y = expression(log[10] ~ "size (cells)"),
    title = expression(
      paste("(b) Sample paths near the fold (", theta == 2.256 %*% 10^5, ", ", sigma == 50, ")")
    )
  ) +
  th
MC <- R$MC[is.finite(mfpt) & mfpt > 0 & theta <= 2.33e5]
E <- R$E1t[!is.na(mfpt_sim)]
cc <- ggplot(MC, aes(theta / 1e5, mfpt, colour = factor(sigma))) +
  geom_vline(xintercept = th1 / 1e5, linetype = 2, colour = "grey30") +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1, ymax = 100, fill = col[5], alpha = .12) +
  annotate(
    "text",
    x = 2.325,
    y = 12,
    label = "human time scale",
    family = "serif",
    size = 2.9,
    hjust = 1
  ) +
  geom_line(linewidth = .85) +
  geom_errorbar(
    data = E,
    aes(theta / 1e5, ymin = mfpt_sim - 2 * se_sim, ymax = mfpt_sim + 2 * se_sim),
    inherit.aes = FALSE,
    width = .002
  ) +
  geom_point(
    data = E,
    aes(theta / 1e5, mfpt_sim),
    inherit.aes = FALSE,
    shape = 21,
    fill = "white",
    size = 2
  ) +
  scale_y_log10(breaks = 10^seq(0, 60, by = 4), labels = lab10) +
  scale_colour_manual(values = col[c(1, 2)], name = expression(sigma)) +
  labs(
    x = expression("immune level " * theta ~ (10^5)),
    y = "mean escape time (years)",
    title = "(c) Escape time: formula (lines), simulation (circles)"
  ) +
  th +
  theme(legend.position = c(.15, .78))
Q <- rbind(R$Q[, .(theta, q, sigma = as.character(sigma))], R$Q0[, .(theta, q, sigma = "0")])
Q[, sigma := factor(sigma, levels = c("0", "1", "10", "50"))]
dd <- ggplot(Q, aes(theta / 1e5, q, colour = sigma, linetype = sigma)) +
  geom_vline(xintercept = th1 / 1e5, linetype = 2, colour = "grey30") +
  geom_line(linewidth = .85) +
  scale_colour_manual(values = col[c(4, 1, 5, 2)], name = expression(sigma)) +
  scale_linetype_manual(values = c(1, 2, 4, 3), name = expression(sigma)) +
  annotate(
    "text",
    x = th1 / 1e5 + .03,
    y = .3,
    label = "theta[1]",
    parse = TRUE,
    family = "serif",
    size = 3.2,
    hjust = 0
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = expression("immune level " * theta ~ (10^5)),
    y = expression("detection probability " * q(0)),
    title = "(d) Detection before elimination"
  ) +
  th +
  theme(legend.position = c(.2, .35))
sv(
  "FigM1_potential_escape",
  (a + bb) / (cc + dd),
  7.4,
  6.6,
  mods = list(
    inside(.03, .99, c(0, 1)) + theme(
      legend.box = "horizontal",
      legend.box.just = "top",
      legend.key.height = unit(.3, "cm"),
      legend.spacing.y = unit(0, "pt")
    ),
    NULL,
    inside(.03, .97, c(0, 1)),
    inside(.97, .97, c(1, 1)) + theme(legend.key.width = unit(.7, "cm"))
  )
)

# FigM2: space-time density
rh <- copy(R$rh)
rh[, lu := pmax(log10(pmax(u, 1e-300)), -9)]
tg <- sort(unique(rh$t))
thg <- approx(tr$t, tr$theta, tg)$y
eqc <- rbindlist(
  lapply(
    seq_along(tg),
    function(i) {
      if (thg[i] > th1 * 1.0005) {
        data.table(
          t = tg[i],
          y = c(y1f(thg[i]), y2f(thg[i])),
          br = c("dormant size", "threshold")
        )
      } else {
        NULL
      }
    }
  )
)
a <- ggplot(rh[y <= 9.2 * l10], aes(t, y / l10)) +
  geom_raster(aes(fill = lu), interpolate = TRUE) +
  scale_fill_gradientn(
    colours = viridisLite::turbo(64),
    name = expression(log[10] ~ u),
    limits = c(-9, NA),
    breaks = c(-8, -5, -2)
  ) +
  geom_line(data = eqc, aes(t, y / l10, linetype = br), colour = "white", linewidth = .6) +
  scale_linetype_manual(values = c("dormant size" = 1, threshold = 2), guide = "none") +
  geom_vline(xintercept = 0, colour = "white", linetype = 3) +
  geom_hline(yintercept = yd / l10, colour = "white", linetype = 3) +
  scale_x_continuous(expand = c(0, 0), breaks = seq(-4, 8, 4)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 8, 2)) +
  labs(
    x = "years relative to surgery",
    y = expression(log[10] ~ "size (cells)"),
    title = "(a) Size density u(t, y) in the dormancy scenario"
  ) +
  th +
  theme(legend.position = "right", panel.grid = element_blank()) +
  guides(fill = guide_colourbar(barwidth = unit(.25, "cm"), barheight = unit(2.6, "cm")))
tsel <- sapply(c(-2, 0, 1, 2, 3, 5), function(x) tg[which.min(abs(tg - x))])
pr <- rh[t %in% tsel & u > 1e-9]
pr[, tt := factor(round(t))]
bb <- ggplot(pr, aes(y / l10, u, colour = tt)) +
  geom_line(linewidth = .8) +
  geom_vline(xintercept = yd / l10, linetype = 3) +
  scale_y_log10(breaks = 10^seq(-9, 0, by = 2), labels = lab10) +
  scale_colour_manual(values = viridisLite::viridis(6, end = .92), name = "t (years)") +
  scale_x_continuous(breaks = seq(0, 8, 2)) +
  labs(x = xl, y = expression(u(t, y)), title = "(b) Profiles at fixed times") +
  th +
  theme(legend.position = c(.82, .7))
trl <- melt(
  tr[t > min(t) + .3, .(t, `lesions` = N, `occult cells` = Wm)],
  id.vars = "t"
)
cc <- ggplot(trl, aes(t, value, colour = variable)) +
  geom_vline(xintercept = 0, linetype = 3) +
  geom_vline(xintercept = tc, linetype = 3, colour = col[4]) +
  geom_line(linewidth = .85) +
  scale_y_log10(breaks = 10^seq(-6, 6, by = 2), labels = lab10) +
  scale_colour_manual(values = col[c(1, 2)], name = NULL) +
  labs(
    x = "years relative to surgery",
    y = "expected value",
    title = "(c) Number of lesions and burden"
  ) +
  th +
  theme(legend.position = c(.42, .9))
# legends inside the panels
inside_a <- list(
  theme(
    legend.position = "inside",
    legend.position.inside = c(.37, .80),
    legend.justification = c(0, 1),
    legend.direction = "horizontal",
    legend.background = element_blank(),
    legend.title = element_text(colour = "white", size = FONT_PT$legend_title),
    legend.text = element_text(colour = "white", size = FONT_PT$legend_text)
  ),
  guides(fill = guide_colourbar(
    direction = "horizontal", title.position = "top",
    theme = theme(legend.key.width = unit(1.4, "cm"), legend.key.height = unit(.2, "cm"))
  ))
)
inside_b <- list(
  inside(.98, .98, c(1, 1)),
  guides(colour = guide_legend(ncol = 2, title.position = "top"))
)
sv(
  "FigM2_space_time_density",
  a + bb + cc,
  10.2,
  3.7,
  mods = list(inside_a, inside_b, inside(.03, .98, c(0, 1))),
  align_with = "FigN1_growth_law_bifurcation"
)

# FigM3: scheme, detection-age law, survival
cv <- R$conv
ref <- data.table(dy = cv$dy, L1 = cv$L1[1] * cv$dy / cv$dy[1])
a <- ggplot(cv, aes(dy, L1)) +
  geom_line(data = ref, linetype = 2, colour = "grey30") +
  geom_line(colour = col[1], linewidth = .8) +
  geom_point(colour = col[1], shape = 21, fill = "white", size = 2.4, stroke = .9) +
  scale_x_log10() +
  scale_y_log10() +
  annotate(
    "text",
    x = .02,
    y = .0022,
    label = "slope 1",
    family = "serif",
    size = 3.1,
    angle = 33
  ) +
  labs(
    x = expression(Delta * y),
    y = expression(L^1 ~ "error"),
    title = "(a) Grid convergence (observed order 1.00)"
  ) +
  th
HH <- copy(R$HHt)
HH[, sigma := factor(sigma, levels = c("1", "10", "50"))]
bb <- ggplot(HH[age <= 8], aes(age, H, colour = sigma)) +
  geom_line(linewidth = .85) +
  geom_point(
    data = R$sHsim[age <= 8 & age %in% seq(2, 8, by = .5)],
    aes(age, H),
    inherit.aes = FALSE,
    shape = 21,
    fill = "white",
    size = 1.9
  ) +
  scale_colour_manual(values = col[c(1, 5, 2)], name = expression(sigma)) +
  labs(
    x = "age of the lesion (years)",
    y = expression("detected by this age,  " * H(a)),
    title = expression("(b) Detection-age law (circles: simulation, " * sigma == 10 * ")")
  ) +
  th +
  theme(legend.position = c(.85, .35))
SS <- copy(R$SS)
SS[, sigma := factor(sub(" \\(closed form\\)", "", sigma), levels = c("0", "1", "10", "50"))]
cc <- ggplot(SS, aes(t, S, colour = sigma, linetype = sigma)) +
  geom_line(linewidth = .85) +
  scale_colour_manual(
    values = col[c(4, 1, 5, 2)],
    name = expression(sigma),
    labels = c("0 (closed form)", "1", "10", "50")
  ) +
  scale_linetype_manual(
    values = c(1, 2, 4, 3),
    name = expression(sigma),
    labels = c("0 (closed form)", "1", "10", "50")
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "years after surgery",
    y = "relapse-free probability  S(t)",
    title = "(c) Survival: closed form and noisy growth"
  ) +
  th +
  theme(legend.position = c(.72, .72))
V <- rbind(
  data.table(x = R$V3$H_sim, y = R$V3$H_scheme, q = "detection-age law H(a)"),
  data.table(
    x = R$E1t[!is.na(mfpt_sim)]$mfpt_sim / 100,
    y = R$E1t[!is.na(mfpt_sim)]$mfpt_formula / 100,
    q = "escape time / 100 years"
  )
)
dd <- ggplot(V, aes(x, y, colour = q, shape = q)) +
  geom_abline(linetype = 2, colour = "grey30") +
  geom_point(size = 2.6, stroke = .9) +
  scale_colour_manual(values = col[c(1, 2)], name = NULL) +
  scale_shape_manual(values = c(21, 24), name = NULL) +
  coord_cartesian(xlim = c(0, .55), ylim = c(0, .55)) +
  labs(
    x = "stochastic simulation",
    y = "formula / scheme",
    title = "(d) Theory against simulation"
  ) +
  th +
  theme(legend.position = c(.38, .88))
sv(
  "FigM3_scheme_detection_survival",
  (a + bb) / (cc + dd),
  7.4,
  6.6,
  mods = list(
    NULL,
    inside(.98, .03, c(1, 0)) + theme(legend.key.width = unit(.6, "cm")),
    inside(.98, .98, c(1, 1)) + theme(legend.key.width = unit(.6, "cm")),
    inside(.03, .98, c(0, 1))
  )
)

# FigM4: stability map and R0
RM <- copy(R$RM)
RM[, l := pmax(pmin(log10(R0), 9), -8)]
a <- ggplot(RM, aes(theta0 / 1e5, sigma)) +
  geom_raster(aes(fill = l), interpolate = TRUE) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = expression(log[10] ~ R[0])
  ) +
  geom_contour(aes(z = l), breaks = 0, colour = "black", linewidth = .9) +
  geom_vline(xintercept = th1 / 1e5, linetype = 2) +
  annotate(
    "text",
    x = 2.19,
    y = 2,
    label = "unstable",
    family = "serif",
    size = 3.1,
    lineheight = .9
  ) +
  annotate(
    "text",
    x = 2.315,
    y = 2,
    label = "stable\n(dormancy)",
    family = "serif",
    size = 3.1,
    lineheight = .9,
    colour = "white"
  ) +
  annotate(
    "text",
    x = 2.275,
    y = 30,
    label = "R[0] == 1",
    parse = TRUE,
    family = "serif",
    size = 3.3,
    angle = 28
  ) +
  annotate(
    "text",
    x = th1 / 1e5 - .004,
    y = 48,
    label = "theta[1]",
    parse = TRUE,
    family = "serif",
    size = 3.2,
    hjust = 1
  ) +
  scale_y_log10(expand = c(0, 0), breaks = c(.5, 1, 2, 5, 10, 20, 50)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(
    x = expression("baseline immune level " * theta[0] ~ (10^5)),
    y = expression("noise intensity " * sigma ~ (year^-1)),
    title = "(a) Stability map of the disease-free state"
  ) +
  th +
  theme(panel.grid = element_blank())
sgs <- sort(unique(RM$sigma))
pick <- sapply(c(.5, 5, 20, 60), function(x) sgs[which.min(abs(log(sgs / x)))])
RS <- RM[sigma %in% pick]
RS[, s := factor(signif(sigma, 2))]
bb <- ggplot(RS, aes(theta0 / 1e5, R0, colour = s)) +
  geom_hline(yintercept = 1, colour = "black", linewidth = .4) +
  geom_vline(xintercept = th1 / 1e5, linetype = 2) +
  geom_line(linewidth = .85) +
  scale_y_log10(breaks = 10^seq(-8, 10, by = 2), labels = lab10) +
  scale_colour_manual(values = col[c(1, 5, 3, 2)], name = expression(sigma)) +
  annotate(
    "text",
    x = 2.352,
    y = 6,
    label = "R[0] == 1",
    parse = TRUE,
    family = "serif",
    size = 3.2,
    hjust = 1
  ) +
  labs(
    x = expression("baseline immune level " * theta[0] ~ (10^5)),
    y = expression("reproduction number " * R[0]),
    title = "(b) Reproduction number across the fold"
  ) +
  th +
  theme(legend.position = c(.14, .3))
sv("FigM4_stability_map", a + bb, 8.8, 4.0, right = 1:2)
cat("figures written\n")
