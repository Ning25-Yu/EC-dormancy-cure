# Immune and proliferative context of the four-gene score
.script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(.script)), "00_functions.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
D <- load_data()
A <- D$tcga
B <- D$cptac
A[, M2rel := cb_CD163 - cb_CD8A]
mk <- c(
  CYT = "Cytolytic activity",
  cb_CD8A = "CD8A",
  cb_CD163 = "CD163",
  M2rel = "CD163 - CD8A",
  PROLIF = "Proliferation score",
  ESR1 = "ESR1",
  PGR = "PGR"
)
gs <- c(GENES, "score_z")
C <- rbindlist(lapply(gs, function(g) {
  rbindlist(lapply(names(mk), function(m) {
    ct <- cor.test(A[[g]], A[[m]], method = "spearman", exact = FALSE)
    data.table(gene = sub("z_", "", g), marker = mk[m], rho = ct$estimate, p = ct$p.value)
  }))
}))
C[
  ,
  gene := factor(
    fifelse(gene == "score", "Risk score", gene),
    levels = c("KLRB1", "STAT6", "IRF5", "TSC22D3", "Risk score")
  )
]
C[, marker := factor(marker, levels = rev(mk))]
fwrite(C, file.path(RES, "T14_signature_immune_context.csv"))
G <- rbindlist(lapply(c("CYT", "M2rel", "PROLIF", "ESR1"), function(m) {
  x <- A[!is.na(get(m))]
  data.table(
    marker = mk[m],
    median_high = median(x[group == "High"][[m]]),
    median_low = median(x[group == "Low"][[m]]),
    p = wilcox.test(x[[m]] ~ x$group)$p.value,
    n = nrow(x)
  )
}))
fwrite(G, file.path(RES, "T15_risk_group_differences.csv"))
print(G)
cx <- function(d, f) {
  s <- summary(coxph(as.formula(f), d))
  data.table(
    model = f,
    n = s$n,
    events = s$nevent,
    HR = s$conf.int[1, 1],
    lo = s$conf.int[1, 3],
    hi = s$conf.int[1, 4],
    p = s$coefficients[1, 5]
  )
}
H <- rbind(
  cbind(cohort = "TCGA", cx(A, "Surv(time, event) ~ score_z")),
  cbind(cohort = "TCGA", cx(A, "Surv(time, event) ~ score_z + stage34 + g3")),
  cbind(cohort = "TCGA (OS)", cx(A, "Surv(os_t, os_e) ~ score_z")),
  cbind(cohort = "CPTAC-3", cx(B, "Surv(time, event) ~ score_z")),
  cbind(cohort = "CPTAC-3", cx(B, "Surv(time, event) ~ score_z + stage34 + g3"))
)
zp <- cox.zph(coxph(Surv(time, event) ~ score_z + stage34 + g3, A))
H[, ph_test_p := NA_real_]
H[2, ph_test_p := zp$table["GLOBAL", "p"]]
fwrite(H, file.path(RES, "T16_score_and_progression_cox.csv"))
print(H[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
print(zp$table)
th <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), plot.title = element_text(size = 9, face = "bold"))
C[, gene := as.character(gene)]
C[is.na(gene), gene := "Risk score"]
C[, gene := factor(gene, levels = c("KLRB1", "STAT6", "IRF5", "TSC22D3", "Risk score"))]
p1 <- ggplot(C, aes(gene, marker, fill = rho)) +
  geom_tile() +
  # drop the leading zero
  geom_text(aes(label = sub("0\\.", ".", sprintf("%.2f", rho))), size = 2.6, family = "serif") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-0.75, 0.75)) +
  labs(
    x = NULL,
    y = NULL,
    fill = expression(rho),
    title = "a  Signature genes and tumour context (TCGA)"
  ) +
  th +
  theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
  guides(fill = guide_colourbar(barwidth = unit(.3, "cm"), barheight = unit(3, "cm")))
L <- melt(
  A[, .(group, `Cytolytic` = CYT, `CD163:CD8A` = M2rel, `Proliferation` = PROLIF)],
  id.vars = "group"
)
p2 <- ggplot(L[!is.na(value)], aes(group, value, fill = group)) +
  geom_boxplot(outlier.size = .3, linewidth = .3) +
  facet_wrap(~variable, scales = "free_y") +
  scale_y_continuous(breaks = scales::breaks_pretty(3)) +
  scale_fill_manual(values = c(High = "#d7301f", Low = "#3690c0")) +
  labs(x = "Risk group", y = NULL, title = "b  Risk groups") +
  th +
  theme(legend.position = "none")
kmd <- function(d, lab) {
  f <- survfit(Surv(time, event) ~ group, d)
  data.table(
    t = f$time,
    S = f$surv,
    g = sub("group=", "", rep(names(f$strata), f$strata)),
    cohort = lab
  )
}
K <- rbind(kmd(A, "TCGA-UCEC"), kmd(B, "CPTAC-3"))
K[, cohort := factor(cohort, levels = c("TCGA-UCEC", "CPTAC-3"))]
p3 <- ggplot(K, aes(t, S, colour = g)) +
  geom_step() +
  facet_wrap(~cohort, scales = "free_x") +
  scale_colour_manual(values = c(High = "#d7301f", Low = "#3690c0")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Follow-up time (years)",
    y = "Event-free probability",
    colour = "Risk group",
    title = "c  The score and relapse"
  ) +
  th +
  theme(legend.position = c(.12, .25))
P0 <- flat_panels(fin(p1 + p2 + p3))
P0 <- lapply(P0, function(q) {
  q + theme(strip.text = element_text(margin = margin(2, 1, 2, 1)), panel.spacing = unit(4, "pt"))
})
P0[[1]] <- P0[[1]] + theme(legend.position = "right")
# no x title in (b)
P0[[2]] <- P0[[2]] + labs(x = NULL) + theme(
  legend.position = "none",
  axis.text.x = element_text(angle = 35, hjust = 1),
  strip.text = element_text(size = FONT_PT$strip - 1, margin = margin(2, 0, 2, 0))
)
P0[[3]] <- P0[[3]] + theme(
  legend.position = "inside",
  legend.position.inside = c(.01, .03),
  legend.justification = c(0, 0),
  legend.title = element_blank(),
  legend.key.size = unit(.35, "cm"),
  legend.background = element_rect(fill = scales::alpha("white", .85), colour = NA),
  panel.spacing = unit(8, "pt")
)
pF <- wrap_plots(P0, design = "AB\nCC") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
save_figure(pF, "Fig0_signature_context", 5.5, 4.3)
save_panels(pF, "Fig0_signature_context")
