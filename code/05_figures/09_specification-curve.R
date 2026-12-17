source("code/05_figures/plot-inputs.R")
M <- list(radius = "100 km", window = "31–365 days", drought = "SPEI-6", sample = "Main", form = "Bands", density = "No", fe = "Country × year", cluster = "Country")
S <- read_figure("figS-speccurve", "estimates")
# ---- figure: one-prior and 2–4 prior band (and log-count slope) by specification -----------------------------------------
S[, spec := paste(radius, window, drought, sample, form, density, fe, cluster, sep = " | ")]
S[, changed := fcase(radius != M$radius, paste("Radius", radius), window != M$window, paste("Window", window), drought != M$drought, paste("Drought", drought),
                     sample != M$sample, sample, form != M$form, "log(1 + count) per unit", density != M$density, "Long-run density control",
                     fe != M$fe, "Fixed effects: country + year", cluster != M$cluster, "Clustered by country-year", default = "Main specification")]
P <- S[term %in% c("1", "2-4", "_log")][, term_lab := factor(c(`1` = "1 preceding disaster", `2-4` = "2–4 preceding disasters", `_log` = "log(1 + count)")[term],
                                                              levels = c("1 preceding disaster", "2–4 preceding disasters", "log(1 + count)"))]
P[term == "_log", term_lab := "1 preceding disaster"]   # log form: slope shown alongside the one-record band (labelled in y axis)
P <- P[term != "_log"]
ord <- unique(P$changed); ord <- c("Main specification", setdiff(ord, "Main specification"))
P[, changed := factor(changed, levels = rev(ord))]
EST2 <- c(PPML = "Total displacement (PPML)", OLS = "Typical displacement (OLS)"); P[, est_lab := factor(EST2[estimand], levels = EST2)]
fS <- ggplot(P, aes(irr, changed, colour = changed == "Main specification")) + geom_vline(xintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.2, linewidth = 0.45, fatten = 2) +
  ggh4x::facet_nested(. ~ est_lab + term_lab, scales = "free_x",
                      labeller = labeller(term_lab = label_wrap_gen(15)),
                      nest_line = element_line(colour = "grey35", linewidth = 0.25)) +
  scale_x_log10(breaks = ratio_breaks, labels = lab_num) +
  scale_colour_manual(values = c(`TRUE` = PRE, `FALSE` = "#555555"), guide = "none") +
  labs(x = "Displacement ratio, preceding disasters of the same type vs none (log scale; 95% CI)", y = NULL) +
  th + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.25), strip.text = element_text(size = 7, hjust = 0.5))
save_fig(fS, "figS-speccurve", 180, 100)
