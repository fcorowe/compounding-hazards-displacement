source("code/05_figures/plot-inputs.R")
R <- read_figure("figS-compounding-checks", "estimates")
# ---- figure: one-record and 2–4-record prior/future ratios across variants -------------------------------------------
P <- R[group != "country" & spec %in% c("A1", "B1") & term %in% c("ps1", "ps2-4", "fs1", "fs2-4")]
P[, `:=`(window = factor(fifelse(grepl("^fs", term), "Later", "Preceding"), levels = c("Preceding", "Later")),
         band = fifelse(grepl("1$", term), "1 disaster", "2–4 disasters"),
         model = factor(c(A1 = "Country-by-year\nfixed effects", B1 = "+ place (1° cell)\nfixed effects")[spec], levels = c("Country-by-year\nfixed effects", "+ place (1° cell)\nfixed effects")),
         est_lab = factor(c(PPML = "Total displacement (PPML)", OLS = "Typical displacement (OLS)")[estimand], levels = c("Total displacement (PPML)", "Typical displacement (OLS)")))]
ord <- unique(P$variant); P[, variant := factor(variant, levels = rev(ord), labels = sub("Without largest event", "Without largest disaster", rev(ord), fixed = TRUE))]
fS <- ggplot(P, aes(irr, variant, colour = window, shape = window)) + geom_vline(xintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.25, linewidth = 0.4, fatten = 2) +
  ggh4x::facet_nested(. ~ est_lab + model + band, scales = "free_x",
                      labeller = labeller(band = label_wrap_gen(9)),
                      nest_line = element_line(colour = "grey35", linewidth = 0.25)) +
  scale_x_log10(breaks = ratio_breaks, labels = lab_num) +
  scale_colour_manual(values = c(Preceding = PRE, Later = LATER), name = "Disasters of the same type, 31–365 days") +
  scale_shape_manual(values = c(16, 16), name = "Disasters of the same type, 31–365 days") +
  labs(x = "Displacement ratio (log scale; 95% CI)", y = NULL) +
  th + theme(legend.position = "top", strip.text = element_text(size = 7, hjust = 0.5), panel.grid.major.y = element_blank(), panel.spacing.x = unit(1.5, "mm"),
             plot.margin = margin(3.5, 7, 3.5, 3.5, "pt"))
save_fig(fS, "figS-compounding-checks", 183, 130)
