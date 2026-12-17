source("code/05_figures/plot-inputs.R")
MOD <- c(young = "Population under 15 (%)", old = "Population 65 and over (%)", rdi = "Relative deprivation (GRDI, 0–100)",
         urban = "Urban share (%)", edu_index = "Education index (GDL, 0–1)", hc_logmin = "Travel time to healthcare (minutes)",
         rural = "Rural share (%)")
MAIN <- c("young", "old", "rdi", "urban", "edu_index", "hc_logmin")   # Figure 5; rural share in the SM only
SHORT <- c(young = "Under 15", old = "65 and over", rdi = "GRDI", urban = "Urban", edu_index = "Education", hc_logmin = "Healthcare\ntravel time", rural = "Rural")
EST2 <- c(PPML = "Total displacement (PPML)", OLS = "Typical displacement (OLS)"); ESTC <- setNames(unname(EST), EST2)
both <- function(name) rbind(read_figure("fig5", name), read_figure("figS-moderation-rural", name))
C <- both("curves")
RG <- both("density")
LN <- read_figure("fig5", "gradients")
BN <- read_figure("figS-moderation-bins", "groups")
for (x in list(C, BN, LN)) x[, est_lab := factor(EST2[estimand], levels = EST2)]
for (x in list(C, RG, BN, LN)) x[, mod_lab := factor(MOD[moderator], levels = MOD)]
ylog <- scale_y_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3, 4, 6), labels = c("0.5", "0.75", "1", "1.5", "2", "3", "4", "6"))
panel <- function(mm) {
  dc <- C[moderator == mm]; dr <- RG[moderator == mm]
  # density strip of observed disasters along the moderator: kernel density over the
  # plotted range, drawn as a thin grey band whose opacity is proportional to the density
  ds <- dr; w <- ds$width[1]
  p <- ggplot(dc, aes(m, irr)) + geom_hline(yintercept = 1, linewidth = 0.3, colour = INK2) +
    geom_rect(data = ds, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = 0.455, ymax = 0.49, alpha = a), inherit.aes = FALSE, fill = INK2, colour = NA) +
    scale_alpha_identity() +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = est_lab), alpha = 0.15, colour = NA) +
    geom_line(aes(colour = est_lab, linetype = est_lab), linewidth = 0.6) +
    ylog + coord_cartesian(ylim = c(0.455, 6.2), expand = FALSE) +
    scale_colour_manual(values = ESTC, name = NULL) + scale_fill_manual(values = ESTC, name = NULL) +
    scale_linetype_manual(values = c("solid", "22"), name = NULL) +
    labs(x = MOD[mm], y = NULL) + th
  if (mm == "hc_logmin") p <- p + scale_x_continuous(breaks = log1p(c(5, 15, 30, 60, 120, 300)), labels = c(5, 15, 30, 60, 120, 300))
  p
}
ps <- lapply(MAIN, panel)
for (k in c(1, 4)) ps[[k]] <- ps[[k]] + labs(y = "Displacement ratio\n(ratio; log scale; 95% CI)")
# (g) within-country deviation vs country mean, linear interactions per SD (typical event and total)
WB <- c("Within country" = "#1d5aa6", "Between countries" = "#eb6834")
dg <- LN[moderator %in% MAIN & term != "Linear (all variation)"][, `:=`(term = factor(as.character(term), levels = names(WB)),
                                                                        short = factor(SHORT[moderator], levels = SHORT[MAIN]))]
pg <- ggplot(dg, aes(short, irr, colour = term, shape = term)) + geom_hline(yintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.25, linewidth = 0.45, fatten = 2) +
  facet_wrap(~est_lab) + scale_y_log10(breaks = c(0.25, 0.5, 0.75, 1, 1.5, 2, 3), labels = c("0.25", "0.5", "0.75", "1", "1.5", "2", "3")) +
  scale_x_discrete(labels = c("Under 15" = "Under\n15", "65 and over" = "65 and\nover", "Healthcare\ntravel time" = "Health-\ncare\ntravel\ntime")) +
  scale_colour_manual(values = WB, name = NULL) + scale_shape_manual(values = c(17, 15), name = NULL) +
  labs(x = NULL, y = "Change in displacement ratio per SD\n(ratio; log scale; 95% CI)") + th + theme(legend.position = "top")
# a–f legend below the six panels, so the tags a–f all sit directly above their panels, evenly spaced
fig4 <- (wrap_plots(ps, nrow = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")) / pg +
  plot_layout(heights = c(2, 0.95)) + plot_annotation(tag_levels = "a")
save_fig(fig4, "fig5", 180, 165)   # Figure 5
save_fig(panel("rural") + labs(y = "Displacement ratio\n(ratio; log scale; 95% CI)") + theme(legend.position = "top", plot.margin = margin(1, 4, 1, 1, "mm")), "figS-moderation-rural", 90, 70)   # right margin: "100" was cropped

# ---- SM: bins -------------------------------------------------------------------------------------------------
NBC <- c("3" = "#9fc0eb", "4" = "#4f8fdf", "5" = "#1d5aa6")
# Keep the units together on the last line of each narrow strip.
bin_labels <- setNames(c("Population\nunder 15\n(%)", "Population\n65 and over\n(%)",
                         "Relative\ndeprivation\n(GRDI, 0–100)", "Urban\nshare\n(%)",
                         "Education\nindex\n(GDL, 0–1)", "Travel time\nto healthcare\n(minutes)",
                         "Rural\nshare\n(%)"), MOD)
# Separate the coincident medians of the three- and five-group series by one point each.
BN[, plot_pct := pct]
BN[pct == 50 & nbins %in% c(3, 5), plot_pct := pct + (nbins - 4)]
fSb <- ggplot(BN, aes(plot_pct, irr, colour = factor(nbins), shape = factor(nbins))) + geom_hline(yintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.2, linewidth = 0.4, fatten = 2) +
  facet_grid(est_lab ~ mod_lab, labeller = labeller(mod_lab = bin_labels)) + ylog + coord_cartesian(ylim = c(0.4, 8)) +
  scale_x_continuous(breaks = c(25, 50, 75), limits = c(0, 100)) +   # Use interior ticks to separate adjacent panels.
  scale_colour_manual(values = NBC, name = "Within-country groups") + scale_shape_manual(values = c(16, 17, 15), name = "Within-country groups") +
  labs(x = "Within-country percentile of the moderator (group midpoint)", y = "Displacement ratio (log scale; 95% CI)") +
  th + theme(legend.position = "top", strip.text = element_text(size = 7, hjust = 0.5))
save_fig(fSb, "figS-moderation-bins", 180, 115)
LN <- read_figure("figS-moderation-linear", "gradients")
LN[, est_lab := factor(EST2[estimand], levels = EST2)]
LN[, mod_lab := factor(MOD[moderator], levels = MOD)]
# ---- SM: linear, within and between ---------------------------------------------------------------------------
LC <- c("Linear (all variation)" = "#555555", "Within country" = "#1d5aa6", "Between countries" = "#eb6834")
LN[, term := factor(term, levels = names(LC))]
fSl <- ggplot(LN, aes(irr, mod_lab, colour = term, shape = term)) + geom_vline(xintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge2(width = 0.6, reverse = TRUE), size = 0.25, linewidth = 0.45, fatten = 2) +
  facet_wrap(~est_lab) + scale_x_log10(breaks = ratio_breaks, labels = lab_num) + scale_y_discrete(limits = rev) +
  scale_colour_manual(values = LC, name = NULL) + scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  labs(x = "Change in the displacement ratio per 1 SD of the moderator (ratio; log scale; 95% CI)", y = NULL) +
  th + theme(legend.position = "top", panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.25))
save_fig(fSl, "figS-moderation-linear", 180, 100)
