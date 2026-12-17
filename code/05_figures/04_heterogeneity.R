source("code/05_figures/plot-inputs.R")
EST2 <- c(PPML = "Total displacement (PPML)", OLS = "Typical displacement (OLS)")
ESTC <- setNames(unname(EST), EST2)
th_hz <- read_figure("fig4", "hazards")
th_reg <- read_figure("fig4", "regions")
th_dec <- read_figure("fig4", "distance")
n_hz <- read_figure("fig4", "hazard-counts")
n_reg <- read_figure("fig4", "region-counts")
for (x in list(th_hz, th_reg, th_dec)) x[, estimand := factor(estimand, levels = EST2)]
lab_n <- function(g, nn) { z <- nn[match(g, nn$group)]; sprintf("%s\n(%s of %s)", g, trimws(format(z$k, big.mark = ",")), trimws(format(z$n, big.mark = ","))) }
ylog <- scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), labels = c("0.25", "0.5", "1", "2", "4", "8"))
xlog <- scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), labels = c("0.25", "0.5", "1", "2", "4", "8"))
pr <- function(dt, xlab) ggplot(dt, aes(irr, x, colour = estimand, shape = estimand)) +
  geom_vline(xintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge2(width = 0.6, reverse = TRUE), size = 0.3, linewidth = 0.5, fatten = 2) +
  xlog + scale_y_discrete(limits = rev) + scale_colour_manual(values = ESTC, name = NULL) + scale_shape_manual(values = c(16, 15), name = NULL) +
  labs(y = NULL, x = "Displacement ratio, preceding disaster\nof the same type vs none\n(log scale; 95% CI)") +
  th + theme(legend.position = "top", panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.25),
             axis.text.y = element_text(lineheight = 0.9))

d_hz <- th_hz[type == "same"][, x := factor(lab_n(group, n_hz), levels = lab_n(c("Flood", "Storm", "Landslide", "Wildfire", "Extreme temperature"), n_hz))]
f3a <- pr(d_hz, NULL)
d_reg <- th_reg[type == "same"]; rl <- n_reg$group; rl_w <- sub(" & ", " &\n", rl)
d_reg[, x := factor(lab_n(group, n_reg), levels = lab_n(rl, n_reg))]
f3b <- pr(d_reg, NULL)
RINGC <- c("0–50 km" = "#1d5aa6", "50–100 km" = "#4f8fdf", "100–200 km" = "#9fc0eb")
d_dec <- th_dec[type == "same"][, `:=`(ringf = factor(c(`50` = "0–50 km", `100` = "50–100 km", `200` = "100–200 km")[as.character(ring)], levels = names(RINGC)),
                                      lagf = factor(c(`90` = "31–90", `180` = "91–180", `365` = "181–365", `730` = "366–730")[as.character(lag)],
                                                    levels = c("31–90", "91–180", "181–365", "366–730")))]
f3c <- ggplot(d_dec, aes(lagf, irr, colour = ringf, shape = ringf)) +
  geom_hline(yintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.6), size = 0.3, linewidth = 0.5, fatten = 2) +
  facet_wrap(~estimand) + ylog + scale_colour_manual(values = RINGC, name = "Distance") + scale_shape_manual(values = c(16, 17, 15), name = "Distance") +
  labs(x = "Days before the focal disaster", y = "Displacement ratio\n(log scale; 95% CI)") + th + theme(legend.position = "top")
# order: overall distance–time profile first (a), then by hazard (b) and region (c)
# Panels b and c share a centred legend below the plots.
fig4 <- free(f3c) / ((f3a | f3b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")) + plot_layout(heights = c(0.95, 1)) +
  plot_annotation(tag_levels = "a") & theme(legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"))
save_fig(fig4, "fig4", 180, 140)   # Figure 4 (falsification is Figure 3)

cp <- read_figure("figS-country", "estimates")
cp[, `:=`(estimand = factor(EST2[estimand], levels = EST2), lab = sprintf("%s (%s)", group, trimws(format(n, big.mark = ","))))]
ord <- cp[estimand == EST2["OLS"] & kind == "Country estimate"][order(irr), lab]
cp[, lab := factor(lab, levels = c(setdiff(ord, grep("^Other", ord, value = TRUE)), grep("^Other", ord, value = TRUE)))]
KC <- c("Country estimate" = LATER, "Shrunk towards the mean" = PRE)
fS <- ggplot(cp, aes(irr, lab, colour = kind)) + geom_vline(xintercept = 1, linewidth = 0.3, colour = INK2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.25, linewidth = 0.45, fatten = 2) +
  facet_wrap(~estimand, scales = "free_x") + scale_x_log10(breaks = ratio_breaks, labels = lab_num) + scale_colour_manual(values = KC, name = NULL) +
  labs(x = "Displacement ratio, preceding disaster of the same type vs none (log scale; 95% CI)", y = NULL) +
  th + theme(legend.position = "top", panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.25))
save_fig(fS, "figS-country", 180, 120)
