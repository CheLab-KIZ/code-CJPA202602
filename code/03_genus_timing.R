# =============================================================================
# 03  Timing of upstream and downstream emigration within genera (Fig. S3)
# A branch belongs to a genus if all its descendants do; branches whose
# descendants span several genera are left out.
# =============================================================================
source("code/00_functions.R")
suppressMessages({library(ggplot2); library(ggrepel)})
z <- read_maps()
b <- unique(z[BSMreplicate == 1], by = c("Clade", "nodeEnd"))
b[, `:=`(par = paste(Clade, nodeStart), nod = paste(Clade, nodeEnd))]
genus <- setNames(rep(NA_character_, nrow(b)), b$nod)
tip <- !grepl("^inNode", b$nodeEndLabel) & b$nodeEndLabel != ""
genus[b$nod[tip]] <- sub("_.*", "", b$nodeEndLabel[tip])
kids <- split(b$nod, b$par)
up <- setNames(b$par, b$nod)
depth <- sapply(b$nod, function(x) { k <- 0; while (x %in% b$nod) { x <- up[[x]]; k <- k + 1 }; k })
for (x in b$nod[order(-depth)]) if (!is.null(kids[[x]])) {      # from the tips towards the root
  g <- unique(genus[kids[[x]]]); genus[x] <- if (length(g) == 1) g else NA
}
ev <- emigration_from_indochina()
ev[, genus := unname(genus[paste(Clade, nodeEnd)])]
cat(sprintf("events assigned to a genus: %.1f%%\n", 100 * ev[!is.na(genus), sum(weight)] / ev[, sum(weight)]))
ev <- ev[!is.na(genus)]

REV <- fread("results/reversal_age_per_map.csv")[, quantile(age50, c(.5, .025, .975))]
wq <- function(x, w, p) {                                          # weighted quantile
  if (!length(x)) return(NA_real_); if (length(unique(x)) == 1) return(x[1])
  o <- order(x); approx(cumsum(w[o]) / sum(w), x[o], xout = p, rule = 2, ties = "ordered")$y
}
s <- ev[, {n <- north == 1; f <- function(k, p) wq(event_time[k], weight[k], p)
  .(upstream = sum(weight[n]) / NMAP, downstream = sum(weight[!n]) / NMAP,
    up_median = f(n, .5), up_p10 = f(n, .1), up_p90 = f(n, .9),
    down_median = f(!n, .5), down_p10 = f(!n, .1), down_p90 = f(!n, .9),
    upstream_after_reversal = sum(weight[n & event_time < REV[1]]) / sum(weight[n]))}, by = .(Clade, genus)]
s[, family := FAMILY[Clade]]; setorder(s, -upstream)
fwrite(s, "results/genus_emigration_summary.csv")

g <- s[upstream >= .5]; both <- g[downstream > 0]
wt <- suppressWarnings(wilcox.test(both$up_median, both$down_median, paired = TRUE))
cat(sprintf("genera with at least 0.5 upstream events per map: %d; median upstream age after the reversal in %d\n",
            nrow(g), sum(g$up_median < REV[1])))
cat(sprintf("genera that moved both ways: %d; upstream younger than downstream in %d; paired Wilcoxon p = %.4f\n",
            nrow(both), sum(both$up_median < both$down_median), wt$p.value))

d <- rbind(both[order(-up_median), .(genus, dir = "north", mid = up_median, lo = up_p10, hi = up_p90, rank = .I)],
           both[order(-down_median), .(genus, dir = "south", mid = down_median, lo = down_p10, hi = down_p90, rank = .I)])
gap <- dcast(d, rank ~ dir, value.var = "mid")
p <- ggplot(d, aes(mid, rank, colour = dir)) +
  annotate("rect", xmin = REV[2], xmax = REV[3], ymin = -Inf, ymax = Inf, fill = "grey87", alpha = .9) +
  geom_vline(xintercept = REV[1], linetype = "22", colour = "grey30", linewidth = .4) +
  geom_segment(data = gap, aes(x = south, xend = north, y = rank, yend = rank), inherit.aes = FALSE, colour = "grey60", linewidth = 2.4, alpha = .25) +
  geom_segment(aes(x = lo, xend = hi, yend = rank), linewidth = .35, alpha = .3) +
  geom_line(linewidth = .8) + geom_point(size = 2) +
  geom_text_repel(aes(label = genus), fontface = "italic", size = 2.1, segment.size = .2, segment.alpha = .5, min.segment.length = .15,
                  direction = "y", box.padding = .18, point.padding = .12, nudge_x = ifelse(d$dir == "north", -2.5, 2.5), seed = 1, show.legend = FALSE) +
  scale_colour_manual(values = c(north = "#2166AC", south = "#B2182B"), name = NULL,
                      labels = c(north = "Upstream  I to C/D/H", south = "Downstream  I to T/S/B/P")) +
  scale_y_reverse(breaks = 1:15, expand = expansion(add = .8)) +
  scale_x_reverse(breaks = seq(0, 45, 5), limits = c(48, -5), expand = expansion(mult = .01)) +
  labs(x = "Age (Ma)", y = "Rank within direction") + theme_classic(base_size = 8) + theme(legend.position = "top")
ggsave("results/figures/Fig_S3.pdf", p, width = 17, height = 13, units = "cm", device = cairo_pdf)
