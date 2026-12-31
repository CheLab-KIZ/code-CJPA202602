# =============================================================================
# 02  When did emigration from Indochina turn from downstream to upstream?
#     (reversal age, family jackknife, source data of Fig. 4A and Fig. S6)
# Upstream = C, D, H. Downstream = T, S, B, P. India and Japan are left out.
# =============================================================================
source("code/00_functions.R")
ev <- emigration_from_indochina()

per <- ev[, .(age50 = reversal_age(.SD), n_records = .N), by = BSMreplicate][order(BSMreplicate)]
fwrite(per, "results/reversal_age_per_map.csv")
q <- quantile(per$age50, c(.5, .025, .975), na.rm = TRUE)
cat(sprintf("reversal age: median %.2f Ma, 95%% interval %.2f-%.2f, %d maps\n", q[1], q[2], q[3], sum(!is.na(per$age50))))

# leave out one family at a time
jack <- rbindlist(lapply(c("none", intersect(names(FAMILY), unique(ev$Clade))), function(cl) {
  a <- ev[Clade != cl, .(a = reversal_age(.SD)), by = BSMreplicate]$a
  data.table(excluded = cl, family = if (cl == "none") "none" else FAMILY[[cl]], reversal_age_Ma = median(a, na.rm = TRUE))
}))
jack[, shift_Myr := reversal_age_Ma - reversal_age_Ma[1]]
fwrite(jack, "results/reversal_age_jackknife.csv"); print(jack, digits = 4)

# proportion of emigration directed upstream (Fig. 4A): weighted events per 1-Myr bin,
# 5-bin centered mean within each map, then median and 2.5-97.5% across maps;
# bins with fewer than 0.5 events per Myr are not drawn
g <- CJ(BSMreplicate = 1:NMAP, bin = 0:(MAXAGE - 1))
x <- ev[, .(N = sum(weight * north), S = sum(weight * (1 - north))), by = .(BSMreplicate, bin = floor(event_time))]
g <- merge(g, x, by = c("BSMreplicate", "bin"), all.x = TRUE); setnafill(g, fill = 0, cols = c("N", "S"))
sm5 <- function(v) sapply(seq_along(v), function(i) mean(v[max(1, i - 2):min(length(v), i + 2)]))
g[, `:=`(Ns = sm5(N), Ss = sm5(S)), by = BSMreplicate]
g[, p := fifelse(Ns + Ss > 0, Ns / (Ns + Ss), NA_real_)]
p <- g[, .(age_Ma = bin + .5, median = median(p, na.rm = TRUE), low = quantile(p, .025, na.rm = TRUE),
           high = quantile(p, .975, na.rm = TRUE), events_per_Myr = mean(Ns + Ss)), by = bin][events_per_Myr >= .5]
fwrite(p, "results/proportion_upstream_through_time.csv")
