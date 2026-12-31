# =============================================================================
# 01  Count in situ speciation and dispersal events in the stochastic maps
#     (Table S2, Table S3, source data of Fig. 1-3 and Fig. S1)
#
# Dispersal
#   Range expansion along a branch: the regions gained are ONE event. With k
#   source regions and m newly occupied regions, each source-recipient pair
#   gets 1 / (k x m). Date: the time of the change in the stochastic map.
#   Founder event at a node: ONE event, same weights. Date: branch midpoint.
#   Vicariance and subset sympatry are not dispersal.
# In situ speciation
#   A node is one event if both daughters start with the ancestral range
#   (in_situ_speciation or in_situ_speciation_WIDE). The event is shared equally
#   among the k regions of that range, and split equally between the midpoints
#   of the two daughter branches. Nodes with a founder event are not counted
#   again here.
# Only events within (in situ) or between (dispersal) the ten Asian regions are
# used in the tables.
# =============================================================================
source("code/00_functions.R")
z <- read_maps()

# ---- dispersal ---------------------------------------------------------------
split_event <- function(d, from, to, time) {          # one row per source-recipient pair
  a <- strsplit(d[[from]], ""); b <- Map(setdiff, strsplit(d[[to]], ""), a)
  k <- lengths(a); m <- lengths(b)
  r <- rep(seq_len(nrow(d)), k * m)
  data.table(d[r, .(BSMreplicate, Clade, nodeStart, nodeEnd, nodeEndLabel)],
             source = unlist(Map(function(x, y) rep(x, length(y)), a, b)),
             sink   = unlist(Map(function(x, y) rep(y, each = length(x)), a, b)),
             event_time = time[r], weight = 1 / (k * m)[r])
}
ana <- z[grepl("\\bdispersal\\b", transitionAnagType)]
fou <- z[grepl("\\bfounder_event_speciation\\b", transitionCladogType)]
disp <- rbind(cbind(split_event(ana, "rangeStart", "rangeEnd", as.numeric(ana$transitionTime)), type = "range_expansion"),
              cbind(split_event(fou, "rangeAncestor", "rangeStart", (fou$ageStart + fou$ageEnd) / 2), type = "founder_event"))
fwrite(disp, "results/dispersal_events.csv")
d <- disp[source %in% ASIA & sink %in% ASIA]; d[, bin := floor(event_time)]

# ---- in situ speciation --------------------------------------------------------
key <- c("BSMreplicate", "Clade", "nodeStart")
b <- unique(z, by = c(key, "nodeEnd"))                # a branch with several range changes has several rows
b[, in_situ := .N == 2L && all(transitionCladogType %in% c("in_situ_speciation", "in_situ_speciation_WIDE")), by = key]
stopifnot(b[, .N, by = key][, all(N == 2L)])
n <- b[in_situ == TRUE]
s <- strsplit(n$rangeAncestor, ""); k <- lengths(s); r <- rep(seq_len(nrow(n)), k)
ins <- data.table(n[r, .(BSMreplicate, Clade, nodeStart, nodeEnd)], region = unlist(s),
                  event_time = ((n$ageStart + n$ageEnd) / 2)[r], weight = (0.5 / k)[r])
fwrite(ins, "results/in_situ_events.csv")
e <- ins[region %in% ASIA]; e[, bin := floor(event_time)]

# ---- totals per map (Fig. S1) ----------------------------------------------------
per_map <- merge(e[, .(in_situ_speciation = sum(weight)), by = BSMreplicate],
                 d[, .(dispersal = sum(weight)), by = BSMreplicate])
per_map[, total := in_situ_speciation + dispersal]
fwrite(per_map, "results/events_per_map.csv")

# ---- by region (Fig. 1) ------------------------------------------------------------
reg <- Reduce(function(x, y) merge(x, y, by = "region"), list(
  e[, .(in_situ = sum(weight) / NMAP), by = region],
  d[, .(immigration = sum(weight) / NMAP), by = .(region = sink)],
  d[, .(emigration = sum(weight) / NMAP), by = .(region = source)]))
reg[, `:=`(in_situ_pct_of_Asia = 100 * in_situ / sum(in_situ),
           dispersal_pct_of_Asia = 100 * (immigration + emigration) / sum(immigration + emigration),
           in_situ_share_of_accumulation = 100 * in_situ / (in_situ + immigration))]
fwrite(reg, "results/events_by_region.csv")

# ---- through time, 1-Myr bins (Fig. 2) -----------------------------------------------
g <- CJ(bin = 0:65, region = ASIA)
add <- function(g, x, nm) { g <- merge(g, x, by = c("bin", "region"), all.x = TRUE); set(g, which(is.na(g[[nm]])), nm, 0); g }
g <- add(g, e[, .(in_situ = sum(weight) / NMAP), by = .(bin, region)], "in_situ")
g <- add(g, d[, .(emigration = sum(weight) / NMAP), by = .(bin, region = source)], "emigration")
g <- add(g, d[, .(immigration = sum(weight) / NMAP), by = .(bin, region = sink)], "immigration")
fwrite(g, "results/events_per_Myr_by_region.csv")

# ---- by family (Table S2) ---------------------------------------------------------------
t2 <- data.table(Clade = names(FAMILY), family = FAMILY)
f <- function(x, nm) { x <- setNames(x, c("Clade", nm)); y <- merge(t2, x, by = "Clade", all.x = TRUE, sort = FALSE); y[is.na(get(nm)), (nm) := 0]; y }
t2 <- f(d[source == "I" & sink %in% NORTH, sum(weight) / NMAP, by = Clade], "upstream")
t2 <- f(d[source == "I" & sink %in% SOUTH, sum(weight) / NMAP, by = Clade], "downstream")
t2 <- f(e[, sum(weight) / NMAP, by = Clade], "in_situ_total")
t2 <- f(e[region == "I", sum(weight) / NMAP, by = Clade], "in_situ_Indochina")
t2 <- rbind(t2, data.table(Clade = "", family = "Total", t2[, lapply(.SD, sum), .SDcols = 3:6]))
t2[, upstream_pct := 100 * upstream / (upstream + downstream)]
fwrite(t2, "results/Table_S2_events_by_family.csv")

# ---- region x region matrices (Table S3, Fig. 3): rows = source, columns = recipient ----
# Events are assigned by 1-Myr bin. The Miocene / Plio-Pleistocene boundary (5.3 Ma)
# falls inside the 5-6 Ma bin, which is assigned to the Plio-Pleistocene.
period <- list(Paleogene = c(23, Inf), Miocene = c(6, 23), Plio_Pleistocene = c(0, 6), Total = c(0, Inf))
for (p in names(period)) {
  w <- period[[p]]
  m <- matrix(0, 10, 10, dimnames = list(ASIA, ASIA))
  x <- d[bin >= w[1] & bin < w[2], .(v = sum(weight) / NMAP), by = .(source, sink)]; m[cbind(x$source, x$sink)] <- x$v
  x <- e[bin >= w[1] & bin < w[2], .(v = sum(weight) / NMAP), by = region]; m[cbind(x$region, x$region)] <- x$v
  write.csv(round(m, 6), sprintf("results/Table_S3_matrix_%s.csv", p))
}

r <- function(x) sprintf("%.1f (range %.0f-%.0f)", mean(x), min(x), max(x))
cat("in situ speciation:", r(per_map$in_situ_speciation), "\ndispersal:         ", r(per_map$dispersal),
    "\nall events:        ", r(per_map$total), sprintf("\nin situ share:      %.1f%%\n",
    100 * mean(per_map$in_situ_speciation) / mean(per_map$total)))
print(reg[order(-in_situ)], digits = 3); print(t2, digits = 3)
