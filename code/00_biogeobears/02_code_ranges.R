# =============================================================================
# 02_code_ranges.R   From overlaps to presence/absence, and to BioGeoBEARS input
#
# Part 1 (needs the output of script 01): a species is scored present in a region
#   that holds at least 20% of its IUCN range area, or at least 5% of its GBIF
#   records; the two sources are then compared species by species. Published
#   result: data/range_coding/GBIF_IUCN_comparison.csv. Disagreements, species
#   without usable data and widespread species were resolved by hand (see the
#   Supplementary Information). The final codes are data/range_coding/species_ranges.csv.
# Part 2 (runs from this repository): writes the BioGeoBEARS geography files
#   from the final codes and compares them with data/phylogeny_ranges/.
# =============================================================================
suppressMessages(library(data.table))
if (!file.exists("code/00_functions.R")) stop("Set the working directory to the repository root first.")
dir.create("rerun/phylogeny_ranges", recursive = TRUE, showWarnings = FALSE)

if (file.exists("rerun/IUCN_species_biogeo_overlap.csv")) {
  code <- function(f, th) { x <- fread(f); z <- setdiff(names(x), c("species", "total")); x[, (z) := lapply(.SD, function(v) as.integer(v / total >= th)), .SDcols = z]; x[, !"total"] }
  g <- code("rerun/GBIF_species_biogeo_overlap.csv", .05); i <- code("rerun/IUCN_species_biogeo_overlap.csv", .20)
  z <- setdiff(names(g), "species"); m <- merge(g, i, by = "species", suffixes = c("_gbif", "_iucn"))
  m[, total_mismatches := rowSums(as.matrix(.SD[, paste0(z, "_gbif"), with = FALSE]) != as.matrix(.SD[, paste0(z, "_iucn"), with = FALSE]))]
  fwrite(m, "rerun/GBIF_IUCN_comparison.csv")
}

s <- fread("data/range_coding/species_ranges.csv"); same <- logical(12)
for (k in 1:12) {
  old <- readLines(sprintf("data/phylogeny_ranges/Clade%d_geo.txt", k)); old <- old[old != ""]
  a <- strsplit(sub(".*\\((.*)\\).*", "\\1", old[1]), " ")[[1]]           # region order of the published file
  x <- s[clade == paste0("Clade", k)]
  new <- c(sprintf("%d %d (%s)", nrow(x), length(a), paste(a, collapse = " ")), paste(x$species, apply(as.matrix(x[, ..a]), 1, paste, collapse = "")))
  writeLines(new, sprintf("rerun/phylogeny_ranges/Clade%d_geo.txt", k)); same[k] <- identical(trimws(gsub("\t", " ", old)), new)
}
cat("geography files identical to the published ones:", sum(same), "of 12\n")
