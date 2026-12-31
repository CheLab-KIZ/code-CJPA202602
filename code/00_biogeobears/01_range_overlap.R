# =============================================================================
# 01_range_overlap.R   Overlap of species distributions with the 14 regions
#
# Kept for documentation. It cannot be run from this repository, because the
# IUCN range polygons may not be redistributed. To run it, place in rerun/input/:
#   regions.shp        the 14 biogeographic regions, equal-area projection, field "Name"
#   AMPHIBIANS_PART1.shp, AMPHIBIANS_PART2.shp   IUCN Red List version 2025-1, https://www.iucnredlist.org
#   gbif_points.csv    cleaned GBIF preserved-specimen records: species, x, y
# Output of the GBIF part: data/range_coding/GBIF_species_biogeo_overlap.csv
# =============================================================================
suppressMessages({library(terra); library(data.table)})
zones <- vect("rerun/input/regions.shp"); zone_names <- sort(unique(zones$Name))
iucn <- project(rbind(vect("rerun/input/AMPHIBIANS_PART1.shp"), vect("rerun/input/AMPHIBIANS_PART2.shp")), zones)
gbif <- fread("rerun/input/gbif_points.csv")

overlap <- function(sp, type) {
  g <- if (type == "IUCN") iucn[iucn$sci_name == sp, ] else
    project(vect(as.data.frame(gbif[species == sp]), geom = c("x", "y"), crs = "EPSG:4326"), zones)
  size <- function(v) if (nrow(v) == 0) 0 else if (type == "IUCN") sum(expanse(v, unit = "km")) else nrow(v)
  r <- as.data.table(setNames(lapply(zone_names, function(z) size(terra::intersect(g, zones[zones$Name == z, ]))), zone_names))
  r[, total := size(g)]; cbind(species = sp, r)
}
fwrite(rbindlist(lapply(unique(gbif$species), overlap, "GBIF")), "rerun/GBIF_species_biogeo_overlap.csv")
fwrite(rbindlist(lapply(unique(iucn$sci_name), overlap, "IUCN")), "rerun/IUCN_species_biogeo_overlap.csv")
