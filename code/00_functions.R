# Shared definitions. Run every script from the repository root, e.g.
#   Rscript code/01_count_events.R
suppressMessages(library(data.table))
if (!file.exists("code/00_functions.R")) stop("Set the working directory to the repository root first.")
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

ASIA  <- c("A","B","C","D","H","I","J","P","S","T")   # the ten tropical-subtropical Asian regions
NORTH <- c("C","D","H")                               # upstream (northward) recipients of Indochina
SOUTH <- c("T","S","B","P")                           # downstream (southward) recipients of Indochina
NMAP  <- 100                                          # number of biogeographic stochastic maps
MAXAGE <- 45                                          # Ma; older emigration events are too few to fit
FAMILY <- c("Bombinatoridae","Megophryidae","Bufonidae","Hylidae","Microhylidae","Ceratobatrachidae",
            "Dicroglossidae","Ranidae","Rhacophoridae","Micrixalidae","Nyctibatrachidae","Ranixalidae")
names(FAMILY) <- paste0("Clade", 1:12)
REGION <- c(A = "India", B = "Borneo", C = "Southern China", D = "Hengduan Mountains", H = "Himalaya",
            I = "Indochina", J = "Japan", P = "Philippines", S = "Sumatra-Java", T = "Thai-Malay Peninsula")

# one row per branch, per range change along that branch, per stochastic map
read_maps <- function() {
  z <- as.data.table(read.csv(gzfile("data/stochastic_maps/all_transitions_by_branch.csv.gz"), encoding = "UTF-8"))
  stopifnot(uniqueN(z$BSMreplicate) == NMAP)
  z
}

# age at which P(upstream) = 0.5 in a logistic regression of direction on event age,
# one unweighted row per source-recipient record, one fit per stochastic map
reversal_age <- function(d) {
  m <- suppressWarnings(glm(north ~ event_time, family = binomial, data = d))
  a <- -coef(m)[[1]] / coef(m)[[2]]
  if (is.finite(a) && a > 0 && a < MAXAGE) a else NA_real_
}
emigration_from_indochina <- function() {
  d <- fread("results/dispersal_events.csv")
  d <- d[source == "I" & sink %in% c(NORTH, SOUTH) & event_time >= 0 & event_time < MAXAGE]
  d[, north := as.integer(sink %in% NORTH)][]
}
