#!/usr/bin/env Rscript

# Percent of passing HMP samples at each body site in which a species was observed.
# Observation is a Bracken species count greater than zero. That is the same rule
# as a relative abundance greater than zero, because the count matrix stores
# absent species as zero.
#
# Run from any working directory:
#   Rscript workflows/export/species_prevalence_by_body_site.R

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) == 1) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg)))
  root <- normalizePath(file.path(script_dir, "..", ".."))
} else {
  root <- getwd()
}

samples_path <- file.path(root, "datasets", "hmp1", "samples.tsv")
counts_path <- file.path(root, "releases", "hmp1", "exotic-002", "bracken_species_counts.tsv")
out_path <- file.path(root, "releases", "hmp1", "exotic-002", "species_prevalence_by_body_site.tsv")

old_collate <- Sys.getlocale("LC_COLLATE")
invisible(Sys.setlocale("LC_COLLATE", "C"))
on.exit(invisible(Sys.setlocale("LC_COLLATE", old_collate)), add = TRUE)

samples <- read.delim(
  samples_path,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)
passing <- samples[samples$matrix_column == "yes", c("sample_id", "body_site")]
site_by_sample <- setNames(passing$body_site, passing$sample_id)

counts <- read.delim(
  counts_path,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)
sample_ids <- names(counts)[-(1:2)]
missing <- sample_ids[!sample_ids %in% names(site_by_sample)]
if (length(missing) > 0) {
  stop(
    length(missing),
    " matrix samples have no body_site in datasets/hmp1/samples.tsv: ",
    paste(head(missing, 3), collapse = ", ")
  )
}

sites <- unname(site_by_sample[sample_ids])
site_n <- table(sites)
site_order <- names(site_n)[order(-as.integer(site_n), names(site_n))]
denoms <- as.integer(site_n[site_order])

values <- as.matrix(counts[, sample_ids, drop = FALSE])
storage.mode(values) <- "numeric"
present <- values > 0
present[is.na(present)] <- FALSE

prevalence <- vapply(site_order, function(site) {
  cols <- which(sites == site)
  100 * rowSums(present[, cols, drop = FALSE]) / length(cols)
}, numeric(nrow(counts)))

species_order <- order(tolower(counts$species_name), as.numeric(counts$taxonomy_id))
prevalence <- prevalence[species_order, , drop = FALSE]
formatted <- formatC(prevalence, format = "f", digits = 2)
dim(formatted) <- dim(prevalence)

result <- data.frame(
  species_name = counts$species_name[species_order],
  taxonomy_id = counts$taxonomy_id[species_order],
  formatted,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
names(result)[-(1:2)] <- sprintf("%s (n=%d)", site_order, denoms)

write.table(
  result,
  out_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE,
  eol = "\n",
  fileEncoding = "UTF-8"
)

message(
  "Wrote ", nrow(result), " species x ", length(site_order),
  " body sites to ", out_path
)
