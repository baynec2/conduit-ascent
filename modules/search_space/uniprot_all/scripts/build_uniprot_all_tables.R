################################################################################
# uniprot_all: taxonomy and protein tables for the matched accessions
################################################################################
# Writes the four tables every other method writes, restricted to the proteins
# the search matched (see list_uniprot_all_protein_ids.R for why):
#
#   taxonomy.txt                 one row per organism with a matched protein,
#                                from the UMGAP lineage/taxon tables
#   protein_info.txt             every matched accession; the conduit's
#                                `database` slot. Per-taxon protein coverage
#                                metrics are therefore relative to MATCHED
#                                entries, not whole proteomes.
#   detected_protein_info.txt    protein-group members at 1% FDR
#   detected_protein.fasta       their sequences, for eggNOG-mapper
#
# Column layout matches get_protein_info_from_fasta.R and get_taxonomy.R so the
# annotation and build_conduit steps need no special case.
################################################################################
logfile <- snakemake@log[[1]]
zz <- file(logfile, open = "a")
sink(zz, append = TRUE)
sink(zz, type = "message")

snakemake@source("uniprot_all_lib.R")

start_time <- Sys.time()
conduitR::log_with_timestamp("Running build_uniprot_all_tables.R")

out <- snakemake@output
for (p in unlist(out)) dir.create(dirname(p), showWarnings = FALSE, recursive = TRUE)

matched_fasta <- snakemake@input[["matched_fasta"]]
detected_ids <- readr::read_lines(snakemake@input[["detected_ids"]])
detected_ids <- detected_ids[nzchar(detected_ids)]

protein_info <- if (file.size(matched_fasta) > 0) {
  conduitR::extract_fasta_info(matched_fasta)
} else {
  tibble::tibble(protein_id = character(), organism_name = character(),
                 organism_id = integer(), sequence = character())
}
conduitR::log_with_timestamp("%d matched proteins from %d organisms",
                             nrow(protein_info),
                             dplyr::n_distinct(protein_info$organism_id))

lineages <- read_umgap_lineages(snakemake@input[["lineages"]])
taxons <- read_umgap_taxons(snakemake@input[["taxons"]])
taxonomy <- build_taxonomy_from_lineages(protein_info$organism_id, lineages, taxons)

n_no_lineage <- sum(!taxonomy$organism_id %in% lineages$organism_id)
if (n_no_lineage > 0) {
  conduitR::log_with_timestamp(
    "%d organism ids have no lineage in the taxon tables (merged or deleted since the UniProt table was built); their ranks are NA",
    n_no_lineage)
}

protein_info <- dplyr::left_join(protein_info, taxonomy, by = "organism_id")
detected_protein_info <- dplyr::filter(protein_info, protein_id %in% detected_ids)

n_missing <- length(setdiff(detected_ids, protein_info$protein_id))
if (n_missing > 0) {
  warning(sprintf("%d detected accessions are not in the matched FASTA", n_missing))
}

readr::write_delim(taxonomy, out[["taxonomy"]])
readr::write_delim(protein_info, out[["protein_info"]], delim = "\t")
readr::write_tsv(detected_protein_info, out[["detected_protein_info"]])

# Subset the matched FASTA rather than rebuilding records from protein_info, so
# the detected FASTA keeps the original headers (eggNOG-mapper output is keyed
# on the header's first token).
if (file.size(matched_fasta) > 0) {
  sequences <- Biostrings::readAAStringSet(matched_fasta)
  acc <- sub("^[^|]*\\|([^|]+)\\|.*$", "\\1", names(sequences))
  sequences <- sequences[acc %in% detected_protein_info$protein_id]
} else {
  sequences <- Biostrings::AAStringSet()
}
Biostrings::writeXStringSet(sequences, out[["detected_protein_fasta"]])

conduitR::log_with_timestamp(
  "Wrote %d organisms, %d matched and %d detected proteins. Time taken: %.2f minutes",
  nrow(taxonomy), nrow(protein_info), nrow(detected_protein_info),
  as.numeric(difftime(Sys.time(), start_time, units = "mins")))
sink(type = "message")
sink()
close(zz)
