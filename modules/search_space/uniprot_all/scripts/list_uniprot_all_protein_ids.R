################################################################################
# uniprot_all: which UniProt accessions does the conduit need tables for?
################################################################################
# A search of all of UniProtKB cannot tabulate its whole database (protein_info
# for ~200M entries does not fit in R), so the workflow builds its tables only
# for the accessions the search touched. Two lists:
#
#   matched   every accession in Protein.Ids of every reported precursor, plus
#             every 1%-FDR protein group member. add_taxonomy_to_qf() assigns
#             each peptide the LCA of ALL its Protein.Ids; an accession missing
#             from protein_info would turn that LCA into NA, so the tables must
#             cover all of them, not only the protein groups.
#   detected  members of protein groups at PG.Q.Value <= 0.01, the same rule
#             extract_detected_proteins.R applies for every other method. These
#             are the proteins that get annotated.
################################################################################
logfile <- snakemake@log[[1]]
zz <- file(logfile, open = "a")
sink(zz, append = TRUE)
sink(zz, type = "message")

snakemake@source("uniprot_all_lib.R")

start_time <- Sys.time()
conduitR::log_with_timestamp("Running list_uniprot_all_protein_ids.R")

report <- arrow::read_parquet(
  snakemake@input[["diann_parquet"]],
  col_select = c("Protein.Ids", "Protein.Group", "PG.Q.Value")
)
conduitR::log_with_timestamp("Read %d report rows", nrow(report))

detected <- split_protein_ids(report$Protein.Group[report$PG.Q.Value <= 0.01])
matched <- unique(c(split_protein_ids(report$Protein.Ids), detected))

conduitR::log_with_timestamp("%d matched accessions, %d in 1%%-FDR protein groups",
                             length(matched), length(detected))

readr::write_lines(matched, snakemake@output[["matched"]])
readr::write_lines(detected, snakemake@output[["detected"]])

conduitR::log_with_timestamp("Completed list_uniprot_all_protein_ids.R. Time taken: %.2f minutes",
                             as.numeric(difftime(Sys.time(), start_time, units = "mins")))
sink(type = "message")
sink()
close(zz)
