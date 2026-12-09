# Tests the uniprot_all helpers in
# modules/search_space/uniprot_all/scripts/uniprot_all_lib.R, sourced by the
# rule scripts via snakemake@source().

LIB <- file.path(
  rprojroot::find_root(rprojroot::has_file("Snakefile")),
  "modules/search_space/uniprot_all/scripts/uniprot_all_lib.R"
)
source(LIB)

# One lineage row: taxon id + one value per UMGAP_LINEAGE_RANKS entry.
lineage_row <- function(id, ...) {
  ranks <- list(...)
  row <- stats::setNames(as.list(rep(NA_integer_, length(UMGAP_LINEAGE_RANKS))),
                         UMGAP_LINEAGE_RANKS)
  row[names(ranks)] <- lapply(ranks, as.integer)
  tibble::as_tibble(c(list(organism_id = as.integer(id)), row))
}

ecoli_lineage <- list(domain = 2, kingdom = 3379134, phylum = 1224, class = 1236,
                      order = 91347, family = 543, genus = 561, species = 562)

lineages <- dplyr::bind_rows(
  do.call(lineage_row, c(list(562), ecoli_lineage)),
  do.call(lineage_row, c(list(511145), ecoli_lineage, list(strain = 83333))),
  # Negated id = UMGAP's marker for an invalid taxon; the name still resolves.
  lineage_row(77133, domain = 2, kingdom = -3379134)
)

taxons <- tibble::tibble(
  id = c(2L, 3379134L, 1224L, 1236L, 91347L, 543L, 561L, 562L, 83333L, 511145L, 77133L),
  name = c("Bacteria", "Pseudomonadati", "Pseudomonadota", "Gammaproteobacteria",
           "Enterobacterales", "Enterobacteriaceae", "Escherichia", "Escherichia coli",
           "Escherichia coli K-12", "Escherichia coli str. K-12 substr. MG1655",
           "uncultured bacterium"),
  rank = c("domain", "kingdom", "phylum", "class", "order", "family", "genus",
           "species", "strain", "no rank", "species"),
  parent = NA_integer_, valid = ""
)

testthat::test_that("lineage rank columns match the UMGAP Rank enum", {
  testthat::expect_length(UMGAP_LINEAGE_RANKS, 28)
  testthat::expect_equal(which(UMGAP_LINEAGE_RANKS == "species") + 1L, 25L)
  testthat::expect_equal(which(UMGAP_LINEAGE_RANKS == "strain") + 1L, 27L)
})

testthat::test_that("split_protein_ids splits, dedups and drops empties", {
  testthat::expect_equal(
    split_protein_ids(c("P1;P2", "P2", NA, "", "P3; P4")),
    c("P1", "P2", "P3", "P4")
  )
})

testthat::test_that("a species-rank organism is its own species with no strain", {
  tax <- build_taxonomy_from_lineages(562L, lineages, taxons)
  testthat::expect_equal(names(tax), TAXONOMY_COLUMNS)
  testthat::expect_equal(tax$species, "Escherichia coli")
  testthat::expect_true(is.na(tax$strain))
  testthat::expect_equal(tax$family, "Enterobacteriaceae")
  testthat::expect_equal(tax$domain, "Bacteria")
  testthat::expect_equal(tax$download_info, "uniprot_all")
})

testthat::test_that("below species: species from the lineage, strain is the remainder", {
  tax <- build_taxonomy_from_lineages(511145L, lineages, taxons)
  testthat::expect_equal(tax$species, "Escherichia coli")
  testthat::expect_equal(tax$strain, "str. K-12 substr. MG1655")
})

testthat::test_that("negated (invalid) lineage ids still resolve to names", {
  tax <- build_taxonomy_from_lineages(77133L, lineages, taxons)
  testthat::expect_equal(tax$kingdom, "Pseudomonadati")
  testthat::expect_equal(tax$species, "uncultured bacterium")
})

testthat::test_that("an organism missing from the lineage table keeps its row with NA ranks", {
  tax <- build_taxonomy_from_lineages(c(562L, 999999L, 562L, NA), lineages, taxons)
  testthat::expect_equal(tax$organism_id, c(562L, 999999L))
  testthat::expect_true(is.na(tax$genus[2]))
  testthat::expect_true(is.na(tax$species[2]))
})

testthat::test_that("readers parse the UMGAP formats", {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(paste(c("562", "2", "\\N", "-3379134", rep("\\N", 25)), collapse = "\t"), tmp)
  lin <- read_umgap_lineages(tmp)
  testthat::expect_equal(lin$organism_id, 562L)
  testthat::expect_equal(lin$domain, 2L)
  testthat::expect_true(is.na(lin$realm))
  testthat::expect_equal(lin$kingdom, -3379134L)

  writeLines("562\tEscherichia coli \"K\"\tspecies\t561\t", tmp)
  tx <- read_umgap_taxons(tmp)
  testthat::expect_equal(tx$name, "Escherichia coli \"K\"")
})
