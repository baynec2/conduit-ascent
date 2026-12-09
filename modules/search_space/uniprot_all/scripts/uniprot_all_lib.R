################################################################################
# Pure helpers for the uniprot_all method. No snakemake@ globals, so the
# testthat suite (tests/scripts/testthat/test-uniprot_all_lib.R) can source this
# file directly; the rule scripts load it with snakemake@source().
################################################################################

# Column order of UMGAP's lineages.tsv.lz4 after the leading taxon id: every
# rank of the Rank enum in rust-utils/ncbi/src/lib.rs except "no rank", in enum
# order. Checked against E. coli K-12 MG1655 (511145): species (562) in column
# 25, strain (83333) in column 27.
UMGAP_LINEAGE_RANKS <- c(
  "domain", "realm", "kingdom", "subkingdom", "superphylum", "phylum",
  "subphylum", "superclass", "class", "subclass", "superorder", "order",
  "suborder", "infraorder", "superfamily", "family", "subfamily", "tribe",
  "subtribe", "genus", "subgenus", "species_group", "species_subgroup",
  "species", "subspecies", "strain", "varietas", "forma"
)

# Ranks taxonomy.txt carries, matching conduitR::get_ncbi_taxonomy().
TAXONOMY_RANKS <- c("domain", "kingdom", "phylum", "class", "order",
                    "family", "genus")

TAXONOMY_COLUMNS <- c("organism_id", TAXONOMY_RANKS, "species", "strain",
                      "proteome_id", "proteome_type", "download_info")

# Accessions from DIA-NN's semicolon-joined protein columns, e.g.
# "P0A7V0;P0A7V1" -> c("P0A7V0", "P0A7V1"). Unique, empties dropped.
split_protein_ids <- function(x) {
  ids <- unlist(strsplit(as.character(x[!is.na(x)]), ";", fixed = TRUE))
  ids <- trimws(ids)
  unique(ids[nzchar(ids)])
}

# Reads a lineage table written by lineage rows of lineages.tsv.lz4: taxon id
# then one column per UMGAP_LINEAGE_RANKS entry, "\N" for an empty rank.
read_umgap_lineages <- function(path) {
  readr::read_tsv(
    path,
    col_names = c("organism_id", UMGAP_LINEAGE_RANKS),
    col_types = readr::cols(.default = readr::col_integer()),
    na = c("\\N", "")
  )
}

# Reads taxons.tsv rows: id, name, rank, parent, valid flag.
read_umgap_taxons <- function(path) {
  readr::read_tsv(
    path,
    col_names = c("id", "name", "rank", "parent", "valid"),
    col_types = readr::cols(
      id = readr::col_integer(), name = readr::col_character(),
      rank = readr::col_character(), parent = readr::col_integer(),
      valid = readr::col_character()
    ),
    quote = "",
    na = character()
  )
}

# taxonomy.txt rows for `organism_ids`, built from the UMGAP lineage and taxon
# tables instead of the NCBI API: the tables are already on disk, describe the
# same NCBI snapshot the UniProt entries were assigned against, and a full-
# UniProt search can match thousands of organisms, which the per-id NCBI API
# lookup in get_ncbi_taxonomy() would take hours to resolve.
#
# species/strain follow get_ncbi_taxonomy(): an organism at species rank is its
# own species with no strain; below species, species is the species-rank
# ancestor and strain is the organism's own name with the species prefix
# removed (kept whole when it is not a clean prefix); with no species-rank
# ancestor, species is the organism's own name. UMGAP stores an invalid taxon
# as its negated id; the name is looked up by absolute id either way.
build_taxonomy_from_lineages <- function(organism_ids, lineages, taxons,
                                         download_info = "uniprot_all") {
  organism_ids <- unique(as.integer(organism_ids[!is.na(organism_ids)]))
  name_of <- function(ids) taxons$name[match(abs(ids), taxons$id)]

  lin <- lineages[match(organism_ids, lineages$organism_id), , drop = FALSE]
  lin$organism_id <- organism_ids

  own_name <- name_of(organism_ids)
  own_rank <- taxons$rank[match(organism_ids, taxons$id)]
  lineage_species <- name_of(lin$species)

  species <- ifelse(
    !is.na(own_rank) & own_rank == "species", own_name,
    ifelse(!is.na(lineage_species), lineage_species, own_name)
  )
  strain_full <- ifelse(
    !is.na(lineage_species) & startsWith(own_name, paste0(lineage_species, " ")),
    trimws(substring(own_name, nchar(lineage_species) + 2L)),
    own_name
  )
  strain <- ifelse(
    (!is.na(own_rank) & own_rank == "species") | is.na(lineage_species),
    NA_character_,
    strain_full
  )

  out <- tibble::tibble(organism_id = organism_ids)
  for (rank in TAXONOMY_RANKS) {
    out[[rank]] <- name_of(lin[[rank]])
  }
  out$species <- species
  out$strain <- strain
  out$proteome_id <- NA_character_
  out$proteome_type <- NA_character_
  out$download_info <- download_info
  out[, TAXONOMY_COLUMNS]
}
