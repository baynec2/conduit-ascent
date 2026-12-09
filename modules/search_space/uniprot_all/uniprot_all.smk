################################################################################
# uniprot_all search space module
################################################################################
# Searches all of UniProtKB (SwissProt + TrEMBL) with no search-space
# reduction. It is the unreduced baseline the UniProt-based selection methods
# (unipept_peptidotyping, unipept_hapiid) are measured against, in the way
# `genomes` is the unreduced baseline for hapiid / genome_peptidotyping.
#
# The FASTA is built from uniprot_entries.tsv.lz4, the entry table the UMGAP
# index build already downloads, so this method searches exactly the UniProt
# release the peptidotyping methods select from (see relnotes.txt beside it).
# It is shared by every run, like the UMGAP index, and is ~100 GB.
#
# The main search must run in InfinDIA mode: a predicted spectral library for
# all of UniProt is not buildable. DIA-NN's InfinDIA still loads every protein
# into memory (DIA-NN README, "InfinDIA"), so expect a host with several
# hundred GB of RAM.
#
# Nothing downstream can tabulate ~200M proteins, so after the search the
# module builds taxonomy.txt, protein_info.txt and the detected-protein
# resources from only the accessions the search matched. It therefore replaces
# get_protein_info_from_fasta (database_processing) and
# extract_detected_proteins (diann); the Snakefile excludes those two rules for
# this method.
#
# Rule graph:
#   build_uniprot_all_fasta            (shared; entries + taxon names -> FASTA)
#        |
#   [diann] run_diann_monolithic        (InfinDIA against the shared FASTA)
#        |
#   list_uniprot_all_protein_ids        (report -> matched / detected accessions)
#        |
#   extract_uniprot_all_matched_entries (stream FASTA + lineage tables)
#        |
#   build_uniprot_all_tables            (taxonomy, protein_info, detected_*)
################################################################################

import os
import sys

sys.path.insert(0, os.path.join(workflow.basedir, "modules", "_shared"))
from search_database import uniprot_all_fasta_path

RUN_DIR = config["run_dir"]
PT_RES = config["peptidotyping_resource_dir"]
UNIPROT_ALL_FASTA = uniprot_all_fasta_path(config)

DB_RES = os.path.join(RUN_DIR, "database_resources")
UA_OUT = os.path.join(DB_RES, "uniprot_all")
DETECTED = os.path.join(DB_RES, "detected_protein_resources")
UA_SCRIPTS = os.path.join(workflow.basedir, "modules/search_space/uniprot_all/scripts")

################################################################################
# Building the all-of-UniProtKB FASTA (shared across runs)
################################################################################
rule build_uniprot_all_fasta:
    input:
        # ancient(): these are rebuilt for unrelated reasons (the taxon tables
        # whenever a peptidotyping job fails; see unipept_resources.smk), and a
        # newer mtime must not trigger rewriting a ~100 GB FASTA whose content
        # depends on the UniProt release, not on when the tables were touched.
        # Delete the FASTA to rebuild it after a new UniProt download.
        entries = ancient(os.path.join(PT_RES, "uniprot_entries.tsv.lz4")),
        taxons  = ancient(os.path.join(PT_RES, "taxons.tsv.lz4"))
    output:
        fasta = UNIPROT_ALL_FASTA
    params:
        awk = os.path.join(UA_SCRIPTS, "entries_to_fasta.awk")
    benchmark: os.path.join(PT_RES, "benchmarks/build_uniprot_all_fasta.tsv")
    log: os.path.join(PT_RES, "logs/build_uniprot_all_fasta.log")
    # lz4 + awk; the umgap image has both (conduitr has no lz4).
    container: config["containers"]["umgap"]
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log}) $(dirname {output.fasta})
        # Write beside the target and rename, so an interrupted build never
        # leaves a truncated FASTA that looks complete.
        tmp={output.fasta}.partial
        awk -F'\t' -f {params.awk} \
            <(lz4 -dc {input.taxons}) \
            <(lz4 -dc {input.entries}) \
            > "$tmp" 2> {log}
        mv "$tmp" {output.fasta}
        """

################################################################################
# Tables for the proteins the search matched
################################################################################
rule list_uniprot_all_protein_ids:
    input:
        diann_parquet = os.path.join(RUN_DIR, "diann_output/diann.parquet"),
        report_schema_check = os.path.join(RUN_DIR, "logs/diann/report_schema_check.json")
    output:
        matched  = os.path.join(UA_OUT, "matched_protein_ids.txt"),
        detected = os.path.join(UA_OUT, "detected_protein_ids.txt")
    log: os.path.join(RUN_DIR, "logs/search_space/uniprot_all/list_uniprot_all_protein_ids.log")
    container: config["containers"]["conduitr"]
    script:
        "scripts/list_uniprot_all_protein_ids.R"

rule extract_uniprot_all_matched_entries:
    input:
        matched  = os.path.join(UA_OUT, "matched_protein_ids.txt"),
        fasta    = UNIPROT_ALL_FASTA,
        lineages = ancient(os.path.join(PT_RES, "lineages.tsv.lz4")),
        taxons   = ancient(os.path.join(PT_RES, "taxons.tsv.lz4"))
    output:
        fasta    = os.path.join(UA_OUT, "matched_proteins.fasta"),
        lineages = os.path.join(UA_OUT, "matched_lineages.tsv"),
        taxons   = os.path.join(UA_OUT, "matched_taxons.tsv")
    params:
        select_fasta  = os.path.join(UA_SCRIPTS, "select_fasta_by_accession.awk"),
        select_rows   = os.path.join(UA_SCRIPTS, "select_rows_by_id.awk"),
        lineage_ids   = os.path.join(UA_SCRIPTS, "lineage_taxon_ids.awk"),
        taxids        = os.path.join(UA_OUT, "matched_taxon_ids.txt"),
        lineage_taxids = os.path.join(UA_OUT, "matched_lineage_taxon_ids.txt")
    benchmark: os.path.join(RUN_DIR, "benchmarks/search_space/uniprot_all/extract_uniprot_all_matched_entries.tsv")
    log: os.path.join(RUN_DIR, "logs/search_space/uniprot_all/extract_uniprot_all_matched_entries.log")
    container: config["containers"]["umgap"]
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        # One streaming pass over the ~100 GB FASTA.
        awk -f {params.select_fasta} {input.matched} {input.fasta} \
            > {output.fasta} 2> {log}
        # Organisms of the matched proteins, then their lineages, then the
        # names of every taxon in those lineages.
        {{ grep -o 'OX=[0-9]*' {output.fasta} || true; }} | cut -c4- | sort -u > {params.taxids}
        lz4 -dc {input.lineages} | awk -F'\t' -f {params.select_rows} {params.taxids} - \
            > {output.lineages}
        {{ cat {params.taxids}; awk -F'\t' -f {params.lineage_ids} {output.lineages}; }} \
            | sort -u > {params.lineage_taxids}
        lz4 -dc {input.taxons} | awk -F'\t' -f {params.select_rows} {params.lineage_taxids} - \
            > {output.taxons}
        echo "$(wc -l < {params.taxids}) organisms, $(wc -l < {output.taxons}) taxa named" >> {log}
        """

rule build_uniprot_all_tables:
    input:
        matched_fasta = os.path.join(UA_OUT, "matched_proteins.fasta"),
        detected_ids  = os.path.join(UA_OUT, "detected_protein_ids.txt"),
        lineages      = os.path.join(UA_OUT, "matched_lineages.tsv"),
        taxons        = os.path.join(UA_OUT, "matched_taxons.tsv")
    output:
        taxonomy               = os.path.join(DB_RES, "taxonomy.txt"),
        protein_info           = os.path.join(DB_RES, "protein_info.txt"),
        detected_protein_info  = os.path.join(DETECTED, "detected_protein_info.txt"),
        detected_protein_fasta = os.path.join(DETECTED, "detected_protein.fasta")
    log: os.path.join(RUN_DIR, "logs/search_space/uniprot_all/build_uniprot_all_tables.log")
    container: config["containers"]["conduitr"]
    script:
        "scripts/build_uniprot_all_tables.R"
