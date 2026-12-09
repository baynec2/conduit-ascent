"""Where the main DIA-NN search reads its protein database from.

Every search-space method writes a per-run FASTA to
``{run_dir}/database_resources/database.fasta``, with one exception:
``uniprot_all`` searches all of UniProtKB, a ~100 GB FASTA that is identical
for every run and lives once, next to the UMGAP resources it is built from.
Copying it into each run directory would cost ~100 GB per run, and symlinking
it would hide the storage layout behind the repo tree, so the rules that read
the search database ask this module for its path instead of hard-coding it.

Plain Python with no Snakemake imports, so it is importable from every module
(Snakemake modules do not share helpers) and from tests.
"""

import os

UNIPROT_ALL_METHOD = "uniprot_all"


def uniprot_all_fasta_path(config):
    """Path of the shared all-of-UniProtKB FASTA.

    ``uniprot_all_fasta`` in the config overrides the default, which sits in
    ``peptidotyping_resource_dir`` beside ``uniprot_entries.tsv.lz4`` — the
    table it is built from — so both always describe the same UniProt release.
    """
    explicit = config.get("uniprot_all_fasta")
    if explicit:
        return explicit
    return os.path.join(config["peptidotyping_resource_dir"], "uniprot_all.fasta")


def search_fasta_path(config):
    """FASTA the main DIA-NN search and the empty-database check read."""
    if config.get("search_space_method") == UNIPROT_ALL_METHOD:
        return uniprot_all_fasta_path(config)
    return os.path.join(config["run_dir"], "database_resources", "database.fasta")
