"""Tests for modules/_shared/search_database.py: which FASTA the main search reads."""

from search_database import search_fasta_path, uniprot_all_fasta_path


def _config(method, **extra):
    return {
        "search_space_method": method,
        "run_dir": "experiments/x/runs/r",
        "peptidotyping_resource_dir": "/hdd/pt/",
        **extra,
    }


def test_other_methods_search_the_per_run_database():
    for method in ("ncbi_taxonomy_id", "unipept_peptidotyping", "genomes"):
        assert search_fasta_path(_config(method)) == \
            "experiments/x/runs/r/database_resources/database.fasta"


def test_uniprot_all_defaults_beside_the_uniprot_entry_table():
    assert search_fasta_path(_config("uniprot_all")) == "/hdd/pt/uniprot_all.fasta"


def test_uniprot_all_fasta_key_overrides_the_default():
    cfg = _config("uniprot_all", uniprot_all_fasta="/fast/uniprot_all.fasta")
    assert uniprot_all_fasta_path(cfg) == "/fast/uniprot_all.fasta"
    assert search_fasta_path(cfg) == "/fast/uniprot_all.fasta"


def test_null_override_falls_back_to_the_default():
    cfg = _config("uniprot_all", uniprot_all_fasta=None)
    assert uniprot_all_fasta_path(cfg) == "/hdd/pt/uniprot_all.fasta"
