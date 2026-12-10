"""Tests for modules/search_space/uniprot_hapiid/scripts/report_selection_coverage.py.
Targets the pure transforms `coverage_table` and `ox_of`."""

import math

import report_selection_coverage as rsc


def test_counts_spectra_whose_peptide_is_in_the_species_proteins():
    out = rsc.coverage_table(
        selected=[("562", "Escherichia coli")],
        taxon2spectrum={"562": ["r1||A", "r1||B", "r1||C"]},
        spectrum2peptide={"r1||A": "PEPTIDEK", "r1||B": "OTHERPEPR", "r1||C": "MISSINGK"},
        species_proteins={"562": ["MAPEPTIDEKLL", "GGOTHERPEPRS"]},
    )
    row = out.iloc[0]
    assert row.spectra_credited == 3
    assert row.spectra_in_database == 2
    assert row.pct_in_database == 66.7
    assert row.database_proteins == 2


def test_peptide_spanning_two_proteins_does_not_count():
    # Proteins are joined with a newline, so a peptide cannot match across the
    # end of one protein and the start of the next.
    out = rsc.coverage_table(
        selected=[("562", "Escherichia coli")],
        taxon2spectrum={"562": ["r1||A"]},
        spectrum2peptide={"r1||A": "ENDSTART"},
        species_proteins={"562": ["XXEND", "STARTYY"]},
    )
    assert out.iloc[0].spectra_in_database == 0


def test_only_that_species_proteins_count():
    out = rsc.coverage_table(
        selected=[("562", "Escherichia coli"), ("820", "Bacteroides uniformis")],
        taxon2spectrum={"562": ["r1||A"], "820": ["r1||A"]},
        spectrum2peptide={"r1||A": "PEPTIDEK"},
        species_proteins={"562": ["MAPEPTIDEK"]},
    )
    assert list(out.spectra_in_database) == [1, 0]
    assert list(out.database_proteins) == [1, 0]


def test_species_with_no_spectra_reports_nan_pct():
    out = rsc.coverage_table(
        selected=[("562", "Escherichia coli")],
        taxon2spectrum={},
        spectrum2peptide={},
        species_proteins={},
    )
    assert out.iloc[0].spectra_credited == 0
    assert math.isnan(out.iloc[0].pct_in_database)


def test_ox_of_reads_the_ox_field():
    assert rsc.ox_of("sp|P0A7V0|RS2_ECOLI 30S ribosomal protein S2 OS=Escherichia coli OX=83333 GN=rpsB") == "83333"
    assert rsc.ox_of("tr|X|Y no taxon here") is None
