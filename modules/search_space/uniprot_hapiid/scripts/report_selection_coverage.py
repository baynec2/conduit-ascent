#!/usr/bin/env python3
"""
report_selection_coverage.py

For each species uniprot_hapiid selected, how much of its profiling evidence
the search database can still explain.

The selection credits a species with every spectrum that matched any of its
strains' marker proteins, but the search database holds one proteome per
species (chosen by the ncbi_taxonomy workflow, see uniprot_hapiid.smk step 5).
A spectrum counts as covered when its peptide sequence occurs in one of that
species' proteins in database.fasta. Proteins are assigned to species by their
OX= taxon, rolled up to species with the same lineage table the selection used.

Output columns: taxid, taxon_name, spectra_credited, spectra_in_database,
pct_in_database, database_proteins (that species' proteins in database.fasta).
"""

import json
import os
import subprocess

import pandas as pd

SPECIES_COL = 24  # 0-based column of the species rank in lineages.tsv


def read_fasta(path):
    """Yield (header, sequence) pairs."""
    header, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq)
                header, seq = line[1:], []
            else:
                seq.append(line)
    if header is not None:
        yield header, "".join(seq)


def ox_of(header):
    for field in header.split():
        if field.startswith("OX="):
            return field[3:]
    return None


def species_of_taxa(lineages_lz4, taxa):
    """Map each taxid in `taxa` to its species taxid (None if it has none)."""
    out = {}
    proc = subprocess.Popen(["lz4", "-dc", lineages_lz4], stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        tid = line.split("\t", 1)[0]
        if tid not in taxa:
            continue
        sp = line.rstrip("\n").split("\t")[SPECIES_COL].lstrip("-")
        out[tid] = sp if sp not in ("\\N", "1", "") else None
    if proc.wait() != 0:
        raise RuntimeError(f"lz4 failed reading {lineages_lz4}")
    return out


def coverage_table(selected, taxon2spectrum, spectrum2peptide, species_proteins):
    """One row per selected species, in selection order."""
    rows = []
    for taxid, name in selected:
        spectra = taxon2spectrum.get(taxid, [])
        proteins = species_proteins.get(taxid, [])
        joined = "\n".join(proteins)
        covered = sum(1 for s in spectra if spectrum2peptide.get(s, "\n") in joined)
        rows.append({
            "taxid": taxid,
            "taxon_name": name,
            "spectra_credited": len(spectra),
            "spectra_in_database": covered,
            "pct_in_database": round(100 * covered / len(spectra), 1) if spectra else float("nan"),
            "database_proteins": len(proteins),
        })
    return pd.DataFrame(rows, columns=["taxid", "taxon_name", "spectra_credited",
                                       "spectra_in_database", "pct_in_database",
                                       "database_proteins"])


def main(snakemake):
    os.makedirs(os.path.dirname(snakemake.output[0]), exist_ok=True)
    sel = pd.read_csv(snakemake.input.selection, sep="\t", dtype={"taxid": str},
                      keep_default_na=False)
    sel = sel[sel["selected"].astype(str) == "True"]
    selected = list(zip(sel["taxid"], sel["taxon_name"]))

    with open(snakemake.input.mapping) as fh:
        taxon2spectrum = json.load(fh)

    report = pd.read_parquet(snakemake.input.report,
                             columns=["Run", "Precursor.Id", "Stripped.Sequence"])
    spectrum2peptide = dict(zip(report["Run"].astype(str) + "||" + report["Precursor.Id"].astype(str),
                                report["Stripped.Sequence"]))

    records = [(ox_of(h), s) for h, s in read_fasta(snakemake.input.fasta)]
    to_species = species_of_taxa(snakemake.input.lineages, {ox for ox, _ in records if ox})
    wanted = {t for t, _ in selected}
    species_proteins = {}
    for ox, seq in records:
        sp = to_species.get(ox)
        if sp in wanted:
            species_proteins.setdefault(sp, []).append(seq)

    table = coverage_table(selected, taxon2spectrum, spectrum2peptide, species_proteins)
    table.to_csv(snakemake.output[0], sep="\t", index=False)
    with open(snakemake.log[0], "w") as lh:
        lh.write(f"{len(table)} selected species; {len(records)} proteins in database.fasta\n")
        lh.write(table.to_string(index=False) + "\n")


if __name__ == "__main__" or "snakemake" in globals():
    main(snakemake)  # noqa: F821  (provided by Snakemake's script directive)
