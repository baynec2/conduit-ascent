# Writes all of UniProtKB as one FASTA from the UMGAP build's entry table.
#
# Usage: awk -F'\t' -f entries_to_fasta.awk TAXONS ENTRIES > uniprot_all.fasta
#
#   TAXONS   decompressed taxons.tsv.lz4: id, name, rank, parent, valid
#   ENTRIES  decompressed uniprot_entries.tsv.lz4: row id, accession, entry
#            version, NCBI taxon id, db (swissprot|trembl), protein name,
#            sequence, annotations
#
# Headers follow UniProt's own layout closely enough for every reader in the
# workflow: DIA-NN takes the accession between the pipes as Protein.Ids, and
# conduitR::extract_fasta_info() reads the accession the same way plus OS= and
# OX=. The entry name (e.g. 001R_FRG3G) is not in the table, so the accession
# stands in for it. A taxon id missing from TAXONS (merged or deleted since the
# table was built) is written as OS=unknown rather than dropping the protein:
# the sequence is still a valid search target, and OX= still records the id.
#
# Proteins with an empty sequence are skipped: DIA-NN cannot digest them and an
# empty FASTA record trips some parsers.
NR == FNR {
    name[$1] = $2
    next
}
{
    if ($7 == "") { skipped++; next }
    db = ($5 == "swissprot") ? "sp" : "tr"
    os_name = ($4 in name) ? name[$4] : "unknown"
    if (!($4 in name)) unknown_taxa++
    # "OS=" / "OX=" inside a protein name would derail the OS=/OX= parsers.
    pname = $6
    gsub(/ O[SX]=/, " ", pname)
    printf ">%s|%s|%s %s OS=%s OX=%s\n%s\n", db, $2, $2, pname, os_name, $4, $7
    written++
}
END {
    printf "entries_to_fasta: wrote %d proteins, skipped %d with no sequence, %d with a taxon id missing from the taxon table\n", \
        written, skipped, unknown_taxa > "/dev/stderr"
}
