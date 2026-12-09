# Copies the FASTA records whose accession is listed in ACCESSIONS.
#
# Usage: awk -f select_fasta_by_accession.awk ACCESSIONS FASTA > subset.fasta
#
#   ACCESSIONS  one accession per line
#   FASTA       UniProt-style headers (>db|ACCESSION|...); multi-line
#               sequences are fine
#
# Streams FASTA once and holds only ACCESSIONS in memory, so it works on the
# ~100 GB all-of-UniProt FASTA that no R or Python reader would load.
# Counts by hand rather than length(array), which mawk 1.3.3 lacks.
NR == FNR {
    if ($1 != "" && !($1 in want)) { want[$1] = 1; n_want++ }
    next
}
/^>/ {
    split(substr($1, 2), parts, "|")
    acc = (parts[2] != "") ? parts[2] : parts[1]
    keep = (acc in want)
    if (keep) found++
}
keep { print }
END {
    printf "select_fasta_by_accession: %d of %d requested accessions found\n", \
        found, n_want > "/dev/stderr"
}
