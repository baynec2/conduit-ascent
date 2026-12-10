# Writes the UniProtKB entries the marker scan hit, with the profiles they hit.
#
# Usage: awk -F'\t' -f select_marker_entries.awk TBLOUT ENTRIES > marker_proteins.tsv
#
#   TBLOUT   hmmsearch --tblout (whitespace-separated, '#' comment lines):
#            target (accession), -, profile name, profile accession,
#            full-sequence E-value, ...
#   ENTRIES  decompressed uniprot_entries.tsv.lz4: row id, accession, entry
#            version, NCBI taxon id, db (swissprot|trembl), protein name,
#            sequence, annotations
#
# A hit counts when its full-sequence E-value is <= 1e-10: the rule
# modules/search_space/hapid/scripts/build_marker_gene_fasta.py applies to the
# genome method's hmmscan output. hmmsearch already reported only those (-E),
# so this repeats the cut rather than trusting the flag alone.
#
# Output columns: accession, taxid, db, profiles (comma-separated profile
# names, sorted), sequence.
NR == FNR {
    if ($0 ~ /^#/) next
    split($0, f, /[ \t]+/)
    if (f[5] + 0 > 1e-10) next
    acc = f[1]
    # not a ?: expression: mawk creates profiles[acc] before testing `in`
    if (acc in profiles) profiles[acc] = profiles[acc] SUBSEP f[3]
    else profiles[acc] = f[3]
    next
}
FNR == 1 { print "accession\ttaxid\tdb\tprofiles\tsequence" }
$2 in profiles {
    n = split(profiles[$2], p, SUBSEP)
    # insertion sort: a protein hits a handful of profiles at most
    for (a = 2; a <= n; a++) {
        v = p[a]
        for (b = a - 1; b >= 1 && p[b] > v; b--) p[b + 1] = p[b]
        p[b + 1] = v
    }
    s = p[1]
    for (a = 2; a <= n; a++) s = s "," p[a]
    print $2 "\t" $4 "\t" $5 "\t" s "\t" $7
    found++
    delete profiles[$2]
}
END {
    missing = 0
    for (acc in profiles) missing++
    printf "select_marker_entries: wrote %d proteins; %d hit accessions not in the entry table\n", \
        found, missing > "/dev/stderr"
    if (missing > 0) exit 1
}
