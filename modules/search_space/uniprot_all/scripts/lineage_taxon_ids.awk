# Lists every taxon id named in UMGAP lineage rows, so their names can be
# looked up. UMGAP stores an invalid taxon (e.g. an "environmental samples"
# node) as its negated id and an empty rank as \N; both are normalised here.
#
# Usage: awk -F'\t' -f lineage_taxon_ids.awk LINEAGES | sort -u
{
    for (i = 1; i <= NF; i++) {
        if ($i == "\\N" || $i == "") continue
        id = ($i < 0) ? -$i : $i
        print id
    }
}
