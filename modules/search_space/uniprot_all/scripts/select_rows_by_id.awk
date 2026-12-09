# Copies the rows of a tab-separated table whose first column is in IDS.
#
# Usage: awk -F'\t' -f select_rows_by_id.awk IDS TABLE > subset.tsv
NR == FNR {
    if ($1 != "") want[$1] = 1
    next
}
($1 in want)
