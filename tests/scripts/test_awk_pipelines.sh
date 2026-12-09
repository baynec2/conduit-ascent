#!/usr/bin/env bash
# Tests the pure-awk transforms inside modules/search_space/unipept_peptidotyping/
# unipept_peptidotyping.smk. The rule-internal awk scripts are reproduced here
# verbatim except for snakemake's double-brace escaping; the .smk uses {{...}}
# inside shell directives where this file uses {...}. If you change the awk in
# the .smk, mirror the change here (and vice versa) — there is no shared source.
#
# Covered:
#   1. effective-rank-priority assignment (family > genus > species_strain,
#      finest rank with aggregate peptide count >= min_peptides)
#   2. FAM= tag injection on family-rank FASTA entries
#   3. FAM= tag injection on genus-rank FASTA entries via the lineage join
#   4-7. the uniprot_all awk scripts (modules/search_space/uniprot_all/scripts/),
#      run from their own files rather than reproduced here
#
# Usage: bash tests/scripts/test_awk_pipelines.sh
# Exits 0 on success, 1 on failure.

set -euo pipefail

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

PASS=0
FAIL=0

# Pretty-print test outcome and bump counters.
report() {
    local name="$1" status="$2"
    if [ "$status" = "pass" ]; then
        printf "  PASS  %s\n" "$name"
        PASS=$((PASS + 1))
    else
        printf "  FAIL  %s\n" "$name"
        FAIL=$((FAIL + 1))
    fi
}

# Diff `actual` against `expected`; report by name.
assert_eq_file() {
    local name="$1" expected="$2" actual="$3"
    if diff -u "$expected" "$actual" > "$TMP/$name.diff"; then
        report "$name" pass
    else
        report "$name" fail
        echo "    --- diff (expected vs actual) ---"
        sed 's/^/    /' "$TMP/$name.diff"
    fi
}

# ─────────────────────────────────────────────────────────────────────────────
# Test 1: rank-priority assignment
#
# Input COUNTS_FILE rows (family_taxid, rank, n_peptides). With min=10:
#   F1 has family:15, genus:50, species_strain:200 → finest passing = family
#   F2 has family:5,  genus:50, species_strain:200 → finest passing = genus
#   F3 has family:5,  genus:5,  species_strain:200 → finest passing = species_strain
#   F4 has family:5,  genus:5,  species_strain:5   → excluded (none pass min)
# ─────────────────────────────────────────────────────────────────────────────

cat > "$TMP/counts.tsv" <<'EOF'
family_taxid	rank	n_peptides
F1	family	15
F1	genus	50
F1	species_strain	200
F2	family	5
F2	genus	50
F2	species_strain	200
F3	family	5
F3	genus	5
F3	species_strain	200
F4	family	5
F4	genus	5
F4	species_strain	5
EOF

# Mirrors unipept_peptidotyping.smk lines 327-349 (single-brace form).
awk -F'\t' -v min="10" '
    NR==1 { next }
    {
        fam=$1; rank=$2; n=$3
        count[fam"\t"rank] = n
        families[fam] = 1
    }
    END {
        for (fam in families) {
            fam_key = fam"\tfamily"
            gen_key = fam"\tgenus"
            sps_key = fam"\tspecies_strain"
            if (fam_key in count && count[fam_key]+0 >= min+0) {
                print fam"\tfamily\t"count[fam_key]
            } else if (gen_key in count && count[gen_key]+0 >= min+0) {
                print fam"\tgenus\t"count[gen_key]
            } else if (sps_key in count && count[sps_key]+0 >= min+0) {
                print fam"\tspecies_strain\t"count[sps_key]
            }
        }
    }
' "$TMP/counts.tsv" | sort > "$TMP/rank_mapping.actual"

# Sort the expected output since awk iterates families in arbitrary order.
cat > "$TMP/rank_mapping.expected" <<'EOF'
F1	family	15
F2	genus	50
F3	species_strain	200
EOF
sort -o "$TMP/rank_mapping.expected" "$TMP/rank_mapping.expected"

assert_eq_file "rank-priority assignment" "$TMP/rank_mapping.expected" "$TMP/rank_mapping.actual"

# ─────────────────────────────────────────────────────────────────────────────
# Test 2: family-rank FASTA emission with FAM= tag
#
# family_tsv rows have columns:
#   id sequence lca lca_il fa fa_il name rank parent_id fasta_header
# When the family (lca_il) appears in rank_lookup with effective_rank==family,
# emit ">$fasta_header FAM=$lca_il" followed by the sequence.
# ─────────────────────────────────────────────────────────────────────────────

cat > "$TMP/family_tsv" <<'EOF'
id	sequence	lca	lca_il	fa	fa_il	name	rank	parent_id	fasta_header
1	AAAAK	Enterobacteriaceae	543	-	-	Enterobacteriaceae	family	91347	umgap|1|543 family_Enterobacteriaceae OS=Enterobacteriaceae OX=543 RK=family PT=91347
2	BBBBK	Bacillaceae	186817	-	-	Bacillaceae	family	1385	umgap|2|186817 family_Bacillaceae OS=Bacillaceae OX=186817 RK=family PT=1385
EOF

cat > "$TMP/rank_lookup" <<'EOF'
543	family
186817	genus
EOF

# Mirrors unipept_peptidotyping.smk lines 368-381 (single-brace form).
awk -F'\t' '
    NR==FNR {
        if ($2=="family") fam_families[$1]=1
        next
    }
    FNR==1 { next }
    $4 in fam_families {
        fam_taxid = $4
        header = $10 " FAM=" fam_taxid
        print ">" header
        print $2
    }
' "$TMP/rank_lookup" "$TMP/family_tsv" > "$TMP/family_fasta.actual"

cat > "$TMP/family_fasta.expected" <<'EOF'
>umgap|1|543 family_Enterobacteriaceae OS=Enterobacteriaceae OX=543 RK=family PT=91347 FAM=543
AAAAK
EOF

assert_eq_file "family-rank FASTA + FAM=" "$TMP/family_fasta.expected" "$TMP/family_fasta.actual"

# ─────────────────────────────────────────────────────────────────────────────
# Test 3: genus-rank FASTA emission via lineage join
#
# genus_tsv lca_il is a genus taxid. We join against the lineage file to
# recover the parent family_taxid, then require that family to be assigned
# the "genus" effective rank. Output gets the parent family as FAM=.
#
# Three-file awk: lineage → rank_lookup → genus_tsv.
# ─────────────────────────────────────────────────────────────────────────────

cat > "$TMP/lineage" <<'EOF'
561	genus	543	561
1386	genus	186817	1386
562	species	543	561
EOF

cat > "$TMP/rank_lookup2" <<'EOF'
543	family
186817	genus
EOF

cat > "$TMP/genus_tsv" <<'EOF'
id	sequence	lca	lca_il	fa	fa_il	name	rank	parent_id	fasta_header
1	GGGGK	Escherichia	561	-	-	Escherichia	genus	543	umgap|1|561 genus_Escherichia OS=Escherichia OX=561 RK=genus PT=543
2	HHHHK	Bacillus	1386	-	-	Bacillus	genus	186817	umgap|2|1386 genus_Bacillus OS=Bacillus OX=1386 RK=genus PT=186817
EOF

# Mirrors unipept_peptidotyping.smk lines 401-417 (single-brace form).
awk -F'\t' '
    ARGIND==1 { fam[$1]=$3; next }
    ARGIND==2 { if($2=="genus") genus_fams[$1]=1; next }
    FNR==1 { next }
    {
        lca_il=$4
        if (lca_il in fam && fam[lca_il] in genus_fams) {
            fam_taxid = fam[lca_il]
            header = $10 " FAM=" fam_taxid
            print ">" header
            print $2
        }
    }
' "$TMP/lineage" "$TMP/rank_lookup2" "$TMP/genus_tsv" > "$TMP/genus_fasta.actual"

# Only the Bacillus (1386) entry should be emitted:
#   - 1386's parent family is 186817, which is assigned "genus" rank → kept
#   - 561's parent family is 543, which is assigned "family" rank → excluded
cat > "$TMP/genus_fasta.expected" <<'EOF'
>umgap|2|1386 genus_Bacillus OS=Bacillus OX=1386 RK=genus PT=186817 FAM=186817
HHHHK
EOF

assert_eq_file "genus-rank FASTA + FAM= via lineage join" "$TMP/genus_fasta.expected" "$TMP/genus_fasta.actual"

# ─────────────────────────────────────────────────────────────────────────────
# Tests 4-7: uniprot_all awk scripts, run from their files.
# ─────────────────────────────────────────────────────────────────────────────
UA_SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/modules/search_space/uniprot_all/scripts"

# taxons.tsv rows: id, name, rank, parent, valid
printf '562\tEscherichia coli\tspecies\t561\t\n9606\tHomo sapiens\tspecies\t9605\t\n' > "$TMP/ua_taxons.tsv"
# uniprot_entries rows: row id, accession, version, taxon, db, name, sequence, annotations
{
    printf '1\tP0A7V0\t1\t562\tswissprot\t30S ribosomal protein S2\tMATVSMRDML\t;GO:1\n'
    printf '2\tA0A000\t3\t9606\ttrembl\tOdd OS=name\tMKKLLPT\t;;\n'
    printf '3\tA0A001\t1\t999999\ttrembl\tOrphan protein\tMSTNPKPQRK\t;;\n'
    printf '4\tA0A002\t1\t562\ttrembl\tEmpty protein\t\t;;\n'
} > "$TMP/ua_entries.tsv"

awk -F'\t' -f "$UA_SCRIPTS/entries_to_fasta.awk" "$TMP/ua_taxons.tsv" "$TMP/ua_entries.tsv" \
    > "$TMP/ua.fasta.actual" 2> "$TMP/ua.fasta.log"
cat > "$TMP/ua.fasta.expected" <<'FASTA'
>sp|P0A7V0|P0A7V0 30S ribosomal protein S2 OS=Escherichia coli OX=562
MATVSMRDML
>tr|A0A000|A0A000 Odd name OS=Homo sapiens OX=9606
MKKLLPT
>tr|A0A001|A0A001 Orphan protein OS=unknown OX=999999
MSTNPKPQRK
FASTA
assert_eq_file "uniprot_all entries to FASTA (sp and tr, OS= stripped from names, unknown taxon, empty skipped)" \
    "$TMP/ua.fasta.expected" "$TMP/ua.fasta.actual"

# Multi-line sequences, an unrequested record between two requested ones.
cat > "$TMP/ua_multi.fasta" <<'FASTA'
>sp|P0A7V0|P0A7V0 a OS=Escherichia coli OX=562
MATV
SMRD
>tr|A0A000|A0A000 b OS=Homo sapiens OX=9606
MKKL
>tr|A0A001|A0A001 c OS=unknown OX=999999
MSTN
FASTA
printf 'A0A001\nP0A7V0\nNOT_THERE\n' > "$TMP/ua_ids.txt"
awk -f "$UA_SCRIPTS/select_fasta_by_accession.awk" "$TMP/ua_ids.txt" "$TMP/ua_multi.fasta" \
    > "$TMP/ua_select.actual" 2> "$TMP/ua_select.log"
cat > "$TMP/ua_select.expected" <<'FASTA'
>sp|P0A7V0|P0A7V0 a OS=Escherichia coli OX=562
MATV
SMRD
>tr|A0A001|A0A001 c OS=unknown OX=999999
MSTN
FASTA
assert_eq_file "uniprot_all select FASTA records by accession" \
    "$TMP/ua_select.expected" "$TMP/ua_select.actual"
if grep -q "2 of 3 requested accessions found" "$TMP/ua_select.log"; then
    report "uniprot_all select FASTA reports found of requested" pass
else
    report "uniprot_all select FASTA reports found of requested" fail
    sed 's/^/    /' "$TMP/ua_select.log"
fi

printf '562\n9606\n' > "$TMP/ua_rowids.txt"
printf '562\ta\n1\tb\n9606\tc\n' | awk -F'\t' -f "$UA_SCRIPTS/select_rows_by_id.awk" "$TMP/ua_rowids.txt" - \
    > "$TMP/ua_rows.actual"
printf '562\ta\n9606\tc\n' > "$TMP/ua_rows.expected"
assert_eq_file "uniprot_all select table rows by first-column id" \
    "$TMP/ua_rows.expected" "$TMP/ua_rows.actual"

# Negated (invalid) ids and \N empties in a lineage row.
printf '562\t2\t\\N\t-3379134\t1224\n' | awk -F'\t' -f "$UA_SCRIPTS/lineage_taxon_ids.awk" | sort -u \
    > "$TMP/ua_lineage_ids.actual"
printf '1224\n2\n3379134\n562\n' | sort -u > "$TMP/ua_lineage_ids.expected"
assert_eq_file "uniprot_all lineage taxon ids (negated ids made positive, empties skipped)" \
    "$TMP/ua_lineage_ids.expected" "$TMP/ua_lineage_ids.actual"

# ─────────────────────────────────────────────────────────────────────────────
# Summary
# ─────────────────────────────────────────────────────────────────────────────

echo ""
echo "Results: $PASS passed, $FAIL failed"
[ "$FAIL" -eq 0 ]
