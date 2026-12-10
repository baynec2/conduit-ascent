#!/usr/bin/env bash
# Finds HAPiID marker proteins (ribosomal proteins, elongation factors) in all
# of UniProtKB, using exactly the test the genome-based hapiid method applies
# to its FragGeneScan ORFs: a full-sequence E-value <= 1e-10 against any of the
# HAPiID profile HMMs (see modules/search_space/hapid/scripts/
# build_marker_gene_fasta.py).
#
# Usage: scan_marker_proteins.sh ENTRIES HMM WORKDIR OUT_TBL JOBS CPU CHUNK
#
#   ENTRIES  uniprot_entries.tsv.lz4 (row id, accession, version, taxid, db,
#            name, sequence, annotations)
#   HMM      the HAPiID profile HMM file
#   WORKDIR  scratch for FASTA chunks; emptied first, removed on success
#   OUT_TBL  concatenated hmmsearch --tblout of every chunk
#   JOBS     hmmsearch processes run at once
#   CPU      --cpu for each hmmsearch
#   CHUNK    proteins per chunk
#
# hmmsearch, not hmmscan. The genome method runs hmmscan (each protein against
# the profile database), which over 200M proteins is ~4x slower per core:
# hmmscan re-reads the pressed profiles for every query. hmmsearch scales
# E-values by the number of target sequences, so -Z is set to the number of
# profiles, the Z hmmscan uses; the E-values are then the ones hmmscan reports.
# Checked on 1M UniProt entries: identical hits and E-values from both. The
# HMMER filter thresholds are P-values, independent of Z, so the set of
# sequences scored is the same too.
#
# hmmsearch cannot read its targets from stdin when it has more than one
# profile (it rewinds the target file per profile), so the table is streamed
# into chunk files that are searched as they are written and deleted once
# searched. The writer waits while 2*JOBS chunks are on disk, which bounds the
# scratch space to ~2*JOBS*CHUNK*330 bytes.
set -euo pipefail

ENTRIES=$1 HMM=$2 WORKDIR=$3 OUT_TBL=$4 JOBS=$5 CPU=$6 CHUNK=$7
MAX_PENDING=$((2 * JOBS))

Z=$(grep -c '^NAME' "$HMM")
echo "[$(date '+%F %T')] $Z profiles; Z=$Z; $JOBS jobs x $CPU cpu; $CHUNK proteins per chunk"

rm -rf "$WORKDIR"
mkdir -p "$WORKDIR"

search_chunk() {
    local i=$1
    if hmmsearch -Z "$Z" -E 1e-10 --noali --cpu "$CPU" \
            --tblout "$WORKDIR/$i.tbl.partial" -o /dev/null \
            "$HMM" "$WORKDIR/$i.fa" > "$WORKDIR/$i.log" 2>&1; then
        mv "$WORKDIR/$i.tbl.partial" "$WORKDIR/$i.tbl"
        rm -f "$WORKDIR/$i.fa"
    else
        touch "$WORKDIR/$i.failed"
    fi
}

# The writer prints each chunk's number once the chunk is closed; the loop
# below starts a search for it, never more than JOBS at a time.
lz4 -dc "$ENTRIES" | awk -F'\t' -v chunk="$CHUNK" -v dir="$WORKDIR" -v max="$MAX_PENDING" '
    function wait_for_room() {
        system("while [ $(ls " dir "/*.fa 2>/dev/null | wc -l) -ge " max " ]; do " \
               "ls " dir "/*.failed >/dev/null 2>&1 && exit 0; sleep 2; done")
    }
    $7 == "" { next }
    {
        if (n % chunk == 0) {
            if (n > 0) { close(file); print i; fflush() }
            i = n / chunk
            wait_for_room()
            file = dir "/" i ".fa"
        }
        print ">" $2 "\n" $7 > file
        n++
    }
    END {
        if (n > 0) { close(file); print i; fflush() }
        printf "[scan] wrote %d proteins in %d chunks\n", n, i + 1 > "/dev/stderr"
    }' | {
        # The searches are children of this subshell, so it is the one that
        # must wait for them; a `wait` after the pipeline would return at once.
        while read -r i; do
            while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n || true; done
            if compgen -G "$WORKDIR/*.failed" > /dev/null; then
                echo "hmmsearch failed; see $WORKDIR/*.log" >&2
                exit 1
            fi
            search_chunk "$i" &
            echo "[$(date '+%F %T')] searching chunk $i"
        done
        wait
    }

if compgen -G "$WORKDIR/*.failed" > /dev/null; then
    echo "hmmsearch failed on chunks: $(cd "$WORKDIR" && ls *.failed)" >&2
    exit 1
fi
if compgen -G "$WORKDIR/*.fa" > /dev/null; then
    echo "chunks left unsearched: $(cd "$WORKDIR" && ls *.fa)" >&2
    exit 1
fi

# Concatenate in chunk order so the output does not depend on which job ended first.
ls "$WORKDIR" | grep -E '^[0-9]+\.tbl$' | sort -n | sed "s|^|$WORKDIR/|" | xargs cat > "$OUT_TBL.partial"
mv "$OUT_TBL.partial" "$OUT_TBL"
rm -rf "$WORKDIR"
echo "[$(date '+%F %T')] done: $(grep -vc '^#' "$OUT_TBL") hits"
