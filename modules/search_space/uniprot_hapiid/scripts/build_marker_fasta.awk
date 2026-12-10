# Writes the marker proteins as a FASTA keyed by species, the "genome" unit of
# this method, plus a protein -> species dictionary over every entry.
#
# Usage: awk -F'\t' -v dict=protein2taxon_dic.json -v stats=STATS \
#            -f build_marker_fasta.awk MARKERS LINEAGES TAXONS > all_marker_proteins.fasta
#
#   MARKERS   marker_proteins.tsv (select_marker_entries.awk): accession,
#             taxid, db, profiles, sequence; one header line.
#   LINEAGES  decompressed lineages.tsv.lz4 from the UMGAP index build: taxid,
#             then one column per NCBI rank in Unipept's rank order (domain is
#             column 2, species column 25). A negative id marks a taxon Unipept
#             calls invalid ("X sp.", "X bacterium"); -1 fills ranks below one.
#   TAXONS    decompressed taxons.tsv.lz4: taxid, name, rank, ...
#
# Every taxid is rolled up to its species: strains and subspecies join their
# species, the closest UniProt analogue of a genome in the genome method (the
# MGnify catalogue is one genome per species). An entry is dropped, and counted
# by reason, when its taxon cannot stand for one organism:
#   no_species   nothing at species rank in its lineage (assigned at genus or
#                above)
#   catch_all    a species-rank NCBI taxon that pools many organisms:
#                environmental metagenomes ("marine metagenome"), uncultured /
#                unidentified / unclassified taxa, enrichment or mixed cultures,
#                samples and libraries, and bare "X bacterium" / "X sp." names
#                with no isolate designation. Greedy set cover would otherwise
#                pick these bins early, since they pool the markers of many
#                organisms.
# Other species Unipept calls invalid are kept: "Synechocystis sp. PCC 6803"
# carries an isolate designation and is one organism.
#
# FASTA header: >{species_taxid}|{accession}, the {genome}|{protein} form the
# genome method uses, so its CD-HIT and spectrum-mapping steps read it as is.
#
# The dictionary lists every entry, not only the CD-HIT representatives: the
# spectrum mapping credits a representative's spectra to each cluster member's
# taxon only when that member is in the dictionary.
FNR == 1 { file++ }
file == 1 {
    if (FNR == 1) next
    acc[++n] = $1; tax[n] = $2; seq[n] = $5
    want[$2] = 1
    next
}
file == 2 && ($1 in want) {
    sp = $25
    if (sp ~ /^-/) sp = substr(sp, 2)
    if (sp != "\\N" && sp != "1" && sp != "") { species[$1] = sp; is_sp[sp] = 1 }
    next
}
file == 3 && ($1 in is_sp) {
    if (catch_all($2)) bad[$1] = 1
    next
}
function catch_all(name) {
    return name ~ /metagenome$/ ||
           name ~ /uncultured|unidentified|unspecified|undetermined|unclassified/ ||
           name ~ /enrichment culture|mixed culture|sample|library$/ ||
           name ~ / (bacterium|archaeon|proteobacterium|eukaryote)$/ ||
           name ~ / sp\.$/
}
END {
    printf "{" > dict
    kept = 0; no_species = 0; catch_alls = 0
    for (i = 1; i <= n; i++) {
        t = tax[i]
        if (!(t in species)) { no_species++; continue }
        sp = species[t]
        if (sp in bad) { catch_alls++; nbad[sp] = 1; continue }
        printf ">%s|%s\n%s\n", sp, acc[i], seq[i]
        printf "%s\"%s\":\"%s\"", (kept ? "," : ""), acc[i], sp > dict
        kept++
        nsp[sp] = 1
    }
    printf "}\n" > dict
    close(dict)
    ns = 0; for (s in nsp) ns++
    nb = 0; for (s in nbad) nb++
    printf "entries\t%d\nkept\t%d\ndropped_no_species\t%d\ndropped_catch_all\t%d\n", n, kept, no_species, catch_alls > stats
    printf "species_kept\t%d\nspecies_catch_all\t%d\n", ns, nb > stats
}
