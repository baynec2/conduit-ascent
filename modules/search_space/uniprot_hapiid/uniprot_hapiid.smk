################################################################################
# uniprot_hapiid search space module
################################################################################
# HAPiID (Stamboulian, Li & Ye, Microbiome 2021) on all of UniProtKB: the same
# method the genome-based `hapiid` module applies to genome FASTAs, with
# UniProtKB proteins in place of FragGeneScan ORFs and NCBI taxa in place of
# genomes.
#
#   1. Marker proteins: every UniProtKB entry with a full-sequence E-value
#      <= 1e-10 against any of the HAPiID ribosomal-protein / elongation-factor
#      profile HMMs. The same profiles and cutoff as the genome method.
#   2. (to do) Collapse identical marker sequences, keeping every taxon each
#      sequence occurs in; tryptic digest with shared peptides kept.
#   3. (to do) DIA-NN profiling search against the marker proteins.
#   4. (to do) Each spectrum covers every taxon holding a protein it matched;
#      greedy set cover picks the smallest taxon set covering
#      hapiid_percent_spectra of the spectra.
#   5. (to do) The selected taxa's proteins, from the same entry table, form
#      the search database.
#
# Step 1 reads the entry table the UMGAP index build already downloaded
# (uniprot_entries.tsv.lz4), so this method selects from the same UniProt
# release as uniprot_all and the unipept methods. Its outputs depend only on
# that table and the profiles, so they live beside the table and are shared by
# every run.
################################################################################

import os

PT_RES = config["peptidotyping_resource_dir"]
UPH_RES = os.path.join(PT_RES, "uniprot_hapiid")
UPH_SCRIPTS = os.path.join(workflow.basedir, "modules/search_space/uniprot_hapiid/scripts")

################################################################################
# Step 1: marker proteins in all of UniProtKB (shared across runs)
################################################################################
# ~200M proteins against 77 profiles. On 24 cores, 1M proteins take ~8 s of
# wall time with 5 hmmsearch processes at --cpu 4 (each uses ~4 cores), so the
# whole table takes roughly half an hour plus the time to stream it.
rule scan_uniprot_marker_proteins:
    input:
        # ancient(): see build_uniprot_all_fasta; the content depends on the
        # UniProt release, not on when the table was last touched.
        entries = ancient(os.path.join(PT_RES, "uniprot_entries.tsv.lz4")),
        hmm     = ancient(config["hapid_hmm_profiles"])
    output:
        tbl = os.path.join(UPH_RES, "marker_hmmsearch.tbl")
    params:
        script  = os.path.join(UPH_SCRIPTS, "scan_marker_proteins.sh"),
        workdir = os.path.join(UPH_RES, "scan_tmp"),
        cpu     = 4,
        chunk   = 2000000
    threads: workflow.cores
    benchmark: os.path.join(PT_RES, "benchmarks/scan_uniprot_marker_proteins.tsv")
    log: os.path.join(PT_RES, "logs/scan_uniprot_marker_proteins.log")
    container: config["containers"]["fraggenescan_hmmer"]
    shell:
        """
        mkdir -p $(dirname {log}) $(dirname {output.tbl})
        bash {params.script} {input.entries} {input.hmm} {params.workdir} {output.tbl} \
            $(( {threads} / {params.cpu} > 0 ? {threads} / {params.cpu} : 1 )) \
            {params.cpu} {params.chunk} > {log} 2>&1
        """


rule select_uniprot_marker_entries:
    input:
        tbl     = os.path.join(UPH_RES, "marker_hmmsearch.tbl"),
        entries = ancient(os.path.join(PT_RES, "uniprot_entries.tsv.lz4"))
    output:
        tsv = os.path.join(UPH_RES, "marker_proteins.tsv")
    params:
        awk = os.path.join(UPH_SCRIPTS, "select_marker_entries.awk")
    benchmark: os.path.join(PT_RES, "benchmarks/select_uniprot_marker_entries.tsv")
    log: os.path.join(PT_RES, "logs/select_uniprot_marker_entries.log")
    container: config["containers"]["fraggenescan_hmmer"]
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {log})
        tmp={output.tsv}.partial
        awk -F'\\t' -f {params.awk} {input.tbl} <(lz4 -dc {input.entries}) > $tmp 2> {log}
        mv $tmp {output.tsv}
        """
