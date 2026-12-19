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
#   2. Roll taxa up to species, drop taxa that pool many organisms, and
#      collapse identical marker sequences with CD-HIT, keeping every species
#      each sequence occurs in.
#   3. DIA-NN profiling search (InfinDIA) against the marker proteins; tryptic
#      digest with shared peptides kept.
#   4. Each spectrum covers every species holding a protein it matched;
#      greedy set cover picks the smallest taxon set covering
#      hapiid_percent_spectra of the spectra.
#   5. The selected species go to the ncbi_taxonomy workflow, which downloads
#      one UniProt proteome per species as the search database, and a report
#      measures how much of each species' evidence that proteome covers.
#
# Step 1 reads the entry table the UMGAP index build already downloaded
# (uniprot_entries.tsv.lz4), so this method selects from the same UniProt
# release as the unipept methods. Its outputs depend only on
# that table and the profiles, so they live beside the table and are shared by
# every run.
################################################################################

import os
import sys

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
        # ancient(): the content depends on the UniProt release, not on when
        # the table was last touched; re-copying it must not trigger the
        # hour-long rescan.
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


################################################################################
# Step 2: species-keyed marker FASTA, collapsed with CD-HIT (shared across runs)
################################################################################
# Taxids roll up to species, this method's "genome", and taxa that pool many
# organisms ("marine metagenome", "uncultured bacterium") are dropped; see
# build_marker_fasta.awk.
rule build_uniprot_marker_fasta:
    input:
        markers  = os.path.join(UPH_RES, "marker_proteins.tsv"),
        lineages = ancient(os.path.join(PT_RES, "lineages.tsv.lz4")),
        taxons   = ancient(os.path.join(PT_RES, "taxons.tsv.lz4"))
    output:
        fasta = os.path.join(UPH_RES, "all_marker_proteins.fasta"),
        dic   = os.path.join(UPH_RES, "protein2taxon_dic.json"),
        stats = os.path.join(UPH_RES, "all_marker_proteins.stats.tsv")
    params:
        awk = os.path.join(UPH_SCRIPTS, "build_marker_fasta.awk")
    benchmark: os.path.join(PT_RES, "benchmarks/build_uniprot_marker_fasta.tsv")
    log: os.path.join(PT_RES, "logs/build_uniprot_marker_fasta.log")
    container: config["containers"]["fraggenescan_hmmer"]
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {log})
        awk -F'\\t' -v dict={output.dic}.partial -v stats={output.stats} \
            -f {params.awk} {input.markers} <(lz4 -dc {input.lineages}) <(lz4 -dc {input.taxons}) \
            > {output.fasta}.partial 2> {log}
        mv {output.dic}.partial {output.dic}
        mv {output.fasta}.partial {output.fasta}
        """


# The genome method's CD-HIT call (deduplicate_marker_genes_with_cdhit) with the
# same clustering parameters. -c 1.0 also folds a sequence into a longer one it
# is an exact substring of, which is why this is CD-HIT and not an exact-match
# collapse. -M 0 lifts the memory cap: at ~2.6M proteins the genome method's
# 30 GB is not enough.
rule deduplicate_uniprot_marker_proteins:
    input:
        fasta = os.path.join(UPH_RES, "all_marker_proteins.fasta")
    output:
        fasta = os.path.join(UPH_RES, "marker_protein_db.fasta"),
        clstr = os.path.join(UPH_RES, "marker_protein_db.fasta.clstr")
    threads: workflow.cores
    benchmark: os.path.join(PT_RES, "benchmarks/deduplicate_uniprot_marker_proteins.tsv")
    log: os.path.join(PT_RES, "logs/deduplicate_uniprot_marker_proteins.log")
    container: config["containers"]["fraggenescan_hmmer"]
    shell:
        """
        mkdir -p $(dirname {log})
        cd-hit \
            -i {input.fasta} \
            -o {output.fasta} \
            -c 1.0 \
            -n 5 \
            -T {threads} \
            -d 0 \
            -M 0 \
            > {log} 2>&1
        """


################################################################################
# Step 3: DIA-NN profiling search against the marker proteins (per run)
################################################################################
# The collapsed marker database (~1.7M proteins, ~20M distinct tryptic peptides
# at the digest below) is far beyond a predicted spectral library, so unlike
# the genome method this search only runs in InfinDIA mode. Same digest and
# config (hapid_infinidia.cfg, --qvalue 0.01) as the genome method's
# genome_hapid_monolithic.
EXPERIMENT_DIR = config["experiment_dir"]
MS_FILES_DIR = config["_ms_files_dir"]  # resolved in Snakefile (ms_files_dir key)
RUN_DIR        = config["run_dir"]
UPH_OUT        = os.path.join(RUN_DIR, "database_resources/uniprot_hapiid")
UPH_LOGS       = os.path.join(RUN_DIR, "logs/search_space/uniprot_hapiid")
HAPID_SCRIPTS  = os.path.join(workflow.basedir, "modules/search_space/hapid/scripts")

sys.path.insert(0, os.path.join(workflow.basedir, "modules", "_shared"))
from diann_staging import list_raw_files, list_samples
from run_subset import run_subset_inputs
UPH_MS_DIR, _UPH_RAW, _UPH_SAMPLES = run_subset_inputs(
    config, "search_space", MS_FILES_DIR, RUN_DIR,
    list_raw_files(MS_FILES_DIR), list_samples(MS_FILES_DIR)
)

rule uniprot_hapiid_profiling_search:
    input:
        raw_dir = UPH_MS_DIR,
        fasta   = os.path.join(UPH_RES, "marker_protein_db.fasta"),
        cfg     = os.path.join(RUN_DIR, "config/hapid_infinidia.cfg")
    output:
        os.path.join(UPH_OUT, "marker_profiling_report.parquet")
    params:
        out_prefix = lambda wildcards, output: output[0].replace(".parquet", ""),
        tmpdir     = os.path.join(UPH_OUT, "profiling_quant_files")
    threads: workflow.cores
    benchmark: os.path.join(RUN_DIR, "benchmarks/search_space/uniprot_hapiid/profiling_search.tsv")
    log: os.path.join(UPH_LOGS, "profiling_search.log")
    container: config["containers"]["diann"]
    shell:
        """
        mkdir -p $(dirname {output[0]}) $(dirname {log})
        rm -rf {params.tmpdir} && mkdir -p {params.tmpdir}
        {config[diann_cmd]} \
            --cfg {input.cfg} \
            --fasta {input.fasta} \
            --dir {input.raw_dir} \
            --temp {params.tmpdir} \
            --pre-search --pre-filter \
            --gen-spec-lib \
            --rt-profiling \
            --out {params.out_prefix} \
            --cut "K*,R*" \
            --missed-cleavages 1 \
            --min-pep-len 7 \
            --max-pep-len 30 \
            --threads {threads} \
            > {log} 2>&1
        rm -rf {params.tmpdir}
        """


################################################################################
# Step 4: greedy species selection (per run)
################################################################################
# The genome method's mapping script, run as is: each spectrum counts for the
# species of every protein it matched, and for the species of every member of
# a matched protein's CD-HIT cluster. protein2taxon_dic.json lists every marker
# entry, so cluster members are credited (see build_marker_fasta.awk).
rule build_uniprot_hapiid_spectrum_mapping:
    input:
        parquet        = os.path.join(UPH_OUT, "marker_profiling_report.parquet"),
        protein2genome = os.path.join(UPH_RES, "protein2taxon_dic.json"),
        clstr          = os.path.join(UPH_RES, "marker_protein_db.fasta.clstr")
    output:
        os.path.join(UPH_OUT, "taxon2spectrum_dic.json")
    log: os.path.join(UPH_LOGS, "build_spectrum_mapping.log")
    container: config["containers"]["fraggenescan_hmmer"]
    script:
        os.path.join(HAPID_SCRIPTS, "build_genome_spectrum_mapping.py")


rule uniprot_hapiid_greedy_selection:
    input:
        os.path.join(UPH_OUT, "taxon2spectrum_dic.json")
    output:
        os.path.join(UPH_OUT, "greedy_selection_raw.tsv")
    log: os.path.join(UPH_LOGS, "greedy_selection.log")
    container: config["containers"]["fraggenescan_hmmer"]
    shell:
        """
        mkdir -p $(dirname {log})
        python {workflow.basedir}/modules/search_space/_shared/scripts/coverAllSpectra_greedy.py \
            {input} {output} > {log} 2>&1
        """


# Adds species names and applies the hapiid_percent_spectra cutoff the way the
# genome method's hapid_filter_selected_genomes does: keep species in selection
# order up to and including the first whose cumulative coverage reaches it.
# The selected species go to the ncbi_taxonomy workflow as ncbi_taxa_ids.txt,
# like the other UniProt selection methods; see step 5.
rule uniprot_hapiid_select_species:
    input:
        raw    = os.path.join(UPH_OUT, "greedy_selection_raw.tsv"),
        taxons = ancient(os.path.join(PT_RES, "taxons.tsv.lz4"))
    output:
        tsv = os.path.join(UPH_OUT, "greedy_selection.tsv"),
        ids = os.path.join(RUN_DIR, "ncbi_taxa_ids.txt")
    params:
        pct = config.get("hapid_percent_spectra", 80)
    log: os.path.join(UPH_LOGS, "select_species.log")
    run:
        import subprocess
        import pandas as pd
        os.makedirs(os.path.dirname(log[0]), exist_ok=True)
        df = pd.read_csv(input.raw, sep="\t", dtype={"genome": str})
        df = df.rename(columns={"genome": "taxid"})
        wanted = set(df["taxid"])
        names = {}
        lz4 = subprocess.Popen(["lz4", "-dc", input.taxons], stdout=subprocess.PIPE, text=True)
        for line in lz4.stdout:
            tid, name = line.split("\t", 2)[:2]
            if tid in wanted:
                names[tid] = name
        if lz4.wait() != 0:
            raise RuntimeError(f"lz4 failed reading {input.taxons}")
        df.insert(1, "taxon_name", df["taxid"].map(names).fillna(""))
        above = df[df["cumulative_pct"] >= params.pct]
        cutoff = (above.index[0] + 1) if not above.empty else len(df)
        df["selected"] = df.index < cutoff
        df.to_csv(output.tsv, sep="\t", index=False)
        with open(output.ids, "w") as fh:
            fh.write("ncbi_taxonomy_id\n")
            for t in df["taxid"][:cutoff]:
                fh.write(f"{t}\n")
        with open(log[0], "w") as lh:
            lh.write(f"{len(df)} species in the greedy order; {cutoff} selected at "
                     f"hapiid_percent_spectra={params.pct}\n")


################################################################################
# Step 5: the search database (per run)
################################################################################
# ncbi_taxonomy turns each selected species into one UniProt proteome
# (conduitR::get_proteome_ids_from_organism_ids) and uniprot_proteome_ids
# downloads them. The proteome chosen for a species is the best one registered
# at that exact species taxid: reference proteomes first, then non-reference,
# each ranked by CPD, BUSCO and protein count. Reference proteomes filed under
# a strain taxid below the species (E. coli K-12 under 83333) are not
# considered, so many species get a non-reference assembly. Either way it need
# not be the strain in the sample.
#
# The selection pools every strain's marker variants, so a species can be
# selected on peptides its chosen proteome lacks. This report measures that,
# per selected species: of the spectra credited to the species in the
# profiling search, how many have a peptide present in that species' proteins
# in database.fasta. A low share means the downloaded proteome is a poor match
# for the strain present.
rule uniprot_hapiid_selection_coverage:
    input:
        selection = os.path.join(UPH_OUT, "greedy_selection.tsv"),
        mapping   = os.path.join(UPH_OUT, "taxon2spectrum_dic.json"),
        report    = os.path.join(UPH_OUT, "marker_profiling_report.parquet"),
        fasta     = os.path.join(RUN_DIR, "database_resources/database.fasta"),
        lineages  = ancient(os.path.join(PT_RES, "lineages.tsv.lz4"))
    output:
        os.path.join(UPH_OUT, "selected_species_coverage.tsv")
    log: os.path.join(UPH_LOGS, "selection_coverage.log")
    container: config["containers"]["fraggenescan_hmmer"]
    script:
        os.path.join(UPH_SCRIPTS, "report_selection_coverage.py")
