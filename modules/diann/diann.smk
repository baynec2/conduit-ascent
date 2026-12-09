import glob
import os
import sys

EXPERIMENT_DIR = config["experiment_dir"]
RUN_DIR = config["run_dir"]

sys.path.insert(0, os.path.join(workflow.basedir, "modules", "_shared"))
from diann_staging import (
    list_raw_files,
    list_samples,
    raw_path_for_sample,
    stage3_symlink_commands,
)

RAW_FILEPATHS = list_raw_files(EXPERIMENT_DIR)
SAMPLES = list_samples(EXPERIMENT_DIR)

# Stage 1 only builds the empirical library, so it may read a subset of the runs
# (diann_empirical_lib_subset); stages 2 and 3 always search and quantify every
# run. With no subset configured this is the experiment's ms_files dir.
from run_subset import run_subset_inputs
# The FASTA every search reads: the per-run database.fasta, or the shared
# all-of-UniProt FASTA for uniprot_all. See modules/_shared/search_database.py.
from search_database import search_fasta_path
SEARCH_FASTA = search_fasta_path(config)
EMPIRICAL_LIB_MS_DIR, _, _ = run_subset_inputs(
    config, "diann_empirical_lib", EXPERIMENT_DIR, RUN_DIR, RAW_FILEPATHS, SAMPLES
)

DIANN_OUT = os.path.join(RUN_DIR, "diann_output")
DIANN_QUANTS = os.path.join(DIANN_OUT, "quant_files")
#################################################################################
# Generating Spectral Library
#################################################################################
rule generate_diann_spectral_library:
    input:
        fasta = SEARCH_FASTA,
        config_file = os.path.join(RUN_DIR,"config/diann_spectral_library_base.cfg")
    output:
        os.path.join(RUN_DIR,"database_resources/database.predicted.speclib")
    params:
        out_lib = lambda w, output: os.path.splitext(os.path.splitext(output[0])[0])[0]
    benchmark: os.path.join(RUN_DIR,"benchmarks/diann/generate_diann_spectral_library.tsv")
    log: os.path.join(RUN_DIR,"logs/diann/generate_diann_spectral_library.log")
    container:
        config["containers"]["diann"]
    threads: workflow.cores
    shell:
        """
        {config[diann_cmd]} --cfg {input.config_file} \
        --fasta {input.fasta} \
        --out-lib {params.out_lib} \
        --met-excision \
        --cut "K*,R*" \
        --missed-cleavages 1 \
        --min-pep-len 7 \
        --max-pep-len 30 \
        --threads {threads} >> {log} 2>&1
        """
################################################################################
# Running DIANN
#
# Standard mode: three-stage manual MBR split (library-gen, per-raw, combine).
# Without --reanalyse, stage 1 is single-pass + library-write; stages 2 and 3
# parallelise the per-file conventional search and combine. Wins on resumability,
# incremental sample addition, and cheap iteration on quant-only settings.
#
# InfinDIA mode: monolithic. DIA-NN's --pre-search internally runs all three
# phases (pre-search, first pass, second pass) and there is no documented or
# undocumented flag to stop after the empirical library is written (verified
# empirically against DIA-NN 2.5.0 on 2026-05-08). Splitting into 3 stages would
# pay the second-pass cost twice — once internally, once in stage 2 — for no
# scientific benefit. So we let DIA-NN produce the final report directly.
################################################################################
if config.get("diann_search_mode", "standard") == "standard":

    rule run_diann_build_empirical_lib:
        input:
            raw_files_dir = EMPIRICAL_LIB_MS_DIR,
            spectral_library = os.path.join(RUN_DIR,"database_resources/database.predicted.speclib"),
            fasta = SEARCH_FASTA,
            config_file = os.path.join(RUN_DIR,"config/run_diann.cfg")
        output:
            empirical_lib = os.path.join(DIANN_OUT, "empirical.parquet")
        params:
            out_lib = os.path.join(DIANN_OUT, "empirical"),
            out_report = os.path.join(DIANN_OUT, "build_empirical_report"),
            tmpdir = os.path.join(DIANN_OUT, "build_empirical_quant_files"),
        benchmark: os.path.join(RUN_DIR,"benchmarks/diann/run_diann_build_empirical_lib.tsv")
        log: os.path.join(RUN_DIR,"logs/diann/run_diann_build_empirical_lib.log")
        container:
            config["containers"]["diann"]
        threads: workflow.cores
        shell:
            # --temp keeps DIA-NN's per-run .quant intermediates inside the run
            # directory; without it DIA-NN writes them next to the raw files in
            # the user's input dir (every DIA-NN search with --dir does this,
            # MBR or not). The .quant files are kept (not cleaned up) for
            # forensics. Note: these are searches against the predicted library,
            # NOT reusable for stage 2's --use-quant (which expects searches
            # against the empirical library).
            """
            mkdir -p $(dirname {log}) $(dirname {output.empirical_lib})
            rm -rf {params.tmpdir} && mkdir -p {params.tmpdir}
            {config[diann_cmd]} --cfg {input.config_file} \
            --fasta {input.fasta} \
            --dir {input.raw_files_dir} \
            --temp {params.tmpdir} \
            --lib {input.spectral_library} \
            --gen-spec-lib \
            --rt-profiling \
            --out-lib {params.out_lib} \
            --out {params.out_report} \
            --threads {threads} --verbose 1 >> {log} 2>&1
            """

    rule run_diann_search_one_raw:
        input:
            empirical_lib = os.path.join(DIANN_OUT, "empirical.parquet"),
            fasta = SEARCH_FASTA,
            config_file = os.path.join(RUN_DIR,"config/run_diann.cfg"),
            raw = lambda w: raw_path_for_sample(EXPERIMENT_DIR, w.sample)
        output:
            quant = os.path.join(DIANN_QUANTS, "{sample}.quant")
        params:
            tmpdir = lambda w: os.path.join(DIANN_OUT, "quant_tmp", w.sample)
        benchmark: os.path.join(RUN_DIR,"benchmarks/diann/run_diann_search_one_raw.{sample}.tsv")
        log: os.path.join(RUN_DIR,"logs/diann/run_diann_search_one_raw.{sample}.log")
        container:
            config["containers"]["diann"]
        threads: min(8, workflow.cores)
        shell:
            """
            mkdir -p $(dirname {log})
            rm -rf {params.tmpdir} && mkdir -p {params.tmpdir} $(dirname {output.quant})
            {config[diann_cmd]} --cfg {input.config_file} \
            --f {input.raw} \
            --lib {input.empirical_lib} \
            --fasta {input.fasta} \
            --temp {params.tmpdir} \
            --out {params.tmpdir}/per_run_report \
            --threads {threads} --verbose 1 >> {log} 2>&1
            mv {params.tmpdir}/*.quant {output.quant}
            rm -rf {params.tmpdir}
            """

    rule run_diann_combine:
        input:
            quants = expand(
                os.path.join(DIANN_QUANTS, "{sample}.quant"),
                sample=SAMPLES
            ),
            empirical_lib = os.path.join(DIANN_OUT, "empirical.parquet"),
            fasta = SEARCH_FASTA,
            config_file = os.path.join(RUN_DIR,"config/run_diann.cfg"),
            raw_files_dir = os.path.join(EXPERIMENT_DIR,"input/ms_files")
        output:
            diann_stats = os.path.join(DIANN_OUT, "diann.stats.tsv"),
            diann_parquet = os.path.join(DIANN_OUT, "diann.parquet")
        params:
            tmpdir = os.path.join(DIANN_OUT, "quant_combine_tmp"),
            out_prefix = os.path.join(DIANN_OUT, "diann"),
            symlink_cmds = stage3_symlink_commands(
                os.path.join(DIANN_OUT, "quant_combine_tmp"),
                RAW_FILEPATHS,
                DIANN_QUANTS
            )
        benchmark: os.path.join(RUN_DIR,"benchmarks/diann/run_diann_combine.tsv")
        log: os.path.join(RUN_DIR,"logs/diann/run_diann_combine.log")
        container:
            config["containers"]["diann"]
        threads: workflow.cores
        shell:
            """
            mkdir -p $(dirname {log})
            rm -rf {params.tmpdir} && mkdir -p {params.tmpdir}
            {params.symlink_cmds}
            {config[diann_cmd]} --cfg {input.config_file} \
            --dir {input.raw_files_dir} \
            --lib {input.empirical_lib} \
            --fasta {input.fasta} \
            --temp {params.tmpdir} \
            --use-quant \
            --quant-ori-names \
            --out {params.out_prefix} \
            --threads {threads} --verbose 1 >> {log} 2>&1
            rm -rf {params.tmpdir}
            """

else:  # infinidia — monolithic, see comment above

    rule run_diann_monolithic:
        input:
            raw_files_dir = os.path.join(EXPERIMENT_DIR,"input/ms_files"),
            fasta = SEARCH_FASTA,
            config_file = os.path.join(RUN_DIR,"config/run_diann.cfg")
        output:
            diann_stats = os.path.join(DIANN_OUT, "diann.stats.tsv"),
            diann_parquet = os.path.join(DIANN_OUT, "diann.parquet")
        params:
            out_prefix = os.path.join(DIANN_OUT, "diann"),
            tmpdir = os.path.join(DIANN_OUT, "monolithic_quant_files"),
        benchmark: os.path.join(RUN_DIR,"benchmarks/diann/run_diann_monolithic.tsv")
        log: os.path.join(RUN_DIR,"logs/diann/run_diann_monolithic.log")
        container:
            config["containers"]["diann"]
        threads: workflow.cores
        shell:
            # --temp keeps DIA-NN's per-run .pre.quant + .quant files inside the
            # run directory; without it DIA-NN writes them next to the raw files
            # in the user's input dir. We KEEP the .quant files after the run
            # completes — they're not just throwaway intermediates: a future
            # `--use-quant` invocation could re-combine them with different FDR /
            # normalisation settings without redoing the per-file search.
            """
            mkdir -p $(dirname {log}) $(dirname {output.diann_parquet})
            rm -rf {params.tmpdir} && mkdir -p {params.tmpdir}
            {config[diann_cmd]} --cfg {input.config_file} \
            --fasta {input.fasta} \
            --dir {input.raw_files_dir} \
            --temp {params.tmpdir} \
            --pre-search --pre-filter \
            --gen-spec-lib \
            --rt-profiling \
            --out {params.out_prefix} \
            --threads {threads} --verbose 1 >> {log} 2>&1
            """
################################################################################
# Report schema validation
################################################################################
# The parse-time preflight and the CLI probe cover the input side of the DIA-NN
# contract (right shape, right version, every flag understood). This covers the
# output side: DIA-NN has renamed and dropped report columns between releases,
# and everything downstream — conduitR::diann_to_qfeatures(), the presence
# scripts, the HAPiID spectrum mappers — selects columns by name. Without this
# a schema drift surfaces as an opaque error deep inside an R script long after
# the expensive search finished. Reads the parquet schema only, never the rows.
rule validate_diann_report_schema:
  input:
    report = os.path.join(RUN_DIR,"diann_output/diann.parquet")
  output:
    report_schema_check = os.path.join(RUN_DIR,"logs/diann/report_schema_check.json")
  params:
    required_columns = config["diann_required_report_columns"]["main"],
    profile = "main"
  log: os.path.join(RUN_DIR,"logs/diann/validate_diann_report_schema.log")
  retries: 0   # a schema mismatch is deterministic; retrying only repeats it
  container: config["containers"]["conduitr"]
  script:
    "scripts/check_diann_report_columns.R"

################################################################################
# Extracting Detected Proteins
################################################################################
rule extract_detected_proteins:
  input:
    protein_info_df=os.path.join(RUN_DIR,"database_resources/protein_info.txt"),
    protein_info_fasta =os.path.join(RUN_DIR,"database_resources/database.fasta"),
    diann_parquet=os.path.join(RUN_DIR,"diann_output/diann.parquet"),
    report_schema_check=os.path.join(RUN_DIR,"logs/diann/report_schema_check.json")
  output:
    detected_protein_info_df = os.path.join(RUN_DIR,"database_resources/detected_protein_resources/detected_protein_info.txt"),
    detected_protein_info_fasta = os.path.join(RUN_DIR,"database_resources/detected_protein_resources/detected_protein.fasta")
  log: os.path.join(RUN_DIR,"logs/diann/extract_detected_proteins.log")
  container: config["containers"]["conduitr"]
  script:
    "scripts/extract_detected_proteins.R"
