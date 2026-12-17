import pandas as pd
import os
import sys
import re
import shlex
from Bio.Seq import Seq

configfile: "config.yaml"

# validate early so --dry-run catches config problems
sys.path.insert(0, os.path.join(os.path.dirname(workflow.snakefile), "scripts"))
from validate_config import validate
from sample_utils import discover_samples, write_resolved_metadata
validate(config)

if "method" not in config:
    config["method"] = "dada2"
if config["method"] not in ["kraken2", "dada2"]:
    raise ValueError("config['method'] must be 'kraken2' or 'dada2'")

# internal files go in <output>/intermediate/ to keep the results folder tidy
INT = f"{config['output_dir']}/intermediate"

TAXONOMY_OUTPUT = (
    f"{INT}/asv_kraken2_taxonomy.tsv"
    if config["method"] == "kraken2"
    else f"{INT}/asv_dada2_taxonomy.tsv"
)

METADATA = config.get("metadata", "none")

# exhaustive vsearch is slow, only runs with --vsearch (vsearch_species: true).
# dada2 genus + exact species calls are always made.
VSEARCH = bool(config.get("vsearch_species", False))

# samples come from the fastqs, metadata only adds labels
if "setup" in sys.argv and not os.path.isdir(config["input_dir"]):
    SAMPLES, _pair_warnings = [], []
else:
    SAMPLES, _pair_warnings = discover_samples(
        config["input_dir"], config["read1_suffix"], config["read2_suffix"]
    )
for _w in _pair_warnings:
    print(f"WARNING: {_w}")
# setup has to work before there are any fastqs
if not SAMPLES and "setup" not in sys.argv:
    raise ValueError(f"No complete R1/R2 pairs found in {config['input_dir']}")

if METADATA != "none":
    # match IDs to the fastq samples, downstream scripts read this copy
    _resolved = os.path.join(config["output_dir"], "metadata_resolved.tsv")
    for _m in write_resolved_metadata(METADATA, SAMPLES, _resolved):
        print(f"WARNING (metadata): {_m}")
    METADATA = _resolved

# sample IDs end up in shell commands and paths, so keep the characters safe
_SAFE_SAMPLE_ID = re.compile(r"^[A-Za-z0-9._-]+$")
_bad_samples = [s for s in SAMPLES if not _SAFE_SAMPLE_ID.match(str(s))]
if _bad_samples:
    raise ValueError(
        "Invalid sample ID(s): "
        + ", ".join(repr(s) for s in _bad_samples)
        + ". Sample IDs may contain only letters, digits, '.', '_' and '-' "
        "(no spaces or shell metacharacters)."
    )

# sanity check thresholds, defaults if missing from config
SC            = config.get("sanity_check", {})
WARN_LOSS_PCT = SC.get("warn_loss_pct", 80)
FAIL_LOSS_PCT = SC.get("fail_loss_pct", 90)

def reverse_complement(seq):
    return str(Seq(seq).reverse_complement())

PRIMER_F    = config["cutadapt"]["primer_f"]
PRIMER_R    = config["cutadapt"]["primer_r"]
RC_PRIMER_F = reverse_complement(PRIMER_F)
RC_PRIMER_R = reverse_complement(PRIMER_R)

import gzip

def _iupac_to_regex(seq):
    iupac = {
        'A':'A','C':'C','G':'G','T':'T',
        'R':'[AG]','Y':'[CT]','S':'[GC]','W':'[AT]',
        'K':'[GT]','M':'[AC]','B':'[CGT]','D':'[AGT]',
        'H':'[ACT]','V':'[ACG]','N':'[ACGT]'
    }
    return ''.join(iupac.get(b.upper(), b) for b in seq)

def reads_have_primers(input_dir, read1_suffix, primer_f, n_check=200):
    if not os.path.isdir(input_dir):
        return True
    files = sorted([
        os.path.join(input_dir, f)
        for f in os.listdir(input_dir)
        if f.endswith(read1_suffix)
    ])
    if not files:
        return True
    f = files[0]
    primer_re = re.compile(_iupac_to_regex(primer_f[:12]))
    hits, total = 0, 0
    opener = gzip.open if f.endswith('.gz') else open
    with opener(f, 'rt') as fh:
        for _ in range(n_check):
            header = fh.readline()
            if not header:
                break
            seq = fh.readline().strip()
            fh.readline(); fh.readline()
            total += 1
            if primer_re.match(seq):
                hits += 1
    frac = hits / total if total > 0 else 0
    print(f"  Primer detection: {hits}/{total} reads start with primer ({frac:.0%})")
    return frac > 0.10

PRIMERS_PRESENT = reads_have_primers(
    config["input_dir"], config["read1_suffix"], PRIMER_F
)
if PRIMERS_PRESENT:
    print("Primers detected in input FASTQs -- cutadapt will trim them.")
else:
    print("WARNING: Primers NOT detected -- cutadapt RC trimming only.")

def R1(wildcards):
    return f"{config['input_dir']}/{wildcards.sample}{config['read1_suffix']}"
def R2(wildcards):
    return f"{config['input_dir']}/{wildcards.sample}{config['read2_suffix']}"

TRIMMED_DIR  = f"{INT}/trimmed"
FILTERED_DIR = f"{INT}/filtered"   # DADA2 filterAndTrim output dir

_core = [
    f"{config['output_dir']}/asv_table.tsv",
    f"{config['output_dir']}/asv_sequences.fasta",
    TAXONOMY_OUTPUT,
    f"{INT}/asv_predicted_kos.tsv",
    f"{config['output_dir']}/pathway_abundance.tsv",
    f"{config['output_dir']}/read_tracking_qc.tsv",
    f"{config['output_dir']}/diversity/rarefaction_curve.png",
    f"{config['output_dir']}/discarded/discarded_reads_taxonomy.tsv",
    f"{config['output_dir']}/asv_table_annotated.tsv",
    f"{config['output_dir']}/report.html",
    f"{config['output_dir']}/taxonomy/krona.html",
]
if VSEARCH:
    _core.append(f"{INT}/asv_vsearch_taxonomy.tsv")
_diversity = [
    f"{config['output_dir']}/diversity/alpha_diversity.tsv",
    f"{config['output_dir']}/diversity/beta_diversity.tsv",
    f"{config['output_dir']}/diversity/beta_pcoa.png",
    f"{config['output_dir']}/taxonomy/taxonomy_barplot.png",
    f"{config['output_dir']}/ko/ko_pca.png",
    f"{config['output_dir']}/ko/ko_pca_loadings.tsv",
    f"{config['output_dir']}/ko/pathway_differential_abundance.tsv",
]

if METADATA != "none":
    rule all:
        input: _core + _diversity
else:
    rule all:
        input: _core

# one-time database download (snakemake --cores 4 setup)
#  1. rpocDB v3.1 sequence files come straight from the rpocdb-v3.1 GitHub repo
#  2. the KO inference files (all_genomes_kos.*) come from Zenodo
# The Kraken2 index is always built locally from the v3.1 FASTA, never taken
# from Zenodo (it may hold an older index).
# data/db/.setup_complete marks success; delete it to force a re-download.
rule setup:
    output:
        sentinel = "data/db/.setup_complete"
    threads: config["threads"]
    params:
        zenodo_url = config.get(
            "download_base_url",
            "https://zenodo.org/records/17065095/files/db.tar.gz?download=1"
        ),
        rpocdb_base = "https://raw.githubusercontent.com/GomathiNayagam/rpocdb-v3.1/master/02-releases/version_3.1",
        db_dir = "data/db",
    shell:
        """
        set -euo pipefail
        mkdir -p {params.db_dir}

        echo "╔══ CUSTARD Database Setup ══════════════════════════════════"
        echo "║  [1/2] KO-inference files (Zenodo)..."
        echo "╚════════════════════════════════════════════════════════════"

        TARBALL="{params.db_dir}/db.tar.gz"
        wget --progress=bar:force:noscroll -O "$TARBALL" "{params.zenodo_url}"
        # no top-level folder in this archive
        tar -xzf "$TARBALL" -C "{params.db_dir}/"
        rm "$TARBALL"

        # keep only the KO files, throw away any old index/fastas in the archive
        rm -rf "{params.db_dir}/kraken_amplicon"
        rm -f "{params.db_dir}"/rpocdb_v3_*.fasta "{params.db_dir}"/dada2_formatted_rpoc_amplicon.fasta

        for f in all_genomes_kos.npz all_genomes_kos_genomes.txt all_genomes_kos_kos.txt; do
            if [ ! -f "{params.db_dir}/$f" ]; then
                echo "ERROR: $f missing after Zenodo extraction."
                exit 1
            fi
            echo "  ✓ $f"
        done

        echo ""
        echo "╔══ [2/2] rpocDB v3.1 sequence files (GitHub)... ═══════════════"

        for pkg in dada2 vsearch kraken2; do
            wget --progress=bar:force:noscroll -q \
                 -O "{params.db_dir}/${{pkg}}.zip" \
                 "{params.rpocdb_base}/${{pkg}}/rpocDB_v3.1_${{pkg}}.fasta.zip"
            unzip -o -q "{params.db_dir}/${{pkg}}.zip" -d "{params.db_dir}/"
            rm "{params.db_dir}/${{pkg}}.zip"
        done

        mv "{params.db_dir}/rpocDB_v3.1_toGenus.fasta" "{params.db_dir}/rpocdb_v3.1_dada2_toGenus.fasta"
        mv "{params.db_dir}/rpocDB_v3.1_addSpecies.fasta" "{params.db_dir}/rpocdb_v3.1_addSpecies.fasta"
        rm -f "{params.db_dir}/rpocDB_v3.1_toSpecies.fasta"
        mv "{params.db_dir}/rpocDB_v3.1_vsearch.fasta" "{params.db_dir}/rpocdb_v3.1_vsearch.fasta"
        mv "{params.db_dir}/rpocDB_v3.1_kraken2.fasta" "{params.db_dir}/kraken2_amplicons.fasta"

        MISSING=0
        for f in \
            rpocdb_v3.1_dada2_toGenus.fasta \
            rpocdb_v3.1_addSpecies.fasta \
            rpocdb_v3.1_vsearch.fasta \
            kraken2_amplicons.fasta
        do
            if [ ! -f "{params.db_dir}/$f" ]; then
                echo "  ✗ Missing after download: $f"
                MISSING=$((MISSING+1))
            else
                echo "  ✓ $f"
            fi
        done

        if [ "$MISSING" -gt 0 ]; then
            echo ""
            echo "ERROR: $MISSING expected files missing after download."
            exit 1
        fi

        echo ""
        echo "Building Kraken2 database (one-time, requires internet)..."
        python scripts/build_kraken2_db.py \
            --db-dir {params.db_dir} \
            --threads {config[threads]}

        echo ""
        echo "╔══ Setup complete ══════════════════════════════════════════"
        echo "║  All databases ready in {params.db_dir}/"
        echo "╚════════════════════════════════════════════════════════════"
        date > {output.sentinel}
        """

# cutadapt: primer trimming
rule cutadapt_trim:
    input:
        r1 = R1,
        r2 = R2
    output:
        r1  = f"{TRIMMED_DIR}/{{sample}}{config['read1_suffix']}",
        r2  = f"{TRIMMED_DIR}/{{sample}}{config['read2_suffix']}",
        log = f"{TRIMMED_DIR}/{{sample}}_cutadapt.log"
    params:
        primer_f        = lambda wc: PRIMER_F,
        primer_r        = lambda wc: PRIMER_R,
        rc_primer_f     = lambda wc: RC_PRIMER_F,
        rc_primer_r     = lambda wc: RC_PRIMER_R,
        error_rate      = lambda wc: config["cutadapt"]["error_rate"],
        min_length      = lambda wc: config["cutadapt"]["minimum_length"],
        discard_flag    = lambda wc: "--discard-untrimmed" if PRIMERS_PRESENT else "",
        fwd_primer_args = lambda wc: (
            f"-g {PRIMER_F} -G {PRIMER_R}" if PRIMERS_PRESENT else ""
        )
    threads: config["threads"]
    shell:
        """
        cutadapt \
            {params.fwd_primer_args} \
            -a {params.rc_primer_r} \
            -A {params.rc_primer_f} \
            {params.discard_flag} \
            --error-rate {params.error_rate} \
            --minimum-length {params.min_length} \
            --cores {threads} \
            -o {output.r1} \
            -p {output.r2} \
            {input.r1} {input.r2} \
            > {output.log} 2>&1
        """

# dada2: ASV inference
rule run_dada2:
    input:
        trimmed_r1 = expand(
            f"{TRIMMED_DIR}/{{sample}}{config['read1_suffix']}", sample=SAMPLES
        ),
        trimmed_r2 = expand(
            f"{TRIMMED_DIR}/{{sample}}{config['read2_suffix']}", sample=SAMPLES
        )
    output:
        asv_table     = f"{config['output_dir']}/asv_table.tsv",
        seqtab_rds    = f"{INT}/seqtab.rds",
        asv_fasta     = f"{config['output_dir']}/asv_sequences.fasta",
        read_tracking = f"{config['output_dir']}/read_tracking.tsv",
        qc_plots      = f"{config['output_dir']}/qc_plots.pdf"
    params:
        fastq_dir    = TRIMMED_DIR,
        filtered_dir = FILTERED_DIR,
        amplicon_len = config["dada2"]["amplicon_len"],
        primer_len_f = config["dada2"]["primer_len_f"],
        primer_len_r = config["dada2"]["primer_len_r"],
        maxEE_F      = config["dada2"]["maxEE_F"],
        maxEE_R      = config["dada2"]["maxEE_R"],
        pool         = config["dada2"]["pool"],
        min_overlap  = config["dada2"]["min_overlap"],
        read_length  = config["dada2"]["read_length"],
        truncLen_F   = config["dada2"].get("truncLen_F", None),
        truncLen_R   = config["dada2"].get("truncLen_R", None)
    threads: config["threads"]
    script: "scripts/run_dada2.R"

# read tracking check, right after dada2. Feeds the retention table in the report.
# exit 1 = every sample failing, 2 = warnings only
rule check_read_tracking:
    input:
        tracking = f"{config['output_dir']}/read_tracking.tsv"
    output:
        qc_report = f"{config['output_dir']}/read_tracking_qc.tsv"
    params:
        warn_loss_pct = WARN_LOSS_PCT,
        fail_loss_pct = FAIL_LOSS_PCT,
    shell:
        """
        python scripts/check_read_tracking.py \
            --tracking       {input.tracking} \
            --output         {output.qc_report} \
            --warn_loss_pct  {params.warn_loss_pct} \
            --fail_loss_pct  {params.fail_loss_pct} \
        || EXIT=$?
        # exit 2 is just warnings
        if [ "${{EXIT:-0}}" -eq 2 ]; then
            echo "Read tracking: warnings present but continuing."
            exit 0
        fi
        exit ${{EXIT:-0}}
        """

# discarded reads: trimmed fastqs minus dada2 filtered fastqs, classified with
# Kraken2 to see if we threw away real signal or just off-target junk
rule classify_discarded_reads:
    input:
        trimmed   = expand(
            f"{TRIMMED_DIR}/{{sample}}{config['read1_suffix']}", sample=SAMPLES
        ),
        # needs dada2 to have finished
        asv_table = f"{config['output_dir']}/asv_table.tsv"
    output:
        fasta    = f"{INT}/discarded/discarded_reads.fasta",
        taxonomy = f"{config['output_dir']}/discarded/discarded_reads_taxonomy.tsv",
        report   = f"{config['output_dir']}/discarded/kraken_discarded_report.tsv",
        raw      = f"{INT}/discarded/kraken_discarded_raw.tsv"
    params:
        trimmed_dir  = TRIMMED_DIR,
        filtered_dir = FILTERED_DIR,
        samples      = " ".join(shlex.quote(s) for s in SAMPLES),
        read1_suffix = config["read1_suffix"],
        out_dir      = f"{config['output_dir']}/discarded",
        int_dir      = f"{INT}/discarded"
    threads: config["threads"]
    shell:
        """
        mkdir -p {params.out_dir} {params.int_dir}

        # 1. discarded reads into one fasta
        python scripts/extract_discarded_reads.py \
            --trimmed_dir  {params.trimmed_dir} \
            --filtered_dir {params.filtered_dir} \
            --output_fasta {output.fasta} \
            --read1_suffix {params.read1_suffix} \
            --samples      {params.samples}

        # 2. classify
        if [ -s {output.fasta} ]; then
            kraken2 --db {config[kraken_db]} \
                    --threads {threads} \
                    --use-names \
                    --report  {output.report} \
                    --output  {output.raw} \
                    --confidence 0.1 \
                    {output.fasta}
            python scripts/parse_kraken2_taxonomy.py \
                {output.raw} \
                {output.taxonomy} \
                {config[kraken_db]}
        else
            echo "No discarded reads found (all reads passed filterAndTrim)."
            touch {output.report} {output.raw}
            echo -e "ASV\tdomain\tphylum\tclass\torder\tfamily\tgenus\tspecies" \
                > {output.taxonomy}
        fi
        """

# kraken2 taxonomy of the ASVs
rule kraken2_taxonomy:
    input:
        fasta = f"{config['output_dir']}/asv_sequences.fasta"
    output:
        taxonomy_report = f"{INT}/kraken_output.tsv",
        taxonomy_table  = f"{INT}/asv_kraken2_taxonomy.tsv",
        raw_output      = f"{INT}/kraken_output_raw.tsv"
    threads: config["threads"]
    shell:
        """
        kraken2 --db {config[kraken_db]} \
                --threads {threads} \
                --use-names \
                --report {output.taxonomy_report} \
                --output {output.raw_output} \
                --confidence 0.1 \
                {input.fasta}
        python scripts/parse_kraken2_taxonomy.py \
            {output.raw_output} \
            {output.taxonomy_table} \
            {config[kraken_db]}
        """

# dada2 taxonomy
rule dada2_taxonomy:
    input:
        fasta  = f"{config['output_dir']}/asv_sequences.fasta",
        seqtab = f"{INT}/seqtab.rds"
    output:
        taxonomy = f"{INT}/asv_dada2_taxonomy.tsv"
    params:
        taxa_db = config["taxa_db"],
        addsp_db = config.get("addspecies_db", ""),
        min_boot = config.get("dada2", {}).get("min_boot", 50)
    shell:
        """
        Rscript scripts/assign_dada2_taxonomy.R \
            {input.fasta} {input.seqtab} {output.taxonomy} {params.taxa_db} \
            "{params.addsp_db}" {params.min_boot}
        """

# KO inference
rule infer_kos:
    input:
        asv_fasta  = f"{config['output_dir']}/asv_sequences.fasta",
        ko_fasta   = config["ko_db_fasta"],
        ko_npz     = config["ko_npz"],
        ko_genomes = config["ko_genomes"],
        ko_list    = config["ko_list"]
    output:
        tsv = f"{INT}/asv_predicted_kos.tsv"
    threads: config["threads"]
    shell:
        """
        python scripts/infer_kos.py \
            --asv_fasta          {input.asv_fasta} \
            --ko_fasta           {input.ko_fasta} \
            --ko_npz             {input.ko_npz} \
            --ko_genomes         {input.ko_genomes} \
            --ko_list            {input.ko_list} \
            --output             {output.tsv} \
            --threads            {threads} \
            --identity_threshold {config[identity_threshold]} \
            --min_coverage       {config[min_coverage]} \
            --top_n_hits         {config[ko_inference][top_n_hits]}
        """

# KO scores -> KEGG pathways (used by the PCA and the differential abundance test)
rule aggregate_ko_pathways:
    input:
        asv_table      = f"{config['output_dir']}/asv_table.tsv",
        ko_table       = f"{INT}/asv_predicted_kos.tsv",
        ko_pathway_map = "data/ko_pathway_map.tsv"
    output:
        f"{config['output_dir']}/pathway_abundance.tsv"
    shell:
        """
        python scripts/aggregate_ko_pathways.py \
            --asv_table      {input.asv_table} \
            --ko_table       {input.ko_table} \
            --ko_pathway_map {input.ko_pathway_map} \
            --output         {output}
        """

# vsearch species-level taxonomy (97% identity, 90% coverage by default),
# writes asv_vsearch_taxonomy.tsv
rule vsearch_species_taxonomy:
    input:
        asv_fasta = f"{config['output_dir']}/asv_sequences.fasta",
        ref_fasta = config.get("vsearch_db", config["taxa_db"])
    output:
        tsv = f"{INT}/asv_vsearch_taxonomy.tsv"
    threads: config["threads"]
    shell:
        """
        python scripts/vsearch_species.py \
            --asv_fasta    {input.asv_fasta} \
            --ref_fasta    {input.ref_fasta} \
            --output       {output.tsv} \
            --threads      {threads} \
            --identity     {config[vsearch_taxonomy][identity]} \
            --min_coverage {config[vsearch_taxonomy][min_coverage]} \
            --top_n        {config[vsearch_taxonomy][top_n]}
        """

# annotated ASV table: taxonomy columns, then vsearch columns, then counts and total.
# asv_table.tsv itself is left as is.
def _annotate_inputs(wildcards):
    d = dict(
        asv_table        = f"{config['output_dir']}/asv_table.tsv",
        primary_taxonomy = TAXONOMY_OUTPUT,
    )
    if VSEARCH:
        d["vsearch_taxonomy"] = f"{INT}/asv_vsearch_taxonomy.tsv"
    return d

rule annotate_asv_table:
    input:
        unpack(_annotate_inputs)
    output:
        annotated = f"{config['output_dir']}/asv_table_annotated.tsv"
    params:
        method = config["method"],
        vsearch_arg = (
            f"--vsearch_taxonomy {INT}/asv_vsearch_taxonomy.tsv"
            if VSEARCH else ""
        )
    shell:
        """
        python scripts/annotate_asv_table.py \
            --asv_table        {input.asv_table} \
            --primary_taxonomy {input.primary_taxonomy} \
            {params.vsearch_arg} \
            --output           {output.annotated} \
            --method           {params.method}
        """

# rarefaction always runs, metadata just colours by Group
def _rarefaction_inputs(wildcards):
    d = dict(asv_table=f"{config['output_dir']}/asv_table.tsv")
    if METADATA != "none":
        d["metadata"] = METADATA
    return d

rule rarefaction_curve:
    input:
        unpack(_rarefaction_inputs)
    output:
        f"{config['output_dir']}/diversity/rarefaction_curve.png"
    script: "scripts/rarefaction.py"

# HTML report
rule generate_report:
    input:
        asv_table        = f"{config['output_dir']}/asv_table.tsv",
        taxonomy         = TAXONOMY_OUTPUT,
        read_tracking    = f"{config['output_dir']}/read_tracking.tsv",
        read_tracking_qc = f"{config['output_dir']}/read_tracking_qc.tsv",
        asv_fasta        = f"{config['output_dir']}/asv_sequences.fasta",
        discarded_tax    = f"{config['output_dir']}/discarded/discarded_reads_taxonomy.tsv",
        ko_table         = f"{INT}/asv_predicted_kos.tsv",
        qc_plots         = f"{config['output_dir']}/qc_plots.pdf",
        rarefaction      = f"{config['output_dir']}/diversity/rarefaction_curve.png",
        config_yaml      = "config.yaml"
    output:
        html = f"{config['output_dir']}/report.html"
    params:
        metadata = METADATA if METADATA != "none" else ""
    shell:
        """
        python scripts/generate_report.py \
            --asv_table          {input.asv_table} \
            --taxonomy           {input.taxonomy} \
            --read_tracking      {input.read_tracking} \
            --read_tracking_qc   {input.read_tracking_qc} \
            --asv_fasta          {input.asv_fasta} \
            --discarded_taxonomy {input.discarded_tax} \
            --ko_table           {input.ko_table} \
            --qc_plots_pdf       {input.qc_plots} \
            --rarefaction_png    {input.rarefaction} \
            --config_yaml        {input.config_yaml} \
            --output             {output.html} \
            $([ -n "{params.metadata}" ] && echo "--metadata {params.metadata}" || true)
        """

# diversity and plots (need metadata)
if METADATA != "none":

    rule diversity_metrics:
        input:
            asv_table = f"{config['output_dir']}/asv_table.tsv",
            taxonomy  = TAXONOMY_OUTPUT,
            metadata  = METADATA
        output:
            alpha     = f"{config['output_dir']}/diversity/alpha_diversity.tsv",
            beta      = f"{config['output_dir']}/diversity/beta_diversity.tsv",
            beta_pcoa = f"{config['output_dir']}/diversity/beta_pcoa.png"
        script: "scripts/diversity.py"

    rule taxonomy_barplot:
        input:
            asv_table = f"{config['output_dir']}/asv_table.tsv",
            taxonomy  = TAXONOMY_OUTPUT,
            metadata  = METADATA
        output:
            f"{config['output_dir']}/taxonomy/taxonomy_barplot.png"
        script: "scripts/taxonomy_barplot.py"

    rule ko_pca:
        input:
            pathway_abundance = f"{config['output_dir']}/pathway_abundance.tsv",
            metadata          = METADATA
        output:
            png      = f"{config['output_dir']}/ko/ko_pca.png",
            loadings = f"{config['output_dir']}/ko/ko_pca_loadings.tsv"
        script: "scripts/ko_pca.py"

    rule pathway_diff_abundance:
        input:
            pathway_abundance = f"{config['output_dir']}/pathway_abundance.tsv",
            metadata          = METADATA
        output:
            f"{config['output_dir']}/ko/pathway_differential_abundance.tsv"
        shell:
            """
            python scripts/pathway_diff_abundance.py \
                --pathway_abundance {input.pathway_abundance} \
                --metadata          {input.metadata} \
                --output            {output}
            """

# krona chart
rule krona_chart:
    input:
        asv_table = f"{config['output_dir']}/asv_table.tsv",
        taxonomy  = TAXONOMY_OUTPUT
    output:
        krona = f"{config['output_dir']}/taxonomy/krona.html"
    shell:
        """
        python scripts/krona_chart.py {input.asv_table} {input.taxonomy} {output.krona}
        """

ruleorder: kraken2_taxonomy > dada2_taxonomy
