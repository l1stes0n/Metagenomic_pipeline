"""Per-sample metagenomic analysis; all scheduling is owned by Snakemake."""
import shlex
import sys
from pathlib import Path

from snakemake.utils import min_version

min_version("9.0")
configfile: "config/config.yaml"
configfile: "config/databases.yaml"

WORKFLOW_ROOT = Path(workflow.basedir).resolve()
sys.dont_write_bytecode = True
sys.path.insert(0, str(WORKFLOW_ROOT / "workflow"))
from configuration import load_samples, megahit_memory, megahit_preset_option, validate_config
from environments import active_tool_executables, configure_conda, resolve_environments

ROOT = validate_config(config)
configure_conda(config["software"])
SAMPLE_DATA = load_samples(config["samples"])
SAMPLES = list(SAMPLE_DATA)
ASSEMBLY_TOOL = config["assembly"].get("tool", "spades")
DREP_SAMPLE = config.get("drep", {}).get("sample", False)
DREP_CROSS = config.get("drep", {}).get("cross_sample", False)
DREP_ENABLED = DREP_SAMPLE or DREP_CROSS
MAGS_COMPLETENESS = config.get("mags", {}).get("completeness", 50)
MAGS_CONTAMINATION = config.get("mags", {}).get("contamination", 10)
QC_ENABLED = config["qc"]["enabled"]
REFINEMENT_ENABLED = config["refinement"]["enabled"]
REFINEM_ENABLED = config["refinem"]["enabled"] and REFINEMENT_ENABLED
ABUNDANCE_CONTIG = config["abundance"]["contig"]
ABUNDANCE_GENOME = config["abundance"]["genome"]
BINNERS = config["binning"]["tools"]
BAKTA_ENABLED = config["analysis"]["bakta"]
DISABLED = {
    tool
    for tool, enabled in (
        ("fastp", QC_ENABLED),
        ("binette", REFINEMENT_ENABLED),
        ("refinem", REFINEM_ENABLED),
        ("coverm", ABUNDANCE_CONTIG or ABUNDANCE_GENOME),
        ("gtdbtk", config["analysis"]["gtdbtk"]),
        ("pyrodigal", config["analysis"]["genes"]),
        ("checkm", config["analysis"]["checkm"]),
        ("checkm2", config["analysis"]["checkm2"] or DREP_ENABLED or REFINEM_ENABLED),
        ("bakta", BAKTA_ENABLED),
        ("drep", DREP_ENABLED),
    )
    if not enabled
}
ACTIVE_TOOLS = active_tool_executables(ASSEMBLY_TOOL, BINNERS, DISABLED)
ENVS = resolve_environments(config["environments"], WORKFLOW_ROOT, ACTIVE_TOOLS)
PYTHON = sys.executable
BIN_UTILS = str(WORKFLOW_ROOT / "workflow/scripts/bin_utils.py")

shell.executable("/bin/bash")
# Setting a custom prefix replaces Snakemake's default Bash strict mode.
shell.prefix("set -euo pipefail; source " + shlex.quote(str(WORKFLOW_ROOT / "workflow/scripts/common.sh")) + "; ")


def setting(step, key):
    if key == "partition":
        name = config["resources"][step][key]
        return config["partitions"].get(name, name)
    return config["resources"][step].get(key, 0 if key == "gpus" else None)


def threshold(key):
    # Binette accepts integer quality thresholds.
    return str(config["refinement"][key])


QC = ROOT + "/01_qc/{sample}"
ASSEMBLY = ROOT + "/02_assembly/{sample}"
INDEX = ROOT + "/03_mapping/{sample}/reference"
BAM = ROOT + "/03_mapping/{sample}/assembly.bam"
BINNING = ROOT + "/04_binning/{sample}"
REFINEMENT = ROOT + "/05_refinement/{sample}"
REFINEMENT_MAGS = ROOT + "/05_refinement_mags/{sample}"
MAGS_READY = ROOT + "/05_mags_ready/{sample}"
REFINEM = ROOT + "/05_refinem/{sample}"
MAGS = ROOT + "/06_mags/{sample}"
MAGS_SOURCE = ROOT + "/06_drep/{sample}/mags" if DREP_SAMPLE else MAGS
STATUS = ROOT + "/status/{sample}.tsv"
STATUS_SUMMARY = ROOT + "/status/summary.tsv"

MAGS_BINS_SUBDIR = "bins"
if not REFINEMENT_ENABLED:
    # Validation requires a single binner when refinement is disabled.
    MAGS_BINS = BINNING + "/" + BINNERS[0]
    BINNER_MAGS_SUBDIR = BINNERS[0] + "_bins"


def mags_checkpoint_output(sample):
    if REFINEM_ENABLED:
        return checkpoints.mags_qc.get(sample=sample).output
    if REFINEMENT_ENABLED:
        return checkpoints.filter_final_mags.get(sample=sample).output
    return checkpoints.mags_ready.get(sample=sample).output


def mags_bins(wildcards):
    return mags_checkpoint_output(wildcards.sample)[0]


def samples_with_mags():
    # A sample without qualified MAGs completes successfully; its MAG steps are skipped.
    included = []
    for sample in SAMPLES:
        bins = Path(mags_checkpoint_output(sample)[0]) / MAGS_BINS_SUBDIR
        if any(bins.iterdir()):
            included.append(sample)
    return included


def sample_targets(wildcards):
    sample = wildcards.sample
    targets = [STATUS.replace("{sample}", sample)]
    bins = Path(mags_checkpoint_output(sample)[0]) / MAGS_BINS_SUBDIR
    if any(bins.iterdir()):
        targets.append(MAGS.replace("{sample}", sample))
        if ABUNDANCE_GENOME:
            targets.append((ROOT + "/09_abundance/{sample}/genome.tsv").replace("{sample}", sample))
        for enabled, folder in (("gtdbtk", "07_taxonomy"), ("genes", "08_genes"), ("bakta", "13_bakta"),
                                ("checkm", "10_checkm"), ("checkm2", "11_checkm2")):
            if config["analysis"][enabled]:
                targets.append((ROOT + "/" + folder + "/{sample}").replace("{sample}", sample))
    if ABUNDANCE_CONTIG:
        targets.append((ROOT + "/09_abundance/{sample}/contig.tsv").replace("{sample}", sample))
    return targets


def sample_status_rows():
    rows = []
    for sample in SAMPLES:
        path = Path(ROOT) / "status" / f"{sample}.tsv"
        if path.exists():
            lines = path.read_text().splitlines()
            if len(lines) > 1:
                _, outcome, detail = lines[1].split("\t")
                rows.append((sample, outcome, detail))
                continue
        rows.append((sample, "software_failure", "no status recorded"))
    return rows


def print_sample_status():
    print("sample\toutcome\tdetail")
    for row in sample_status_rows():
        print("\t".join(row))


def per_sample_status_path(sample):
    if REFINEM_ENABLED:
        return Path(REFINEM.replace("{sample}", sample)) / "qc" / "sample_status.tsv"
    if REFINEMENT_ENABLED:
        return Path(REFINEMENT_MAGS.replace("{sample}", sample)) / "sample_status.tsv"
    return Path(MAGS_READY.replace("{sample}", sample)) / "sample_status.tsv"


onsuccess:
    print_sample_status()


onerror:
    for sample in SAMPLES:
        status_file = Path(ROOT) / "status" / f"{sample}.tsv"
        if status_file.exists():
            continue
        status_file.parent.mkdir(parents=True, exist_ok=True)
        source = per_sample_status_path(sample)
        if source.exists():
            status_file.write_text(source.read_text())
        else:
            status_file.write_text("sample\toutcome\tdetail\n"
                                   f"{sample}\tsoftware_failure\tworkflow failed before this sample completed\n")
    summary = Path(ROOT) / "status" / "summary.tsv"
    summary.parent.mkdir(parents=True, exist_ok=True)
    with summary.open("w") as handle:
        handle.write("sample\toutcome\tdetail\n")
        for row in sample_status_rows():
            handle.write("\t".join(row) + "\n")
    print_sample_status()


wildcard_constraints:
    sample="(?:" + "|".join(__import__("re").escape(s) for s in SAMPLES) + ")"


def status_source(wildcards):
    return str(Path(mags_checkpoint_output(wildcards.sample)[0]) / "sample_status.tsv")


def status_report(wildcards):
    if REFINEM_ENABLED or REFINEMENT_ENABLED:
        return str(Path(mags_checkpoint_output(wildcards.sample)[0]) / "bin_quality.tsv")
    return ""


rule sample_status:
    input:
        bins=mags_bins
    output:
        status=STATUS
    threads: 1
    resources:
        slurm_partition=setting("prepare_mags", "partition"),
        runtime=setting("prepare_mags", "runtime"),
        slurm_account=config["slurm_account"]
    params:
        source=status_source,
        report=status_report
    log: "logs/sample_status/{sample}.log"
    shell:
        r"""
        limit_threads 1
        {{
            mkdir -p "$(dirname {output.status:q})"
            if [[ -s {params.source:q} ]]; then
                cp {params.source:q} {output.status:q}
                exit 0
            fi
            total=$(count_fasta {input.bins:q})
            rows=0
            report={params.report:q}
            if [[ -n "$report" && -s "$report" ]]; then
                rows=$(tail -n +2 "$report" | wc -l)
            fi
            if (( total > 0 )); then
                write_sample_status {output.status:q} {wildcards.sample} ok "$total MAG(s)"
            elif (( rows > 0 )); then
                write_sample_status {output.status:q} {wildcards.sample} no_qualified_mags "0 of $rows bins passed"
            elif [[ -n "$report" ]]; then
                write_sample_status {output.status:q} {wildcards.sample} no_bins "no bins before quality filtering"
            else
                write_sample_status {output.status:q} {wildcards.sample} no_bins "no bins from binner"
            fi
        }} > {log:q} 2>&1
        """


rule status_summary:
    input:
        expand(STATUS, sample=SAMPLES)
    output:
        STATUS_SUMMARY
    threads: 1
    resources:
        slurm_partition=setting("prepare_mags", "partition"),
        runtime=setting("prepare_mags", "runtime"),
        slurm_account=config["slurm_account"]
    log: "logs/status_summary.log"
    shell:
        r"""
        limit_threads 1
        {{
            printf 'sample\toutcome\tdetail\n' > {output:q}
            for status in {input:q}; do
                tail -n +2 "$status" >> {output:q}
            done
        }} > {log:q} 2>&1
        """


rule sample_results:
    input:
        sample_targets
    output:
        touch(ROOT + "/.sample_done/{sample}")


ALL_TARGETS = expand(ROOT + "/.sample_done/{sample}", sample=SAMPLES) + [STATUS_SUMMARY]
if DREP_CROSS:
    ALL_TARGETS.append(ROOT + "/12_drep/mags")


rule all:
    input:
        ALL_TARGETS
    default_target: True

include: "workflow/rules/preprocess.smk"
include: "workflow/rules/environments.smk"
include: "workflow/rules/databases.smk"
include: "workflow/rules/binning.smk"
include: "workflow/rules/refinem.smk"
include: "workflow/rules/drep.smk"
include: "workflow/rules/downstream.smk"
