# Metagenomic Snakemake Workflow

**English** | [简体中文](README.zh-CN.md)

A Snakemake workflow for paired-end metagenomic data, providing per-sample assembly, parallel binning, MAG refinement, taxonomy, gene prediction, quality assessment, and abundance estimation. It supports multiple samples, resumable execution, and automated software and database deployment.

The workflow integrates fastp, metaSPAdes, MEGAHIT, minibwa, samtools, COMEBin, SemiBin2, MetaCAT, MetaBAT2, MaxBin2, Binette, RefineM, dRep, GTDB-Tk, Pyrodigal, Bakta, CheckM, CheckM2, and CoverM.

## Workflow Overview

```text
    Paired-end FASTQ
            │
            ▼
       fastp (QC)
            │
            ▼
     filtered reads
            │
            ├───────────────────────────────────────┐
            │                                       │
            ▼                                       │
  metaSPAdes/MEGAHIT (assembly)                     │
            │                                       │
            ▼                                       │
     scaffolds.fasta                                │
            │                                       │
            ▼                                       │
      minibwa index                                 │
            │                                       │
            └────────────► minibwa map ◄────────────┘
                                │
                                ▼
                      samtools sort / index
                          assembly.bam
                                │
        ┌───────────────────────┴───────────────────────┬─────────┐
        │                                               │         │
   selected binners (binning.tools)              CoverM contig    │
        │                                          (from BAM)     │
        └───────────────────────┬                                 │
                                ▼                                 │
                 Binette + CheckM2 (refinement)                   │
                                │                                 │
                                ▼                                 │
                     RefineM scaffold_stats ◄─────────────────────┘
                                │
                                ▼
                        RefineM outliers
                                │
                                ▼
                       RefineM filter_bins
                                │
                                ▼
                 dRep (within-sample, optional)
                                │
                                ▼
                         Final MAGs (.fna)
                                │
      ┌────────────┬────────────┼────────────┬───────────────┐
      │            │            │            │               │
   GTDB-Tk   Pyrodigal/Bakta   CheckM       CheckM2      CoverM genome
  taxonomy       genes         QA           QA           abundance
      │            │            │            │               │
      └────────────┴────────────┼────────────┴───────────────┘
                                ▼
                  dRep (cross-sample, optional)
                                │
                                ▼
                         results/ + logs/
```

Read QC, bin refinement, and abundance are optional branches; see [Optional Branches](#optional-branches).

## Installation and Initial Configuration

Run the workflow from a submission node with access to Slurm. The workflow directory, reads, databases, and Conda environments must reside on a shared filesystem visible from compute nodes.

The following Slurm commands must be available:

- `sbatch`
- `squeue`
- `sacct`
- `scancel`

The `sacct` command must be able to query completed jobs.

Avoid spaces in project, environment, and database paths. Although the workflow quotes paths, some third-party tools, including Binette, do not fully support paths containing spaces.

```bash
cd /path/to/snakemake
conda env create -f environment.yaml
conda activate metagenomic-workflow
```

The control environment uses Snakemake 9 and the Slurm executor plugin. Tool-specific environments are defined by the YAML files below and created automatically; Conda deployment is enabled by the supplied Slurm profile.

| Environment | Configuration file |
| --- | --- |
| fastp | `workflow/envs/fastp.yaml` |
| spades | `workflow/envs/spades.yaml` |
| megahit | `workflow/envs/megahit.yaml` |
| minibwa | `workflow/envs/minibwa.yaml` |
| comebin | `workflow/envs/comebin.yaml` |
| semibin2 | `workflow/envs/semibin2.yaml` |
| metacat | `workflow/envs/metacat.yaml` |
| metabat2 | `workflow/envs/metabat2.yaml` |
| maxbin2 | `workflow/envs/maxbin2.yaml` |
| binette | `workflow/envs/binette.yaml` |
| refinem | `workflow/envs/refinem.yaml` |
| gtdbtk | `workflow/envs/gtdbtk.yaml` |
| pyrodigal | `workflow/envs/pyrodigal.yaml` |
| bakta | `workflow/envs/bakta.yaml` |
| checkm | `workflow/envs/checkm.yaml` |
| checkm2 | `workflow/envs/checkm2.yaml` |
| drep | `workflow/envs/drep.yaml` |
| coverm | `workflow/envs/coverm.yaml` |

To pre-install all tool environments:

```bash
snakemake prepare_environments \
  --cores 1 \
  --software-deployment-method conda
```

This target creates and verifies only the environments required by enabled branches.

To create environments without running command-availability checks:

```bash
snakemake prepare_environments \
  --cores 1 \
  --software-deployment-method conda \
  --conda-create-envs-only
```

This step is optional: a full run creates all environments required by its DAG.

The default environment cache is `.snakemake/conda/`. To place it on shared storage, use a common prefix for both installation and production runs:

```bash
snakemake prepare_environments \
  --cores 1 \
  --software-deployment-method conda \
  --conda-prefix /shared/conda/snakemake-envs
```

Internet access is required during initial environment installation.

### Using Existing Environments

Replace entries under `environments` in `config/config.yaml`, or use `config/environments.local.yaml` as a local override:

```yaml
environments:
  minibwa: my-minibwa
  comebin: /shared/conda/envs/comebin
  metacat: /shared/conda/envs/metacat
  coverm: workflow/envs/coverm.yaml
```

Run with the override file:

```bash
snakemake prepare_environments \
  --cores 1 \
  --software-deployment-method conda \
  --configfile config/environments.local.yaml

snakemake \
  --workflow-profile slurm \
  --configfile config/environments.local.yaml
```

A YAML path defines an environment managed by Snakemake. A plain environment name or directory activates an existing environment without reinstalling it or running post-deploy hooks. Existing environments must be available on compute nodes and provide all required commands and dependencies, including samtools for minibwa and CuPy for MetaCAT. Relative YAML paths are resolved from the workflow directory; environment-directory values support absolute paths, `~`, and environment variables.

See the [Snakemake documentation on integrated package management and post-deployment scripts](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html).

### GPU Installation and Runtime Requirements

The default GPU software stack targets Linux x86_64. The configured runtime baseline on GPU nodes is:

- **glibc 2.28 or newer**
- **NVIDIA driver 560.35.05 or newer**

COMEBin uses CUDA 12.6 PyTorch, and MetaCAT uses CUDA 12.6 CuPy. The CUDA 12.0 build used by SemiBin2 can run with the same driver baseline.

The driver requirement follows the [NVIDIA CUDA 12.6 Update 3 release notes](https://docs.nvidia.com/cuda/archive/12.6.3/cuda-toolkit-release-notes/index.html). Different cluster configurations can be supported by supplying existing environments or custom YAML definitions.

The following configuration allows Conda to resolve GPU environments on a submission node without a GPU:

```yaml
software:
  conda_cuda_override: "12.6"
```

This setting affects Conda dependency resolution only. It does not install drivers or configure Slurm. An external `CONDA_OVERRIDE_CUDA` takes precedence; an empty value enables automatic detection.

Each GPU binning job validates CUDA after allocation and fails instead of silently falling back to the CPU.

### Required Configuration Files

Edit the following files before running the workflow:

- `config/samples.tsv`: one sample per row, with tab-separated columns `sample`, `r1`, and `r2`. FASTQ and gzip-compressed FASTQ files are supported. Relative paths are resolved against the directory containing the TSV file; absolute paths are recommended. Sample IDs must be unique, start with a letter or number, and contain only letters, numbers, periods, underscores, and hyphens.
- `config/config.yaml`: review partitions, analysis parameters, and any existing software-environment overrides.
- `config/databases.yaml`: select automatic database downloads or existing databases and configure shared-storage paths.

Example `config/samples.tsv`:

```tsv
sample	r1	r2
sampleA	/data/sampleA_R1.fastq.gz	/data/sampleA_R2.fastq.gz
sampleB	/data/sampleB_R1.fastq.gz	/data/sampleB_R2.fastq.gz
```

> [!NOTE]
> Verify available partitions with `sinfo -o '%P %c %l'`. Partition names do not determine the CPU or memory resources requested by a rule.

## Database Management

The `prepare_database` rule downloads and installs the databases with resumable downloads. Each of the three shared databases is prepared once and reused by all samples. The Bakta database is downloaded from a pinned URL, installed with Bakta's own `bakta_db install`, and finished with `amrfinder_update`.

| Database | Pinned release | Used by |
| --- | --- | --- |
| GTDB-Tk | R226 | GTDB-Tk 2.6.1 taxonomy assignment |
| CheckM | 2015_01_16 | COMEBin final filtering and independent CheckM1 quality assessment |
| CheckM2 | Zenodo 14897628, Version 3 | Binette refinement and independent CheckM2 quality assessment |
| Bakta | Zenodo 14916843, DB v6.0 (light/full) | Bakta annotation branch |

Download URLs and versions are centralized in `config/databases.yaml`.

- GTDB-Tk compatibility follows the [official database installation documentation](https://ecogenomics.github.io/GTDBTk/installing/index.html).
- CheckM uses the pinned [CheckM archive](https://zenodo.org/records/7401545).
- CheckM2 uses the pinned [CheckM2 archive](https://zenodo.org/records/14897628).
- Bakta uses a pinned [Bakta database archive](https://zenodo.org/record/14916843); `databases.bakta.url` selects `db-light.tar.xz` or `db.tar.xz`.

On the first run, prepare the databases on a node with internet access and write access to shared storage:

```bash
snakemake prepare_databases --cores 4
```

Database preparation always runs on the node executing Snakemake, never as cluster jobs, because downloads and installation require internet access that compute nodes may not provide. Run the command on a login or submit node with network access.

Database preparation is included in the full DAG. The explicit `prepare_databases` target prepares the three shared databases and, when `analysis.bakta` is enabled, the Bakta database; a normal run prepares only those required by enabled branches. An existing Bakta directory (`mode: existing`) is only validated locally by the `prepare_databases` run, without a cluster job.

GTDB is large. Reserve enough space for the compressed archive, the temporary extraction directory, and the final database. Downloaded archives are retained under `.downloads/` in each database's parent directory to support resumption and reuse.

### Reusing Existing Databases

Existing read-only databases can be configured as follows:

```yaml
databases:
  gtdbtk:
    mode: existing
    path: /shared/db/gtdbtk/r226
    version: r226
  checkm:
    mode: existing
    path: /shared/db/checkm/2015_01_16
    version: "2015_01_16"
  checkm2:
    mode: existing
    path: /shared/db/checkm2/CheckM2_database
    version: "3"
  bakta:
    mode: existing
    path: /shared/db/bakta/v6.0/db-light
    version: "6.0"
```

Each `path` must point to the actual database root:

- The CheckM2 root must directly contain `uniref100.KO.1.dmnd`.
- The GTDB-Tk root must directly contain `metadata/`, `markers/`, and the other required directories. Do not point to their parent directory.
- The Bakta root must be the installed database directory containing `version.json`, `bakta.db`, and a populated `amrfinderplus-db/`.

Existing-database mode validates the required paths and files. GTDB releases other than R226 require a compatible GTDB-Tk environment. Use a new version-specific directory when changing database releases.

Database entries are only read by the branches that use them, so databases that are not used can be omitted entirely. Bakta's `type` and `url` are only needed for downloads; an existing Bakta database needs `mode: existing`, `path`, and `version` only, and is validated locally by `snakemake prepare_databases` (no cluster job).

Readiness records are stored under:

```text
results/00_databases/*.ready.json
```

If a database is manually moved, deleted, or damaged, rerun the preparation rule and force validation:

```bash
snakemake prepare_databases \
  --cores 4 \
  --forcerun prepare_database
```

Do not retain a readiness record after removing its database. RefineM filters bins by genome properties, independent of any taxonomic reference database.

COMEBin additionally requires the CheckM1 database for final candidate filtering.

## Slurm CPU and Partition Handling

**Snakemake `threads` is the single source of truth for CPU requests.**

The profile uses the official [Slurm executor plugin](https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/slurm.html), which maps rule resources to `sbatch` arguments: `threads` to `--cpus-per-task`, `resources.slurm_partition` to `--partition`, `resources.gpu` to `--gpus`, `runtime` (minutes) to `--time`, and `slurm_account` to `--account`. Change `resources.<rule>.threads` or use `--set-threads` to override CPU allocation. Application-level concurrency arguments are derived from the same thread count and do not read `SLURM_CPUS_PER_TASK`.

Because `mem_mb` and `disk_mb` default to `0`, no `--mem` request is sent. The `constraint` resource is never set, so no `--constraint` or Slurm feature request is passed. Each compute job uses one node and one task.

If `slurm_account` is empty, the executor plugin infers the account from Slurm accounting; set `slurm_account` in `config/config.yaml` to pin a specific account.

The plugin does not sanitize inherited `SBATCH_*` or `SLURM_*` variables; start Snakemake from a clean environment if your site presets such variables.

`assembly.memory_gb` sets only the metaSPAdes application memory limit (`metaspades.py -m`), and `assembly.megahit_memory_gb` only the MEGAHIT one (`megahit -m`); neither is a Slurm memory request. Size them to the memory available on assembly nodes.

The mapping job requests the sum of the `mapping` and `sort_bam` thread budgets: minibwa receives `mapping.threads - 2` workers (it may create two additional I/O threads), and `samtools sort` receives `sort_bam.threads - 1` threads. The alignments are piped directly into `samtools sort`, so no intermediate SAM file is written.

Only the sorted BAM and its index are kept. Steps that use process pools restrict BLAS and OpenMP library threads to prevent nested concurrency from multiplying the requested CPU count.

See the [minibwa threading documentation](https://github.com/lh3/minibwa/blob/master/minibwa.1).

## Execution, Resumption, and Logs

Run all commands from the workflow directory. After configuring real FASTQ paths, start the analysis:

```bash
snakemake \
  --workflow-profile slurm \
  --jobs 20
```

`--jobs` limits concurrent jobs, while each rule's `threads` value controls its CPU request. Run Snakemake in `tmux` for long analyses. Rerun the same command to resume; the profile enables `rerun-incomplete`. It also enables `keep-going`: a failed job stops only the samples that depend on it, other samples continue, and the run exits with a non-zero status after listing the failed jobs. Failed jobs are retried twice, and `slurm-requeue` lets Slurm requeue them when the cluster allows it.

MAG availability is decided by a checkpoint, so `--dry-run` lists the workflow only up to the MAG quality filter; downstream jobs for samples with MAGs are added after it runs.

After the run finishes, or after a failure, summarize the run in a self-contained HTML report (statistics, provenance, and available results):

```bash
snakemake --report report.html
```

Example resource overrides:

```bash
snakemake \
  --workflow-profile slurm \
  --jobs 10 \
  --set-threads \
    assembly=48 \
    mapping=24 \
    refinement=24 \
    refinem_stats=12 \
    gtdbtk=24 \
  --set-resources \
    assembly:partition=x86_64_8cpu \
    assembly:runtime=5760
```

Log locations:

- External program logs: `logs/<rule>/<sample>.log`
- Slurm job logs: `logs/slurm/`
- Database preparation logs: `results/logs/databases/`

Job status is queried from Slurm accounting (`sacct`). Terminal failure states such as `FAILED`, `TIMEOUT`, and `OUT_OF_MEMORY` are reported as job failures; nodes that fail during a run are recorded, excluded from later submissions, and reported at the end.

Slurm job names are the workflow run UUID; the rule and wildcards of each job are stored in the Slurm comment (`rule_<rule>_wildcards_<wildcards>`). To inspect jobs with readable metadata:

```bash
squeue -u "$USER" -o "%.10i %.32j %.45k %.10T %.10M"
```

## Analysis Parameters and Outputs

### Optional Branches

| Setting | Default | Branch |
| --- | --- | --- |
| `qc.enabled` | `true` | Read quality control |
| `assembly.tool` | `spades` | Assembly |
| `binning.tools` | all five binners | Binning |
| `refinement.enabled` | `true` | Binette refinement and RefineM filtering |
| `refinem.enabled` | `true` | RefineM filtering |
| `drep.sample` | `false` | Within-sample dRep dereplication |
| `drep.cross_sample` | `false` | Cross-sample dRep dereplication |
| `analysis.gtdbtk` | `true` | GTDB-Tk taxonomy |
| `analysis.genes` | `true` | Gene prediction |
| `analysis.bakta` | `false` | Bakta annotation |
| `analysis.checkm` | `true` | Independent CheckM assessment |
| `analysis.checkm2` | `true` | Independent CheckM2 assessment |
| `abundance.contig` | `true` | CoverM contig abundance |
| `abundance.genome` | `true` | CoverM genome abundance |

Disabled branches add no jobs to the DAG and are excluded from `prepare_environments`.

### Quality Control

fastp enables paired-end adapter detection by default, requires a qualified-base threshold of Q20, and retains reads with a minimum length of 50 bases. Host removal is not performed. Clean reads are written as gzip-compressed FASTQ files.

Set `qc.enabled: false` to skip fastp: assembly and mapping consume the raw reads listed in `config/samples.tsv`, no `01_qc/` output is produced, and the fastp environment is not prepared.

Quality-control parameters are configured under `qc`. See the [fastp documentation](https://github.com/OpenGene/fastp).

### Assembly

Assembler selection is controlled by `assembly.tool`:

- `spades` (default): metaSPAdes in `--only-assembler` mode; `assembly.kmers` sets the k-mer list and `assembly.memory_gb` the memory limit (`-m`).
- `megahit`: MEGAHIT with `--min-contig-len` from `assembly.min_contig_len` (default 1000) and the memory limit `assembly.megahit_memory_gb` (default 0.9). Values below 1 are fractions of total memory passed to `-m` unchanged; values of 1 or more are GB converted to bytes. `assembly.megahit_preset` optionally selects `meta-sensitive` or `meta-large` for `--presets`; empty omits the parameter. All other MEGAHIT parameters keep their defaults.

Both assemblers write `02_assembly/<sample>/scaffolds.fasta`; MEGAHIT intermediate files are removed after assembly.

See the [SPAdes](https://github.com/ablab/spades) and [MEGAHIT](https://github.com/voutcn/megahit) documentation.

### Mapping

minibwa indexes the assembly, and the quality-controlled reads are mapped back to it. The alignments are piped directly into `samtools sort` and then indexed, so no intermediate SAM file is written. The output is `03_mapping/<sample>/assembly.bam` with its `.bai` index. The same BAM is reused by binning, RefineM, and CoverM.

See the [minibwa documentation](https://github.com/lh3/minibwa).

### Binning

The binners listed in `binning.tools` run in parallel on every sample (default: COMEBin, SemiBin2, MetaCAT, MetaBAT2, and MaxBin2); GPU binners validate GPU availability before starting:

- **COMEBin** applies contrastive multi-view representation learning to the assembly and BAM, and additionally requires the CheckM database.
- **SemiBin2** runs `single_easy_bin` with the global environment model.
- **MetaCAT** performs coverage calculation, seeding, and clustering in sequence.
- **MetaBAT2** bins with `metabat2` using a shared per-contig depth file.
- **MaxBin2** runs `run_MaxBin.pl` with the same depth converted to its abundance format.

`binning.metabat2_min_contig_len` (default 1500) and `binning.maxbin2_min_contig_length` (default 1000) set the minimum contig lengths; all other parameters keep tool defaults. The depth step runs only when MetaBAT2 or MaxBin2 is selected, and only the selected binner environments are prepared.

Each tool's output is normalized to FASTA (`.fa`) with unchanged contig IDs under `04_binning/<sample>/{comebin,semibin2,metacat,metabat2,maxbin2}/`.

See the [COMEBin](https://github.com/ziyewang/COMEBin), [SemiBin2](https://github.com/BigDataBiology/SemiBin), [MetaCAT](https://github.com/liu-congcong/MetaCAT), [MetaBAT2](https://bitbucket.org/berkeleylab/metabat), and [MaxBin2](https://sourceforge.net/projects/maxbin2/) repositories.

### Bin Refinement

Binette generates candidate bins through intersections, differences, and unions of multiple bin sets and scores them with CheckM2.

Set `refinement.enabled: false` to skip Binette and all RefineM filtering. This mode requires exactly one binner in `binning.tools` and `refinem.enabled: false`; final MAGs are that binner's normalized bins under `04_binning/<sample>/<binner>/<binner>_bins`, without post-binning quality filtering.

The `refinement` section controls completeness, contamination, contamination-score weighting, and bin-length limits.

See the [pinned Binette parameter implementation](https://github.com/genotoul-bioinfo/Binette/blob/v1.2.1/binette/main.py).

### RefineM Filtering

RefineM runs the following three-stage workflow by default:

```text
scaffold_stats -> outliers -> filter_bins
```

It uses the assembly FASTA, Binette bins, and the original assembly BAM. Default filtering criteria are:

- 98th percentile for GC-content and tetranucleotide distributions
- 50% mean absolute percentage error for coverage
- A contig is filtered when it is an outlier for any enabled criterion
- Correlation-based filtering is disabled for single-sample coverage with a threshold of `-2`

RefineM requires `refinement.enabled: true`. Configure these values under `refinem`, or set `enabled: false` to disable filtering. Empty bins are removed and recorded in `bin_retention.tsv`; the rule fails if no bins remain.

Because RefineM removes contigs, it can lower a bin's completeness. The filtered bins are therefore re-assessed with CheckM2 before the final MAGs are exported: bins below `mags.completeness` (default 50) or above `mags.contamination` (default 10) are removed and listed in `bin_quality.tsv`. When RefineM is disabled, Binette's final bins are filtered by the same `mags` thresholds using Binette's quality report.

See the [official RefineM contamination-identification workflow](https://github.com/donovan-h-parks/RefineM#identifying-potential-contamination).

### dRep Dereplication

dRep is optional and controlled by `drep.sample` and `drep.cross_sample` (both disabled by default).

- Within-sample (`drep.sample`): each sample's normalized MAGs are quality-checked with CheckM2 and dereplicated before the downstream branches, which then read `06_drep/<sample>/mags/`.
- Cross-sample (`drep.cross_sample`): the final per-sample MAGs of all samples are pooled and dereplicated into `12_drep/mags/`.

Thresholds are configured under `drep`: `ani` (`-sa`, default 0.95), `coverage` (`-nc`, default 0.1), `completeness` (`-comp`, default 50), `contamination` (`-con`, default 10), and `min_length` (`-l`, default 50000). CheckM2 quality is passed through `--genomeInfo` and all other dRep settings keep their defaults. The pre-dereplication CheckM2 reports are separate from the downstream CheckM and CheckM2 branches.

See the [dRep documentation](https://drep.readthedocs.io/en/latest/).

### Final Quality Assessment

CheckM and CheckM2 reassess the final MAGs **after RefineM filtering**. Binette's intermediate quality table describes pre-filtering bins only.

Because RefineM may reduce both contamination and completeness, the post-RefineM CheckM2 filter described above drops bins below the `mags` thresholds before export. Use the final CheckM and CheckM2 reports for downstream decisions.

The `analysis` configuration can disable the following branches:

- GTDB-Tk taxonomy
- Gene prediction
- Bakta annotation
- Independent CheckM assessment
- Independent CheckM2 assessment

Disabling the independent CheckM2 branch does not remove Binette's dependency on the CheckM2 database. Disabling the independent CheckM branch does not remove COMEBin's dependency on the CheckM1 database. The post-RefineM quality filter also uses CheckM2, so its database is still needed whenever RefineM filtering runs.

### Sample Status and Empty Results

A successful tool run can legitimately produce no bins or no qualified MAGs. These outcomes are recorded per sample and their MAG-dependent steps are skipped, while other samples continue.

Each sample receives `results/status/<sample>.tsv` with one of the outcomes below; the same rows are aggregated in `results/status/summary.tsv`.

| Outcome | Meaning |
| --- | --- |
| `ok` | At least one MAG passed the quality filters |
| `no_bins` | No bins were produced, or none survived RefineM filtering |
| `no_qualified_mags` | Bins were produced but none passed the `mags` thresholds |
| `software_failure` | A tool or rule failed; the run exits with a non-zero status |

The same table is printed in the terminal when the run finishes. When RefineM is disabled, the `mags` thresholds are applied to Binette's final bins; when refinement is disabled, the single binner's output is used directly. If the run fails, samples that completed keep their recorded outcome and remaining samples are recorded as `software_failure`. Samples without MAGs are skipped by MAG-dependent branches, cross-sample dRep uses the samples with MAGs, and contig abundance still runs for every sample.

MAG targets are resolved per sample, so a software failure in one sample does not block the other samples' MAG-dependent branches. A sample that fails before or at its MAG checkpoint has no resolved MAG set; cross-sample dRep then cannot include it and is not run, while the remaining per-sample branches still complete.

### Taxonomy

GTDB-Tk classifies the final MAGs against the pinned GTDB R226 release with `classify_wf --skip_ani_screen`. pplacer threads are capped by `gtdbtk.pplacer_threads`. Results are written to `07_taxonomy/<sample>/`.

See the [GTDB-Tk documentation](https://ecogenomics.github.io/GTDBTk/).

### Gene Prediction

Gene prediction uses **Pyrodigal 3.7.1**. Each final MAG is trained and predicted independently with `-p single`, while contigs are processed in parallel using `-j {threads} --pool thread`.

For each MAG, the workflow produces:

- Protein sequences: `.faa`
- Gene nucleotide sequences: `.ffn`
- Gene annotations: `.gff`

Pyrodigal is managed through `workflow/envs/pyrodigal.yaml` by default; `environments.pyrodigal` can select an existing environment.

See the [Pyrodigal 3.7.1 command-line documentation](https://pyrodigal.readthedocs.io/en/v3.7.1/guide/cli.html).

### Bakta Annotation

Bakta is an optional, taxonomy-independent annotation branch controlled by `analysis.bakta` (disabled by default). Each final MAG is annotated separately into `13_bakta/<sample>/<mag>/` with GFF3, GenBank, EMBL, FASTA, TSV, JSON, and plot outputs.

`bakta.meta` enables Bakta's `--meta` CDS prediction mode for fragmented MAGs (default false). `databases.bakta.type` selects the `light` (default) or `full` database and `databases.bakta.url` pins the matching archive (for example `https://zenodo.org/record/14916843/files/db-light.tar.xz`). Downloads run on the local (submit) node and are installed with `bakta_db install` and `amrfinder_update` into a `path` ending in `db-light` or `db`. When `analysis.bakta` is enabled, the database is prepared as part of `prepare_databases`; with `mode: existing` the provided directory is validated locally by that run instead of a cluster job. Otherwise request it explicitly with `--until results/00_databases/bakta.ready.json`. Keep the Bakta database on fast local storage when possible; SQLite lookups over network filesystems slow annotation down.

See the [Bakta documentation](https://github.com/oschwengers/bakta).

### Abundance

CoverM calculates abundance from the assembly BAM in two modes: `coverm contig`, and `coverm genome` against the final MAGs. Both report trimmed-mean coverage, length, count, RPKM, and TPM; genome mode additionally reports relative abundance and uses `--min-covered-fraction 0`. Outputs are `09_abundance/<sample>/contig.tsv` and `09_abundance/<sample>/genome.tsv`.

`abundance.contig` and `abundance.genome` independently enable the two modes (both `true` by default); disabling both also removes the CoverM environment.

See the [CoverM documentation](https://github.com/wwood/CoverM).

### Output Directory Structure

| Path | Contents |
| --- | --- |
| `01_qc/<sample>/` | fastp-filtered gzip-compressed reads and HTML/JSON reports (requires `qc.enabled: true`) |
| `02_assembly/<sample>/scaffolds.fasta` | metaSPAdes or MEGAHIT assembly |
| `03_mapping/<sample>/` | minibwa index and sorted BAM/BAI files |
| `04_binning/<sample>/<binner>/` | Raw outputs from the selected binners and normalized `.fa` bins |
| `04_binning/depth/` | Shared per-contig depth and MaxBin2 abundance files (when a coverage-based binner is selected) |
| `05_refinement/<sample>/` | Binette `final_bins/` and pre-filtering quality table (requires `refinement.enabled: true`) |
| `05_refinement_mags/<sample>/` | Bins passing the `mags` thresholds, filtered with Binette's quality table (requires `refinement.enabled: true` and `refinem.enabled: false`) |
| `05_mags_ready/<sample>/` | Single-binner bins prepared for MAG export (requires `refinement.enabled: false`) |
| `05_refinem/<sample>/` | Scaffold statistics, outlier tables, filtered bins, and retention records (requires `refinement.enabled: true` and `refinem.enabled: true`) |
| `05_refinem/<sample>/qc/` | CheckM2 quality report, `bin_quality.tsv`, and bins passing the final `mags` quality filter |
| `06_mags/<sample>/*.fna` | Normalized per-sample MAGs; pre-dereplication input when `drep.sample` is enabled (absent when the sample has no qualified MAGs) |
| `06_drep/<sample>/` | Within-sample dRep MAGs, CheckM2 report, and dRep output (when enabled) |
| `12_drep/` | Cross-sample MAG pool, CheckM2 report, and dRep output (when enabled) |
| `07_taxonomy/<sample>/` | GTDB-Tk taxonomy results |
| `08_genes/<sample>/` | Per-MAG protein `.faa`, gene `.ffn`, and `.gff` files |
| `13_bakta/<sample>/<mag>/` | Bakta annotation per MAG (when enabled) |
| `09_abundance/<sample>/{contig,genome}.tsv` | CoverM abundance tables (controlled by `abundance.contig` and `abundance.genome`) |
| `10_checkm/<sample>/quality_report.tsv` | CheckM assessment of final MAGs |
| `11_checkm2/<sample>/quality_report.tsv` | CheckM2 quality report for final MAGs |
| `status/<sample>.tsv` | Per-sample MAG outcome: `ok`, `no_bins`, `no_qualified_mags`, or `software_failure` |
| `status/summary.tsv` | Aggregate MAG outcome table for all samples |

Each sample is assembled, binned, and quantified independently. CoverM uses the same assembly BAM as the binning stage. FASTA normalization preserves contig identifiers so that they remain consistent with BAM references.

COMEBin receives a separate FASTA copy to prevent marker files from modifying the shared assembly directory. Empty binner or refinement output is treated as a normal `no_bins` result for that sample; tool crashes still fail the run.

Snakemake manages some complete tool-output directories with `directory()`. These directories are recreated during reruns. Do not place raw reads or the only copy of important data inside them.

Manual changes to individual files inside a managed directory may not update its directory timestamp. Use `--forcerun` for the relevant rule when such changes must be recognized.

## License

This project is licensed under the GNU General Public License v3.0. See [LICENSE](LICENSE) for the full text.
