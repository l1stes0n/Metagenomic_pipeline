# 宏基因组 Snakemake 工作流

[English](README.md) | **简体中文**

一个面向双端宏基因组数据的 Snakemake 工作流，支持逐样本组装、并行分箱、MAG 精炼、分类注释、基因预测、质量评估和丰度计算，并提供多样本处理、断点续跑以及软件和数据库的自动部署。

本工作流主要使用 fastp、metaSPAdes、MEGAHIT、minibwa、samtools、COMEBin、SemiBin2、MetaCAT、MetaBAT2、MaxBin2、Binette、RefineM、dRep、GTDB-Tk、Pyrodigal、Bakta、CheckM、CheckM2 和 CoverM。

## 工作流概览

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

质控、Bin 精炼和丰度计算为可选分支，参见[可选分支](#可选分支)。

## 安装与初始配置

请从能够访问 Slurm 的提交节点运行工作流。工作流目录、测序数据、数据库和 Conda 环境必须位于计算节点可访问的共享文件系统中。

系统必须提供以下 Slurm 命令：

- `sbatch`
- `squeue`
- `sacct`
- `scancel`

其中，`sacct` 必须能够查询已结束的作业。

项目、环境和数据库路径中应避免使用空格。虽然工作流会正确引用路径，但包括 Binette 在内的部分第三方工具无法完整支持带空格的路径。

```bash
cd /path/to/snakemake
conda env create -f environment.yaml
conda activate metagenomic-workflow
```

控制环境使用 Snakemake 9 和 Slurm executor 插件。各工具环境由下表所列 YAML 定义并自动创建，使用随附的 Slurm profile 时会自动启用 Conda 部署。

| 环境 | 配置文件 |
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

预安装全部工具环境：

```bash
snakemake prepare_environments \
  --cores 1 \
  --software-deployment-method conda
```

该目标只会创建并验证已启用分支所需的环境。

如果只创建环境而不检查命令：

```bash
snakemake prepare_environments \
  --cores 1 \
  --software-deployment-method conda \
  --conda-create-envs-only
```

该步骤可选：完整运行会自动创建实际 DAG 所需的环境。

默认环境缓存位于 `.snakemake/conda/`。如需将环境放在共享存储中，安装和正式运行时应使用相同的前缀：

```bash
snakemake prepare_environments \
  --cores 1 \
  --software-deployment-method conda \
  --conda-prefix /shared/conda/snakemake-envs
```

首次安装环境时需要联网。

### 使用已有环境

可以修改 `config/config.yaml` 中的 `environments`，也可以使用 `config/environments.local.yaml` 作为本地覆盖配置：

```yaml
environments:
  minibwa: my-minibwa
  comebin: /shared/conda/envs/comebin
  metacat: /shared/conda/envs/metacat
  coverm: workflow/envs/coverm.yaml
```

使用覆盖配置运行：

```bash
snakemake prepare_environments \
  --cores 1 \
  --software-deployment-method conda \
  --configfile config/environments.local.yaml

snakemake \
  --workflow-profile slurm \
  --configfile config/environments.local.yaml
```

YAML 路径表示由 Snakemake 创建和管理环境。普通环境名或环境目录表示直接激活已有环境，不会重新安装，也不会执行 post-deploy hook。已有环境必须能被计算节点访问，并提供全部必需命令和依赖，例如 minibwa 环境还需提供 samtools，MetaCAT 环境还需提供 CuPy。相对 YAML 路径以工作流目录为基准；环境目录支持绝对路径、`~` 和环境变量。

参见 [Snakemake 软件部署与 post-deployment 脚本文档](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html)。

### GPU 安装与运行要求

默认 GPU 软件栈面向 Linux x86_64，GPU 节点的运行基线为：

- **glibc 2.28 或更高版本**
- **NVIDIA 驱动 560.35.05 或更高版本**

COMEBin 使用 CUDA 12.6 版 PyTorch，MetaCAT 使用 CUDA 12.6 版 CuPy。SemiBin2 使用的 CUDA 12.0 构建可在相同的驱动基线上运行。

驱动要求依据 [NVIDIA CUDA 12.6 Update 3 发布说明](https://docs.nvidia.com/cuda/archive/12.6.3/cuda-toolkit-release-notes/index.html)。如集群配置不同，可通过已有环境或自定义 YAML 覆盖默认配置。

以下配置允许 Conda 在没有 GPU 的提交节点上解析 GPU 环境：

```yaml
software:
  conda_cuda_override: "12.6"
```

该设置只影响 Conda 的依赖解析，不会安装驱动或配置 Slurm。外部定义的 `CONDA_OVERRIDE_CUDA` 优先级更高；配置为空时使用自动检测。

每个 GPU 分箱任务都会在获得 GPU 资源后验证 CUDA。如果验证失败，任务将直接终止，而不会静默回退到 CPU。

### 必需的配置文件

运行前请编辑以下文件：

- `config/samples.tsv`：每行一个样本，使用制表符分隔 `sample`、`r1` 和 `r2` 三列。支持 FASTQ 和 gzip 压缩的 FASTQ。相对路径以 TSV 所在目录为基准，建议使用绝对路径。样本 ID 必须唯一，以字母或数字开头，并且只能包含字母、数字、点、下划线和短横线。
- `config/config.yaml`：检查分区、分析参数和已有软件环境覆盖项。
- `config/databases.yaml`：选择自动下载或复用已有数据库，并设置共享存储路径。

`config/samples.tsv` 示例：

```tsv
sample	r1	r2
sampleA	/data/sampleA_R1.fastq.gz	/data/sampleA_R2.fastq.gz
sampleB	/data/sampleB_R1.fastq.gz	/data/sampleB_R2.fastq.gz
```

> [!NOTE]
> 使用 `sinfo -o '%P %c %l'` 检查可用分区。分区名称本身不决定规则申请的 CPU 数量或内存大小。

## 数据库管理

`prepare_database` 规则负责数据库的下载与安装，并支持断点续传。三个共享数据库只需准备一次，所有样本共用。Bakta 数据库按固定 URL 下载，用 Bakta 自带的 `bakta_db install` 安装，再执行 `amrfinder_update`。

| 数据库 | 固定版本 | 使用方 |
| --- | --- | --- |
| GTDB-Tk | R226 | GTDB-Tk 2.6.1 分类注释 |
| CheckM | 2015_01_16 | COMEBin 最终筛选和独立 CheckM1 质量评估 |
| CheckM2 | Zenodo 14897628，Version 3 | Binette 精炼和独立 CheckM2 质量评估 |
| Bakta | Zenodo 14916843，DB v6.0（light/full） | Bakta 注释分支 |

下载地址和版本集中保存在 `config/databases.yaml` 中。

- GTDB-Tk 的兼容性依据[官方数据库安装文档](https://ecogenomics.github.io/GTDBTk/installing/index.html)。
- CheckM 使用固定的 [CheckM 存档](https://zenodo.org/records/7401545)。
- CheckM2 使用固定的 [CheckM2 存档](https://zenodo.org/records/14897628)。
- Bakta 使用固定的 [Bakta 数据库存档](https://zenodo.org/record/14916843)；`databases.bakta.url` 选择 `db-light.tar.xz` 或 `db.tar.xz`。

首次运行时，请在能够联网并写入共享存储的节点上准备数据库：

```bash
snakemake prepare_databases --cores 4
```

数据库准备始终在运行 Snakemake 的节点本地执行，不会提交为集群作业：下载和安装需要计算节点可能没有的外网访问。请在能联网的登录/提交节点上运行该命令。

数据库准备已经包含在完整 DAG 中。显式执行 `prepare_databases` 会准备三个共享数据库；当 `analysis.bakta` 启用时还会准备 Bakta 数据库；正常分析只准备已启用分支所需的数据库。

GTDB 数据量较大，请为压缩包、临时解压目录和最终数据库预留足够空间。下载的压缩包会保留在各数据库父目录下的 `.downloads/` 中，以便断点续传和复用。

### 复用已有数据库

可以按以下方式配置只读的已有数据库：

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

每个 `path` 都必须指向实际数据库根目录：

- CheckM2 根目录必须直接包含 `uniref100.KO.1.dmnd`。
- GTDB-Tk 根目录必须直接包含 `metadata/`、`markers/` 和其他必需目录，不能指向其上一级目录。
- Bakta 根目录必须是安装好的数据库目录，包含 `version.json`、`bakta.db`，且 `amrfinderplus-db/` 已初始化。

已有数据库模式会检查必需路径和文件。R226 以外的 GTDB 版本需要使用兼容的 GTDB-Tk 环境。更换数据库版本时，应使用新的版本目录。

只有实际使用某个数据库的分支才会读取其配置，未使用的数据库条目可以完全省略。Bakta 的 `type` 和 `url` 仅在自动下载时需要；使用已有 Bakta 数据库时只需 `mode: existing`、`path` 和 `version`。

数据库就绪记录保存在：

```text
results/00_databases/*.ready.json
```

如果数据库被手动移动、删除或损坏，可强制重新检查并修复：

```bash
snakemake prepare_databases \
  --cores 4 \
  --forcerun prepare_database
```

删除数据库后，不应保留对应的就绪记录。RefineM 基于基因组属性过滤，不依赖分类参考数据库。

COMEBin 的最终候选筛选还需要 CheckM1 数据库。

## Slurm CPU 与分区管理

**Snakemake 的 `threads` 是 CPU 请求的唯一来源。**

Profile 使用官方 [Slurm executor 插件](https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/slurm.html)，将规则资源映射为 `sbatch` 参数：`threads` → `--cpus-per-task`，`resources.slurm_partition` → `--partition`，`resources.gpu` → `--gpus`，`runtime`（分钟）→ `--time`，`slurm_account` → `--account`。可以修改 `resources.<rule>.threads`，或使用 `--set-threads` 覆盖 CPU 数量。各程序的并发参数由同一线程数派生，不读取 `SLURM_CPUS_PER_TASK`。

由于 `mem_mb` 和 `disk_mb` 默认为 `0`，不会发送 `--mem` 请求；`constraint` 资源始终未设置，因此也不会传递 `--constraint` 或 Slurm feature 请求。每个计算作业使用一个节点和一个任务。

`slurm_account` 为空时，执行器插件会从 Slurm 记账信息中推断账号；如需固定账号，请在 `config/config.yaml` 中设置 `slurm_account`。

插件不会清理继承的 `SBATCH_*` 或 `SLURM_*` 变量；如果集群环境预设了这些变量，请在干净的环境中启动 Snakemake。

`assembly.memory_gb` 仅设置 metaSPAdes 的程序内存上限（`metaspades.py -m`），`assembly.megahit_memory_gb` 仅设置 MEGAHIT 的程序内存上限（`megahit -m`），二者都不是 Slurm 内存请求。请根据组装节点的可用内存设置。

mapping 作业请求 `mapping` 和 `sort_bam` 两份线程预算之和：minibwa 使用 `mapping.threads - 2` 个 worker（可能额外创建两个 I/O 线程），`samtools sort` 使用 `sort_bam.threads - 1` 个线程。对齐结果通过管道直接交给 `samtools sort`，不写中间 SAM 文件。

只保留排序后的 BAM 及其索引。使用进程池的步骤会限制 BLAS 和 OpenMP 库线程，避免嵌套并发导致实际线程数超过申请值。

参见 [minibwa 线程说明](https://github.com/lh3/minibwa/blob/master/minibwa.1)。

## 执行、续跑和日志

以下命令均应从工作流目录执行。配置真实 FASTQ 路径后，启动分析：

```bash
snakemake \
  --workflow-profile slurm \
  --jobs 20
```

`--jobs` 限制同时在途的作业数，每条规则的 CPU 请求由其 `threads` 决定。长期运行建议在 `tmux` 中启动 Snakemake。中断后重新执行相同命令即可续跑，profile 已启用 `rerun-incomplete`。Profile 同时启用了 `keep-going`：作业失败只会终止依赖它的样本分支，其他样本继续运行；运行结束后会列出失败作业并以非零状态退出。失败作业会重试两次；`slurm-requeue` 让 Slurm 在集群允许时自动重新排队。

MAG 是否存在由 checkpoint 决定，因此 `--dry-run` 只会列出到 MAG 质量过滤为止的工作流；有 MAGs 的样本的下游作业会在该步骤运行后再加入 DAG。

运行结束或失败后，可用以下命令生成自包含的 HTML 汇总报告（运行统计、来源信息与已有结果）：

```bash
snakemake --report report.html
```

资源覆盖示例：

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

日志位置：

- 外部程序日志：`logs/<rule>/<sample>.log`
- Slurm 作业日志：`logs/slurm/`
- 数据库准备日志：`results/logs/databases/`

作业状态通过 Slurm 记账系统（`sacct`）查询。`FAILED`、`TIMEOUT`、`OUT_OF_MEMORY` 等终止失败状态会被判定为作业失败；运行期间发生故障的节点会被记录、从后续提交中排除，并在运行结束时报告。

Slurm 作业名为工作流运行 UUID；每个作业的 rule 与 wildcards 记录在 Slurm 的 Comment 字段中（`rule_<rule>_wildcards_<wildcards>`）。可用以下命令查看带可读信息的作业：

```bash
squeue -u "$USER" -o "%.10i %.32j %.45k %.10T %.10M"
```

## 分析参数与输出

### 可选分支

| 配置项 | 默认值 | 分支 |
| --- | --- | --- |
| `qc.enabled` | `true` | 质控 |
| `assembly.tool` | `spades` | 组装 |
| `binning.tools` | 全部五个分箱工具 | 分箱 |
| `refinement.enabled` | `true` | Binette 精炼和 RefineM 过滤 |
| `refinem.enabled` | `true` | RefineM 过滤 |
| `drep.sample` | `false` | 样本内 dRep 去冗余 |
| `drep.cross_sample` | `false` | 跨样本 dRep 去冗余 |
| `analysis.gtdbtk` | `true` | GTDB-Tk 分类注释 |
| `analysis.genes` | `true` | 基因预测 |
| `analysis.bakta` | `false` | Bakta 注释 |
| `analysis.checkm` | `true` | 独立 CheckM 评估 |
| `analysis.checkm2` | `true` | 独立 CheckM2 评估 |
| `abundance.contig` | `true` | CoverM contig 丰度 |
| `abundance.genome` | `true` | CoverM genome 丰度 |

被关闭的分支不会向 DAG 添加任何作业，并且会从 `prepare_environments` 中排除。

### 质量控制

fastp 默认启用双端 adapter 检测，合格碱基阈值为 Q20，最短 read 长度为 50，不执行宿主去除。clean reads 以 gzip 压缩的 FASTQ 文件输出。

设置 `qc.enabled: false` 可跳过 fastp：组装和比对直接使用 `config/samples.tsv` 中列出的原始 reads，不产生 `01_qc/` 输出，也不会准备 fastp 环境。

质控参数在 `qc` 中配置。参见 [fastp 文档](https://github.com/OpenGene/fastp)。

### 组装

组装器由 `assembly.tool` 选择：

- `spades`（默认）：使用 metaSPAdes 的 `--only-assembler` 模式；`assembly.kmers` 设置 k-mer 列表，`assembly.memory_gb` 设置内存上限（`-m`）。
- `megahit`：使用 MEGAHIT，`assembly.min_contig_len` 对应 `--min-contig-len`（默认 1000），`assembly.megahit_memory_gb` 对应内存上限（默认 0.9）。小于 1 的值视为总内存比例并原样传给 `-m`；大于等于 1 的值视为 GB 并换算为字节。`assembly.megahit_preset` 可选 `meta-sensitive` 或 `meta-large` 传给 `--presets`，留空则不传该参数。MEGAHIT 的其余参数保持默认。

两种组装器都输出 `02_assembly/<sample>/scaffolds.fasta`；MEGAHIT 的中间文件在组装完成后会被删除。

参见 [SPAdes](https://github.com/ablab/spades) 与 [MEGAHIT](https://github.com/voutcn/megahit) 文档。

### 比对

minibwa 对组装结果建立索引，质控后的 reads 回贴到组装序列；对齐结果通过管道直接交给 `samtools sort`，随后建立索引，不写中间 SAM 文件。输出为 `03_mapping/<sample>/assembly.bam` 及其 `.bai` 索引，该 BAM 会被分箱、RefineM 和 CoverM 复用。

参见 [minibwa 文档](https://github.com/lh3/minibwa)。

### 分箱

`binning.tools` 中选择的分箱工具在每个样本上并行运行（默认：COMEBin、SemiBin2、MetaCAT、MetaBAT2 和 MaxBin2）；GPU 分箱工具在任务开始前会校验 GPU：

- **COMEBin**：对组装序列和 BAM 进行对比式多视图表示学习，并且需要 CheckM 数据库。
- **SemiBin2**：使用全局环境模型运行 `single_easy_bin`。
- **MetaCAT**：依次执行 coverage 计算、seed 和 cluster。
- **MetaBAT2**：使用共享的 per-contig 深度文件运行 `metabat2`。
- **MaxBin2**：将同一深度转换为丰度格式后运行 `run_MaxBin.pl`。

`binning.metabat2_min_contig_len`（默认 1500）和 `binning.maxbin2_min_contig_length`（默认 1000）设置最小 contig 长度，其余参数保持工具默认。仅当选中 MetaBAT2 或 MaxBin2 时才执行深度计算，并且只准备所选分箱器的环境。

各工具的输出会在 `04_binning/<sample>/{comebin,semibin2,metacat,metabat2,maxbin2}/` 下统一为 FASTA（`.fa`），contig ID 保持不变。

参见 [COMEBin](https://github.com/ziyewang/COMEBin)、[SemiBin2](https://github.com/BigDataBiology/SemiBin)、[MetaCAT](https://github.com/liu-congcong/MetaCAT)、[MetaBAT2](https://bitbucket.org/berkeleylab/metabat) 和 [MaxBin2](https://sourceforge.net/projects/maxbin2/) 仓库。

### Bin 精炼

Binette 通过多套 bin 的交集、差集和并集生成候选，并使用 CheckM2 评分。

设置 `refinement.enabled: false` 可跳过 Binette 以及全部 RefineM 过滤。该模式要求 `binning.tools` 中恰好只有一个分箱工具，并且 `refinem.enabled: false`；最终 MAGs 为该分箱工具在 `04_binning/<sample>/<binner>/<binner>_bins` 下归一化后的 bins，不再进行分箱后质量过滤。

`refinement` 控制完整度、污染度、污染评分权重和 bin 长度范围。

参见 [Binette 固定版本的参数实现](https://github.com/genotoul-bioinfo/Binette/blob/v1.2.1/binette/main.py)。

### RefineM 过滤

RefineM 默认执行以下三个步骤：

```text
scaffold_stats -> outliers -> filter_bins
```

输入包括组装 FASTA、Binette bins 和原始组装 BAM。默认过滤标准为：

- GC 和四核苷酸分布使用第 98 百分位阈值
- 覆盖度平均绝对百分比误差阈值为 50%
- contig 满足任意已启用的离群标准时即被过滤
- 单样本覆盖度分析通过阈值 `-2` 关闭相关系数过滤

RefineM 需要 `refinement.enabled: true`。可在 `refinem` 中修改这些参数，或设置 `enabled: false` 关闭过滤。空 bin 会从最终结果中删除并记录在 `bin_retention.tsv` 中；如果没有任何 bin 保留，规则将失败。

由于 RefineM 会移除 contig，可能降低 bin 的完整度，因此过滤后的 bins 会先用 CheckM2 重新评估，再导出为最终 MAGs：低于 `mags.completeness`（默认 50）或高于 `mags.contamination`（默认 10）的 bin 会被移除并记录在 `bin_quality.tsv` 中。未启用 RefineM 时，Binette 的最终 bins 会使用其质量报告按同样的 `mags` 阈值过滤。

参见 [RefineM 官方污染识别流程](https://github.com/donovan-h-parks/RefineM#identifying-potential-contamination)。

### dRep 去冗余

dRep 为可选步骤，由 `drep.sample` 和 `drep.cross_sample` 控制（默认均关闭）。

- 样本内（`drep.sample`）：对每个样本归一化后的 MAGs 先用 CheckM2 评估质量，再去冗余；后续所有下游分支改用 `06_drep/<sample>/mags/`。
- 跨样本（`drep.cross_sample`）：汇总所有样本的最终 MAGs 去冗余，输出到 `12_drep/mags/`。

阈值在 `drep` 中配置：`ani`（`-sa`，默认 0.95）、`coverage`（`-nc`，默认 0.1）、`completeness`（`-comp`，默认 50）、`contamination`（`-con`，默认 10）、`min_length`（`-l`，默认 50000）。CheckM2 质量通过 `--genomeInfo` 传入，其余 dRep 参数保持默认。去冗余前的 CheckM2 报告与下游 CheckM/CheckM2 分支相互独立。

参见 [dRep 文档](https://drep.readthedocs.io/en/latest/)。

### 最终质量评估

CheckM 和 CheckM2 会对 **RefineM 过滤后**的最终 MAGs 重新评估。Binette 的中间质量表只描述过滤前的 bins。

由于 RefineM 可能同时降低污染度和完整度，上述 RefineM 后的 CheckM2 过滤会在导出前剔除低于 `mags` 阈值的 bins；下游判断应以最终的 CheckM 和 CheckM2 报告为准。

可以在 `analysis` 中关闭以下分支：

- GTDB-Tk 分类注释
- 基因预测
- Bakta 注释
- 独立 CheckM 评估
- 独立 CheckM2 评估

关闭独立 CheckM2 分支不会移除 Binette 对 CheckM2 数据库的依赖。关闭独立 CheckM 分支也不会移除 COMEBin 对 CheckM1 数据库的依赖。RefineM 后的质量过滤同样使用 CheckM2，因此只要启用了 RefineM 过滤，就仍然需要 CheckM2 数据库。

### 样本状态与空结果

工具成功运行但没有产生 bin、或没有产生合格 MAG，都属于正常的分析结果。这类结果会按样本记录，并跳过该样本依赖 MAGs 的后续步骤，其他样本继续运行。

每个样本会生成 `results/status/<sample>.tsv`，取值为下表之一；同样的行会汇总到 `results/status/summary.tsv`。

| 状态 | 含义 |
| --- | --- |
| `ok` | 至少有一个 MAG 通过质量过滤 |
| `no_bins` | 没有产生 bin，或没有 bin 通过 RefineM 过滤 |
| `no_qualified_mags` | 产生了 bin，但没有 bin 通过 `mags` 阈值 |
| `software_failure` | 工具或规则运行失败；运行以非零状态退出 |

运行结束时会在终端打印同样的状态表。未启用 RefineM 时，`mags` 阈值会应用到 Binette 的最终 bins；未启用 refinement 时直接使用唯一分箱工具的输出。如果运行失败，已完成的样本保留各自状态，其余样本记为 `software_failure`。没有 MAGs 的样本会跳过依赖 MAGs 的分支；样本间 dRep 只使用有 MAGs 的样本，contig 丰度仍对所有样本运行。

MAG 目标按样本独立解析，因此某个样本软件失败不会阻塞其他样本的 MAG 下游。若样本在 MAG checkpoint 之前或之中失败，它没有可确定的 MAG 集合，样本间 dRep 无法包含该样本且不会运行，但其余样本的独立分支仍会完成。

### 分类注释

GTDB-Tk 使用 `classify_wf --skip_ani_screen` 基于固定的 GTDB R226 版本对最终 MAGs 进行分类注释，pplacer 线程数由 `gtdbtk.pplacer_threads` 限制。结果输出到 `07_taxonomy/<sample>/`。

参见 [GTDB-Tk 文档](https://ecogenomics.github.io/GTDBTk/)。

### 基因预测

基因预测使用 **Pyrodigal 3.7.1**。每个最终 MAG 分别使用 `-p single` 训练和预测，contig 通过 `-j {threads} --pool thread` 并行处理。

每个 MAG 输出：

- 蛋白序列：`.faa`
- 基因核酸序列：`.ffn`
- 基因注释：`.gff`

默认通过 `workflow/envs/pyrodigal.yaml` 管理 Pyrodigal，也可以使用 `environments.pyrodigal` 指定已有环境。

参见 [Pyrodigal 3.7.1 命令行文档](https://pyrodigal.readthedocs.io/en/v3.7.1/guide/cli.html)。

### Bakta 注释

Bakta 为可选、与分类无关的注释分支，由 `analysis.bakta` 控制（默认关闭）。每个最终 MAG 单独注释到 `13_bakta/<sample>/<mag>/`，包含 GFF3、GenBank、EMBL、FASTA、TSV、JSON 和作图输出。

`bakta.meta` 启用 Bakta 的 `--meta` CDS 预测模式，适合碎片化的 MAGs（默认 false）。`databases.bakta.type` 选择 `light`（默认）或 `full` 数据库，`databases.bakta.url` 固定对应存档（例如 `https://zenodo.org/record/14916843/files/db-light.tar.xz`）。下载在本地（提交）节点完成，并使用 `bakta_db install` 和 `amrfinder_update` 安装到以 `db-light` 或 `db` 结尾的 `path`。`analysis.bakta` 启用时，该数据库包含在 `prepare_databases` 中；使用已有目录（`mode: existing`）时由该运行在本地校验，不提交集群作业；否则用 `--until results/00_databases/bakta.ready.json` 单独准备。Bakta 数据库建议放在快速的本地存储上，网络文件系统会显著拖慢 SQLite 查询。

参见 [Bakta 文档](https://github.com/oschwengers/bakta)。

### 丰度计算

CoverM 基于组装 BAM 以两种模式计算丰度：`coverm contig`，以及针对最终 MAGs 的 `coverm genome`。两者都输出 trimmed mean 覆盖度、长度、count、RPKM 和 TPM；genome 模式还会输出相对丰度，并使用 `--min-covered-fraction 0`。输出为 `09_abundance/<sample>/contig.tsv` 和 `09_abundance/<sample>/genome.tsv`。

`abundance.contig` 和 `abundance.genome` 分别独立控制两种模式（默认均为 `true`）；两者都关闭时也不会准备 CoverM 环境。

参见 [CoverM 文档](https://github.com/wwood/CoverM)。

### 输出目录结构

| 路径 | 内容 |
| --- | --- |
| `01_qc/<sample>/` | fastp 过滤后的 gzip 压缩 reads 以及 HTML/JSON 报告（需要 `qc.enabled: true`） |
| `02_assembly/<sample>/scaffolds.fasta` | metaSPAdes 或 MEGAHIT 组装结果 |
| `03_mapping/<sample>/` | minibwa 索引以及排序后的 BAM/BAI 文件 |
| `04_binning/<sample>/<binner>/` | 所选分箱工具的原始结果和统一格式的 `.fa` bins |
| `04_binning/depth/` | 共享的 per-contig 深度文件与 MaxBin2 丰度文件（选中基于深度的分箱工具时） |
| `05_refinement/<sample>/` | Binette `final_bins/` 和过滤前质量表（需要 `refinement.enabled: true`） |
| `05_refinement_mags/<sample>/` | 使用 Binette 质量表按 `mags` 阈值过滤后的 bins（需要 `refinement.enabled: true` 且 `refinem.enabled: false`） |
| `05_mags_ready/<sample>/` | 单一分箱工具输出、准备导出为 MAGs 的 bins（需要 `refinement.enabled: false`） |
| `05_refinem/<sample>/` | scaffold 统计、离群表、过滤后的 bins 和保留记录（需要 `refinement.enabled: true` 和 `refinem.enabled: true`） |
| `05_refinem/<sample>/qc/` | CheckM2 质量报告、`bin_quality.tsv`，以及通过最终 `mags` 质量过滤的 bins |
| `06_mags/<sample>/*.fna` | 归一化后的每样本 MAGs；启用 `drep.sample` 时为去冗余前的输入（样本没有合格 MAG 时不生成） |
| `06_drep/<sample>/` | 样本内 dRep 的 MAGs、CheckM2 报告与 dRep 输出（启用时） |
| `12_drep/` | 跨样本 MAG 汇总、CheckM2 报告与 dRep 输出（启用时） |
| `07_taxonomy/<sample>/` | GTDB-Tk 分类结果 |
| `08_genes/<sample>/` | 每个 MAG 的蛋白 `.faa`、基因 `.ffn` 和 `.gff` 文件 |
| `13_bakta/<sample>/<mag>/` | 每个 MAG 的 Bakta 注释（启用时） |
| `09_abundance/<sample>/{contig,genome}.tsv` | CoverM 丰度表（由 `abundance.contig` 和 `abundance.genome` 控制） |
| `10_checkm/<sample>/quality_report.tsv` | 最终 MAGs 的 CheckM 评估结果 |
| `11_checkm2/<sample>/quality_report.tsv` | 最终 MAGs 的 CheckM2 质量报告 |
| `status/<sample>.tsv` | 每样本 MAG 结果：`ok`、`no_bins`、`no_qualified_mags` 或 `software_failure` |
| `status/summary.tsv` | 所有样本的 MAG 结果汇总表 |

每个样本分别进行组装、分箱和丰度计算，不执行跨样本去冗余或交叉回贴。

CoverM 使用与分箱阶段相同的组装 BAM。FASTA 标准化会保留 contig ID，以确保其与 BAM reference 一致。

COMEBin 使用独立的 FASTA 副本，避免 marker 文件修改共享组装目录。分箱或精炼输出为空时会作为该样本正常的 `no_bins` 结果处理；工具崩溃仍然会使运行失败。

Snakemake 使用 `directory()` 管理部分完整工具输出目录，重跑时会重建这些目录。请勿将原始 reads 或重要数据的唯一副本放入其中。

手动修改受管理目录中的单个文件可能不会更新目录时间戳。需要识别此类修改时，请对相应规则使用 `--forcerun`。

## 许可证

本项目采用 GNU General Public License v3.0 许可协议，完整文本见 [LICENSE](LICENSE)。
