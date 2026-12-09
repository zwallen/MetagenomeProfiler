# MetagenomeProfiler

This repository houses a reproducible whole-genome shotgun metagenomics pipeline for paired-end Illumina reads. It performs initial quality assessment, adapter/quality/low-complexity filtering, host-read removal, final quality assessment, MetaPhlAn taxonomic profiling, and HUMAnN functional profiling.

The pipeline is intended for Linux systems and HPC environments. A SLURM launcher is included, while the pipeline itself is scheduler-independent and can also be run directly from a shell.

## Requirements

Before creating the environment needed to run the pipeline, install Miniconda3 in your home directory so that this file exists:

```text
$HOME/miniconda3/etc/profile.d/conda.sh
```

> [!IMPORTANT]
> The setup and SLURM scripts currently assume this exact installation path. On an HPC, Miniconda should be installed in your personal home directory or the scripts should be adapted to the site-provided Conda installation.

You also need:

- A Linux system with internet access during setup.
- Enough available storage for the Conda environment, human and mouse reference genomes, two MetaPhlAn databases, and the HUMAnN databases. These resources are large; use a filesystem with substantial free space.
- `wget`, `gzip`/`gunzip`, and standard shell utilities available on `PATH`.
- For SLURM use, access to an appropriate partition with sufficient walltime, memory, CPUs, and storage.

## Installation

Clone the repository and change into it:

```bash
git clone https://github.com/zwallen/MetagenomeProfiler.git
cd MetagenomeProfiler
```

Create the Conda environment and download/index the required reference resources. The required two arguments are maximum memory in MB (for java applications) and CPU count, respectively:

```bash
bash create_environment.sh 24000 10
```

The setup process:

1. Creates the `metagenome_profiler` Conda environment from `metagenome_profiler.yml`.
2. Downloads the GRCh38 human and GRCm39 mouse genome references and builds BBMap indexes.
3. Installs the pinned MetaPhlAn databases.
4. Downloads the HUMAnN ChocoPhlAn, UniRef90, and utility-mapping databases.
5. Applies currently required HUMAnN 4 alpha compatibility patches.
6. Copies `metagenome_profiler.sh` into the environment's `bin/` directory.

To set up through SLURM, adjust the `#SBATCH` resources and contact details in `create_environment.slurm.sh`, then submit:

```bash
sbatch create_environment.slurm.sh
```

The maximum memory and number of CPUs are adjusted automatically based on the `#SBATCH --mem` and `#SBATCH --cpus-per-task` values. The launcher reserves ~10% from the requested memory for non-Java overhead and passes the remainder to BBTools.

## Running the pipeline

Activate the environment for direct execution:

```bash
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate metagenome_profiler
```

Run the workflow with one pair of FASTQ files:

```bash
metagenome_profiler.sh \
  -1 /path/to/sample_R1.fastq.gz \
  -2 /path/to/sample_R2.fastq.gz \
  -o /path/to/output-parent-directory \
  -r human \
  -m 24000 \
  -t 10
```

`-o` names the parent directory for pipeline output. The pipeline script creates it if needed, then creates a sample-specific results directory inside it.

### Parameters

| Option | Description |
| --- | --- |
| `-1` | (Required) R1/forward FASTQ file; its filename must contain `_R1`. |
| `-2` | (Required) R2/reverse FASTQ file; its filename must contain `_R2`. |
| `-o` | (Required) Parent directory for pipeline output; created if it does not exist. |
| `-r` | (Optional) Host reference: `human` or `mouse`; default is `human`. |
| `-m` | (Optional) Maximum memory in MB supplied to BBTools. If omitted, the pipeline uses 80% of free memory. |
| `-t` | (Optional) Number of CPUs/threads. If omitted, the pipeline uses Linux `nproc` to detect the available number of CPUs. |
| `-h` | Print command-line help and exit. |

> [!IMPORTANT]
> The default behavior of the `-m` and `-t` parameters is a fallback to protect against the pipeline automatically erroring out. It is highly recommended you provide your own max memory threshold to make sure that the programs in the pipeline do not utilize too much memory, which will cause a memory error.

## SLURM execution

Copy the `metagenome_profiler.slurm.job` job script to where you need it and adjust the `#SBATCH` resource directives and email address as needed. Then submit supplying the input fastq files, output directory, and genome reference type:

```bash
sbatch metagenome_profiler.slurm.job \
  /path/to/sample_R1.fastq.gz \
  /path/to/sample_R2.fastq.gz \
  /path/to/output-parent-directory \
  human
```

The SLURM job script activates the Conda environment before running the same scheduler-independent pipeline command used for local execution. The arguments passed to the SLURM job script are carried over to the respective parameters of the pipeline. The maximum memory and number of CPUs are adjusted automatically based on the `#SBATCH --mem` and `#SBATCH --cpus-per-task` values. The launcher reserves ~10% from the requested memory for non-Java overhead and passes the remainder to BBTools.

> [!IMPORTANT]
> While specifying the genome reference type is optional for the main pipeline script, it is required for the SLURM job script. Make sure to always specify the genome reference type when using the SLURM script, so it carries over correctly to the pipeline script.

## Processing a whole dataset

The `process_metagenome_dataset.sh` script submits one independent `metagenome_profiler.slurm.job` job for each paired R1/R2 sample in an input directory. The script searches only the specified directory and does not search subdirectories recursively.

Each pair must have the same filename except for `_R1` and `_R2`. Supported extensions are `.fastq.gz`, `.fq.gz`, `.fastq`, and `.fq`. For example:

```text
sample_R1.fastq.gz      sample_R2.fastq.gz
sample_R1_001.fastq.gz  sample_R2_001.fastq.gz
```

Activate the Conda environment before running the dataset launcher:

```bash
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate metagenome_profiler
```

If `metagenome_profiler.slurm.job` is in the current working directory, run:

```bash
process_metagenome_dataset.sh \
  -i /path/to/fastq-directory \
  -o /path/to/output-parent-directory \
  -r human
```

If the SLURM launcher is elsewhere, provide its path with `-s`:

```bash
process_metagenome_dataset.sh \
  -i /path/to/fastq-directory \
  -o /path/to/output-parent-directory \
  -r mouse \
  -s /path/to/metagenome_profiler.slurm.job
```

### Dataset launcher parameters

| Option | Description |
|---|---|
| `-i` | (Required) Directory containing the paired-end FASTQ files. |
| `-o` | (Required) Parent directory for all sample output. Created if it does not exist. |
| `-r` | (Required) Host reference applied to the dataset: `human` or `mouse`. |
| `-s` | (Optional) Path to `metagenome_profiler.slurm.job`. If omitted, the launcher expects that file in the current working directory. |
| `-h` | Print command-line help and exit. |

Before submitting any jobs, the launcher verifies that R1 files were found and that every discovered R1 has the expected R2 mate. If validation fails, no jobs are submitted. If validation succeeds, the launcher submits one SLURM job per pair and pauses for one second between submissions.

All samples in one invocation use the same host reference and parent output directory. Each sample job receives the resources specified in `metagenome_profiler.slurm.job`, so adjust that file's partition, walltime, CPU, memory, and email directives before submitting a dataset.

The launcher prints the sample name and SLURM submission response for every pair. Each sample is processed independently from beginning to end, so an individual failed sample can be identified and resubmitted without rerunning the successful samples.

## Output layout

For an R1 filename of `sample_R1.fastq.gz`, output is written to `<output-parent>/sample/`:

```text
sample/
├── 1.FastQC_Initial_Reports/
├── 2.Quality_Controlled_Sequences/
├── 3.Decontaminated_Sequences/
├── 4.FastQC_Final_Reports/
├── 5.Taxonomic_Profiling/
└── 6.Functional_Profiling/
```

The taxonomic directory contains MetaPhlAn relative-abundance profiles, including a table with estimated read counts. The functional directory contains HUMAnN gene-family, reaction, pathway-abundance, and pathway-coverage results. HUMAnN intermediate files and the concatenated temporary FASTQ are removed after a successful run.

## Database locations and versioning

The pipeline intentionally uses MetaPhlAn's default database location. Setup installs the specific database indexes used by the workflow, while the pipeline passes explicit `--index` values to select them:

- MetaPhlAn taxonomic profiling: `mpa_vJan26_CHOCOPhlAnSGB_202611`
- HUMAnN prescreening: `mpa_vOct22_CHOCOPhlAnSGB_202403`

HUMAnN databases and host references are stored beneath the environment at `$HOME/miniconda3/envs/metagenome_profiler/opt/`. Keep the environment, installed databases, and pipeline scripts together to preserve reproducibility.

## Notes

- The current environment pins HUMAnN `4.0.0a1` and MetaPhlAn `4.2.6`. HUMAnN 4 alpha requires the compatibility patches applied by `create_environment.sh`.
- The setup process downloads large resources. Run it once per user/environment and avoid interrupting it.
- The workflow is for paired-end shotgun metagenomic reads. Amplicon processing is not included.
- The pipeline creates the requested parent output directory and its sample-specific results directory when needed.
