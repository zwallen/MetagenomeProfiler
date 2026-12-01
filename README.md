# MetagenomeProfiler

MetagenomeProfiler is a reproducible whole-genome shotgun metagenomics workflow for paired-end Illumina reads. It performs initial quality assessment, adapter/quality/low-complexity filtering, host-read removal, final quality assessment, MetaPhlAn taxonomic profiling, and HUMAnN functional profiling.

The project is intended for Linux systems and HPC environments. A SLURM launcher is included, while the pipeline itself is scheduler-independent and can also be run directly from a shell.

## Requirements

Before creating the environment, install Miniconda3 in your home directory so that this file exists:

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

Create the Conda environment and download/index the required reference resources. The two arguments are maximum memory in MB and CPU count, respectively:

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

To set up through SLURM, adjust resources and contact details in `create_environment.slurm.sh`, then submit:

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

`-o` names the parent directory for pipeline output. MetagenomeProfiler creates it if needed, then creates a sample-specific results directory inside it.

### Parameters

| Option | Meaning |
| --- | --- |
| `-1` | R1/forward FASTQ file; its filename must contain `_R1`. |
| `-2` | R2/reverse FASTQ file; its filename must contain `_R2`. |
| `-o` | Parent directory for pipeline output; created if it does not exist. |
| `-r` | Host reference: `human` or `mouse`; default: `human`. |
| `-m` | Maximum memory in MB supplied to BBTools. If omitted, the pipeline estimates available memory with Linux `free`. |
| `-t` | Number of CPUs/threads. If omitted, the pipeline uses Linux `nproc`. |
| `-h` | Print command-line help. |

> [!IMPORTANT]
> For reliable resource use on HPC systems, provide both `-m` and `-t` explicitly.

## SLURM execution

Copy the `metagenome_profiler.slurm.sh` job script to where you need it and adjust the `#SBATCH` resource directives and email address as needed. Then submit supplying the input fastq files, output directory, and genome reference type:

```bash
sbatch metagenome_profiler.slurm.sh \
  /path/to/sample_R1.fastq.gz \
  /path/to/sample_R2.fastq.gz \
  /path/to/output-parent-directory \
  human
```

The SLURM job script activates the Conda environment before running the same scheduler-independent pipeline command used for local execution. The arguments passed to the SLURM job script are carried over to the respective parameters of the pipeline. The maximum memory and number of CPUs are adjusted automatically based on the `#SBATCH --mem` and `#SBATCH --cpus-per-task` values. The launcher reserves ~10% from the requested memory for non-Java overhead and passes the remainder to BBTools.

> [!IMPORTANT]
> While specifying the genome reference type is optional for the main pipeline script, it is required for the SLURM job script. Make sure to always specify the genome reference type when using the SLURM script, so it carries over correctly to the pipeline script.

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

- MetaPhlAn taxonomic profiling: `mpa_vJan26_CHOCOPhlAnSGB_202605`
- HUMAnN prescreening: `mpa_vOct22_CHOCOPhlAnSGB_202403`

HUMAnN databases and host references are stored beneath the environment at `$HOME/miniconda3/envs/metagenome_profiler/opt/`. Keep the environment, installed databases, and pipeline scripts together to preserve reproducibility.

## Notes

- The current environment pins HUMAnN `4.0.0a1` and MetaPhlAn `4.2.6`. HUMAnN 4 alpha requires the compatibility patches applied by `create_environment.sh`.
- The setup process downloads large resources. Run it once per user/environment and avoid interrupting it.
- The workflow is for paired-end shotgun metagenomic reads. Amplicon processing is not included.
- The pipeline creates the requested parent output directory and its sample-specific results directory when needed.
