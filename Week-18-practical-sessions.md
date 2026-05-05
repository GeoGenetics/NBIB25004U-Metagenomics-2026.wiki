# Metagenomic Analyses of Microbiomes - Week 18

From raw sequencing reads on SRA to taxonomically classified, high-quality Metagenome-Assembled Genomes (MAGs).

---

## Overview

In this practical you will go from paired-end shotgun metagenomic samples to taxonomically classified MAGs. The workflow has four conceptual phases:

1. **Data acquisition & QC** (steps 1–2): download raw reads from SRA and trim them with [fastp](https://github.com/OpenGene/fastp).
2. **Host decontamination** (steps 3–5): map reads to the host genome, inspect the mapping, and split the library into host-derived reads and microbial reads.
3. **Community profiling & assembly** (steps 6–7): profile the microbial community with [MetaPhlAn](https://github.com/biobakery/MetaPhlAn) and assemble the microbial reads into contigs with [MEGAHIT](https://github.com/voutcn/megahit).
4. **MAG recovery & characterisation** (steps 8–11): bin contigs into draft genomes with [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/src/master/), assess bin quality with [CheckM2](https://github.com/chklovski/CheckM2), filter to high-quality MAGs, and assign taxonomy with [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk).

Every step reuses the outputs of the previous step, so it helps to settle on a consistent directory structure from the start.

> [!TIP]
> **Remember to click on the links for the tools you are using.** The tool pages contain documentation, usage examples, and additional details for each tool that go beyond what this handout covers.

> [!NOTE]
> At the end of this document you will find a section on **how to use the reference scripts**. These scripts can make your lives a bit easier by handling batch processing and error checking. Of course, you should try to create your own submission scripts first — that is how you learn.

---

## Workflow diagram

```mermaid
flowchart TD
    A[SRA archive] -->|01 prefetch + fasterq-dump| B[Raw FASTQ<br>R1 / R2]
    B -->|02 fastp| C[Trimmed FASTQ]
    H[Host genome FASTA] -->|03.1 bowtie2-build| I[Bowtie2 index]
    C -->|03.2 bowtie2| D[Host BAM]
    I --> D
    D -->|04 samtools stats| E[Mapping reports]
    D -->|05 samtools view -f/-F 12| F[Microbial FASTQ<br>+ Host BAM]
    F -->|06 MetaPhlAn| G[Taxonomic profile]
    F -->|07 MEGAHIT| J[Assembly<br>contigs.fa]
    J -->|08 MetaBAT2| K[Draft bins]
    F -->|08 remap for depth| K
    K -->|09 CheckM2| L[Quality report]
    L -->|10 filter Comp - 5·Cont ≥ 50| M[High-quality MAGs]
    K --> M
    M -->|11 GTDB-Tk classify_wf| N[Taxonomy]
```

---

## Step 0 — Connect to the Mjolnir server

All of the work in this practical runs on **Mjolnir**, KU's HPC cluster. Your laptop is only a terminal — nothing heavy runs locally. To connect to Mjolnir, you first need to be on the KU network (physically or via VPN) before you can reach it.

**Connect to the KU IT VPN.** Open the Cisco Secure Client (or the VPN client your faculty uses), connect to the KU IT VPN endpoint. Make sure to approve the **two-factor authentication (2FA)** prompt on your phone when it pops up — the connection will not complete until you do.

**SSH into Mjolnir.** Once the VPN indicator shows "connected", open a terminal (Terminal on macOS/Linux. For Windows users, you should have the WSL) and run:

```bash
ssh <KU_USER>@mjolnirgate.unicph.domain
```

Replace `<KU_USER>` with your KU username. You will be prompted for your KU password. The first time you connect, SSH will ask you to accept the server's fingerprint — type `yes`.

**Verify you are in.** After a successful login you should see a welcome banner and a shell prompt on the server. Your prompt should now show the Mjolnir hostname rather than your laptop's.


From this shell, every subsequent command in this handout runs **on Mjolnir, not on your laptop**. If you ever lose your connection (VPN drops, laptop sleeps, etc.), simply redo the VPN and SSH steps.

---

## Before you start — How to find software and build a submission script

### Finding software on Mjolnir

Before writing your scripts, it is helpful to know which software is already installed as modules. Use these commands:

```bash
# List all available modules (long list — pipe through less or grep)
module avail

# Search for a specific tool (e.g. samtools)
module avail samtools

# See the details of a specific module (version, paths, dependencies)
module show samtools/1.21
```

Some tools in this practical are available as modules (e.g. `samtools/1.21`, `bowtie2/2.4.2`, `fastp`, `metaphlan/4.1.1`). Others are installed via conda and need an `export PATH=...` line instead — each step below tells you exactly which to use.

### The SLURM header

Mjolnir is a shared cluster, so you do not just run `fastp` or `megahit` directly in your login shell — that would hog the login node that everyone else is using. Instead, you write a **submission script** and **submit it as a job** to SLURM, which queues it and assigns it to a compute node with the CPUs, memory, and time you requested.

Every submission script has three parts:

1. **The SLURM header** — a block of `#SBATCH` lines that tell the scheduler what resources you need.
2. **Load the software** — `module load` or `export PATH` lines.
3. **Run the core commands** — the actual bioinformatics commands for that step.

Here is the SLURM header pattern used throughout this project, annotated:

```bash
#!/bin/bash
#SBATCH --job-name=myJobName                                     # name shown in squeue — can be anything
#SBATCH --output=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.out   # stdout log
#SBATCH --error=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.err    # stderr log
#SBATCH --ntasks=1                                               # one task (one process group)
#SBATCH --cpus-per-task=10                                       # CPUs available to that task
#SBATCH --mem-per-cpu=10G                                        # RAM per CPU (total = cpus × mem-per-cpu)
#SBATCH --time=03:00:00                                          # HH:MM:SS wall-clock limit
#SBATCH --mail-type=end                                          # email me when it finishes
#SBATCH --mail-type=fail                                         # email me if it fails
#SBATCH --mail-user=<your.name>@bio.ku.dk                        # your KU email
#SBATCH --reservation=NBIB25004U                                 # class reservation
#SBATCH --account=teaching                                       # class billing account
```

> [!IMPORTANT]
> Before you submit any job, make sure to:
> - Replace `<KU_USER>` with your KU username in the `--output` and `--error` lines.
> - Replace `<your.name>@bio.ku.dk` with your actual KU email.
> - Create the logs directory: `mkdir -p /maps/projects/course_1/people/<KU_USER>/logs`
> - Leave `--reservation` and `--account` as given — they tell SLURM to use the class allocation.

### Building a submission script — example

Here is what a complete submission script looks like. This example runs a simple `fastp` job:

```bash
#!/bin/bash
#SBATCH --job-name=fastpQC
#SBATCH --output=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.out
#SBATCH --error=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=10G
#SBATCH --time=03:00:00
#SBATCH --mail-type=end
#SBATCH --mail-type=fail
#SBATCH --mail-user=<your.name>@bio.ku.dk
#SBATCH --reservation=NBIB25004U
#SBATCH --account=teaching

# ── 1. Load the software ──
module load fastp

# ── 2. Run the core commands ──
fastp \
    --in1  ./01_raw_reads/vaginal/SRR513791/SRR513791_1.fastq \
    --in2  ./01_raw_reads/vaginal/SRR513791/SRR513791_2.fastq \
    --out1 ./02_reads_preprocessing/vaginal/SRR513791/SRR513791_1.trimmed.fastq.gz \
    --out2 ./02_reads_preprocessing/vaginal/SRR513791/SRR513791_2.trimmed.fastq.gz \
    --trim_poly_g \
    --trim_poly_x \
    --low_complexity_filter \
    --n_base_limit 5 \
    --qualified_quality_phred 20 \
    --length_required 60 \
    --thread 8 \
    --html  ./02_reads_preprocessing/vaginal/SRR513791/SRR513791_fastp_report.html \
    --json  ./02_reads_preprocessing/vaginal/SRR513791/SRR513791_fastp_report.json
```

You save this as a `.sh` file (e.g. `my_fastp.sh`), then submit it:

```bash
sbatch my_fastp.sh
```

That is the pattern for every step: SLURM header → load software → core commands. The steps below give you the core commands and, for the first two steps, complete ready-to-submit scripts. For the remaining steps you will build your own scripts following the same pattern.

### Submitting and monitoring jobs

```bash
# Submit a script
sbatch my_script.sh
# SLURM responds: Submitted batch job 1234567

# Check your running/pending jobs
squeue -u <KU_USER>

# Watch the output log in real time
tail -f /maps/projects/course_1/people/<KU_USER>/logs/myJobName_1234567.out

# Watch the error log
tail -f /maps/projects/course_1/people/<KU_USER>/logs/myJobName_1234567.err

# Cancel a job
scancel <JOBID>
```

> [!TIP]
> Every time you submit something, check `squeue -u <KU_USER>` to confirm it is queued, then `tail` the `.out` file to confirm it started doing what you expected. If the `.err` file fills up immediately, something is wrong — read it before resubmitting.

> [!IMPORTANT]
> Make sure you know where you are saving the log files (`/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.err`) and constantly check them for troubleshooting.

---

## Setup — working directory and variables

All commands in this practical assume you are working inside **your group's project directory**. Navigate there before doing anything else:

```bash
# Replace with your actual group path — here is an example for group 3:
cd /maps/projects/course_1/scratch/group3/group-project-group-3/week18-preprocessing
```

> [!IMPORTANT]
> Every relative path in this document (e.g. `./01_raw_reads`) is relative to this working directory. If you open a new terminal or reconnect after a VPN drop, remember to `cd` back here before running any commands.

Create the top-level project directories now so they are ready when you need them:

```bash
mkdir -p 01_raw_reads
mkdir -p 02_reads_preprocessing
mkdir -p 03_metaphlan_abd
mkdir -p 04_assembly_megahit
mkdir -p 05_binning_metabat2
mkdir -p 06_quality_checkm2
mkdir -p 07_all_hq_mags
mkdir -p 08_taxa_gtdbtk
```

The example walks through the accession **SRR513791** (vaginal bodysite) but you can swap in any paired-end metagenome. Adapt these variables for your own samples.

```bash
# ── Sample identity ──────────────────────────────────────────────
ACCESSION=SRR513791
BODYSITE=vaginal
THREADS=8

# ── Project directories ─────────────────────────────────────────
RAW_DIR=./01_raw_reads
PREP_DIR=./02_reads_preprocessing
METAPHLAN_DIR=./03_metaphlan_abd
ASSEMBLY_DIR=./04_assembly_megahit
BINNING_DIR=./05_binning_metabat2
CHECKM2_DIR=./06_quality_checkm2
HQ_MAGS_DIR=./07_all_hq_mags
GTDBTK_DIR=./08_taxa_gtdbtk

# ── Reference databases (shared, read-only — do NOT copy these) ─

# Host genome bowtie2 index (pre-built from hg38)
#   The index files are hg38.1.bt2, hg38.2.bt2, ... hg38.rev.2.bt2
#   The basename to pass to bowtie2 -x is:
#     /maps/projects/course_1/data/human_genome_db/hg38
HOST_INDEX_DIR=/maps/projects/course_1/data/human_genome_db

# MetaPhlAn marker-gene database
METAPHLAN_DB_DIR=/maps/datasets/globe_databases/metaphlan/20241118
METAPHLAN_INDEX=mpa_vJun23_CHOCOPhlAnSGB_202403

# CheckM2 DIAMOND database
CHECKM2_DB=/maps/datasets/globe_databases/checkm2/20250215/CheckM2_database/uniref100.KO.1.dmnd

# GTDB-Tk reference data (R232, required for GTDB-Tk 2.7)
GTDBTK_DB=/maps/projects/course_1/data/gtdb232/release232

# ── Convenience paths (derived — no need to edit) ────────────────
SAMPLE_PREP=${PREP_DIR}/${BODYSITE}/${ACCESSION}
CLEAN_DIR=${SAMPLE_PREP}/cleaned
```

---

## Step 1 — Download and extract reads from SRA

[`sra-tools`](https://github.com/ncbi/sra-tools/wiki/01.-Downloading-SRA-Toolkit) splits the job into three commands: **prefetch** pulls the compressed `.sra` archive from NCBI, **vdb-validate** checks its integrity (you do not want to spend the afternoon debugging a corrupted download), and **fasterq-dump** extracts the actual reads into `_1.fastq` / `_2.fastq`. The `--max-size 1t` flag on prefetch lifts the default size cap so that large metagenomes are not rejected, and `-e` controls how many threads fasterq-dump uses for extraction.

> [!IMPORTANT]
> **You do not have to download the data yourself.** All accessions have already been downloaded and are available at:
>
> ```
> /maps/projects/course_1/people/fvb335/01_raw_reads
> ```
>
> You can copy the accessions you need into your own `01_raw_reads/` directory, preserving the bodysite layout:
>
> ```bash
> mkdir -p ./01_raw_reads/vaginal
> cp -r /maps/projects/course_1/people/fvb335/01_raw_reads/vaginal/SRR513791 \
>       ./01_raw_reads/vaginal/
> ```
>
> Verify the copy worked:
>
> ```bash
> ls ./01_raw_reads/vaginal/SRR513791/
> # Should show: SRR513791_1.fastq  SRR513791_2.fastq  SRR513791.sra  SRR513791_validation.txt
> ```
>
> If you use the pre-downloaded data, skip ahead to **Step 2**. The rest of this section explains how to download yourself, which is useful to know for your own future projects.

### Loading the software

```bash
module load sratoolkit
```

### Core commands

```bash
# Create the bodysite folder so prefetch can place the accession inside it
mkdir -p ${RAW_DIR}/${BODYSITE}

# 1. Download the .sra archive
#    prefetch creates a subfolder named after the accession automatically,
#    so the archive lands at: ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}.sra
prefetch ${ACCESSION} --max-size 1t -p -O ${RAW_DIR}/${BODYSITE}

# 2. Validate the download
vdb-validate ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}.sra \
    > ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}_validation.txt 2>&1

# 3. Extract to paired-end FASTQ
fasterq-dump ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}.sra \
    -e ${THREADS} \
    -O ${RAW_DIR}/${BODYSITE}/${ACCESSION} \
    -p
```

### Complete submission script for step 1

Save this as `step01_download.sh` (edit `<KU_USER>` and `<your.name>` first), then submit with `sbatch step01_download.sh`:

```bash
#!/bin/bash
#SBATCH --job-name=download_sra
#SBATCH --output=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.out
#SBATCH --error=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem-per-cpu=10G
#SBATCH --time=03:00:00
#SBATCH --mail-type=end
#SBATCH --mail-type=fail
#SBATCH --mail-user=<your.name>@bio.ku.dk
#SBATCH --reservation=NBIB25004U
#SBATCH --account=teaching

# ── Load software ──
module load sratoolkit

# ── Variables — edit these for your sample ──
ACCESSION=SRR513791
BODYSITE=vaginal
THREADS=10
RAW_DIR=./01_raw_reads

# ── Run ──
mkdir -p ${RAW_DIR}/${BODYSITE}

prefetch ${ACCESSION} --max-size 1t -p -O ${RAW_DIR}/${BODYSITE}

vdb-validate ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}.sra \
    > ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}_validation.txt 2>&1

fasterq-dump ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}.sra \
    -e ${THREADS} \
    -O ${RAW_DIR}/${BODYSITE}/${ACCESSION} \
    -p

echo "Done! Files are in ${RAW_DIR}/${BODYSITE}/${ACCESSION}/"
```

### How your directory structure should look after step 1

```
01_raw_reads/
└── vaginal/
    └── SRR513791/
        ├── SRR513791.sra
        ├── SRR513791_validation.txt
        ├── SRR513791_1.fastq
        └── SRR513791_2.fastq
```

### Troubleshooting

**"This sra toolkit installation has not been configured."** This is the most common error at this step. The sra-tools need a one-time configuration before they work. Start an interactive SLURM session, load the module, run the config, and just save and exit:

```bash
# Request a short interactive session
srun --reservation=NBIB25004U --account=teaching \
     --cpus-per-task=1 --mem=4G --time=00:10:00 --pty bash

# Once on the compute node:
module load sratoolkit
vdb-config --interactive
```

A text-based interface appears. You do not need to change anything — just press `s` to **save** and then `x` to **exit**. This creates a configuration file at `~/.ncbi/user-settings.mkfg` that persists across sessions. After this, try `prefetch` again — the error should be gone.

> [!TIP]
> **Other common issues:**
> - **"cannot resolve..." / network errors** — The compute node may not have internet access. Ask the instructor.
> - **Download seems stuck or very slow** — Metagenome files can be large (several GB). The `-p` flag shows progress. If interrupted, `prefetch` resumes from where it left off.

---

## Step 2 — Quality trimming with [fastp](https://github.com/OpenGene/fastp)

[fastp](https://github.com/OpenGene/fastp) performs adapter trimming, quality filtering, and basic read sanitisation in a single pass, and produces an HTML/JSON report that you should skim before moving on. The flags used follow the class's standard preset: `--trim_poly_g` and `--trim_poly_x` remove artefactual poly-G (Illumina sequencing bias) and poly-X tails; `--low_complexity_filter` drops low-complexity reads; `--n_base_limit 5` discards reads with more than 5 N bases; `--qualified_quality_phred 20` requires Phred ≥ 20 for a base to count as "qualified"; and `--length_required 60` drops reads shorter than 60 bp after trimming.

### Loading the software

```bash
module load fastp
```

### Core commands

```bash
mkdir -p ${SAMPLE_PREP}

fastp \
    --in1  ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}_1.fastq \
    --in2  ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}_2.fastq \
    --out1 ${SAMPLE_PREP}/${ACCESSION}_1.trimmed.fastq.gz \
    --out2 ${SAMPLE_PREP}/${ACCESSION}_2.trimmed.fastq.gz \
    --trim_poly_g \
    --trim_poly_x \
    --low_complexity_filter \
    --n_base_limit 5 \
    --qualified_quality_phred 20 \
    --length_required 60 \
    --thread ${THREADS} \
    --html  ${SAMPLE_PREP}/${ACCESSION}_fastp_report.html \
    --json  ${SAMPLE_PREP}/${ACCESSION}_fastp_report.json
```

### Complete submission script for step 2

Save this as `step02_fastp.sh` (edit `<KU_USER>` and `<your.name>` first), then submit with `sbatch step02_fastp.sh`:

```bash
#!/bin/bash
#SBATCH --job-name=fastpQC
#SBATCH --output=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.out
#SBATCH --error=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=10G
#SBATCH --time=03:00:00
#SBATCH --mail-type=end
#SBATCH --mail-type=fail
#SBATCH --mail-user=<your.name>@bio.ku.dk
#SBATCH --reservation=NBIB25004U
#SBATCH --account=teaching

# ── Load software ──
module load fastp

# ── Variables — edit these for your sample ──
ACCESSION=SRR513791
BODYSITE=vaginal
THREADS=8
RAW_DIR=./01_raw_reads
PREP_DIR=./02_reads_preprocessing

SAMPLE_PREP=${PREP_DIR}/${BODYSITE}/${ACCESSION}

# ── Run ──
mkdir -p ${SAMPLE_PREP}

fastp \
    --in1  ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}_1.fastq \
    --in2  ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}_2.fastq \
    --out1 ${SAMPLE_PREP}/${ACCESSION}_1.trimmed.fastq.gz \
    --out2 ${SAMPLE_PREP}/${ACCESSION}_2.trimmed.fastq.gz \
    --trim_poly_g \
    --trim_poly_x \
    --low_complexity_filter \
    --n_base_limit 5 \
    --qualified_quality_phred 20 \
    --length_required 60 \
    --thread ${THREADS} \
    --html  ${SAMPLE_PREP}/${ACCESSION}_fastp_report.html \
    --json  ${SAMPLE_PREP}/${ACCESSION}_fastp_report.json

echo "Done! Outputs are in ${SAMPLE_PREP}/"
```

**Outputs:** trimmed gzipped FASTQs and an HTML report. Open the HTML and check: duplication rate, quality curves, and how many reads survived filtering.

### How your directory structure should look after step 2

```
02_reads_preprocessing/
└── vaginal/
    └── SRR513791/
        ├── SRR513791_1.trimmed.fastq.gz
        ├── SRR513791_2.trimmed.fastq.gz
        ├── SRR513791_fastp_report.html
        └── SRR513791_fastp_report.json
```

> [!TIP]
> **Copy the fastp report to your laptop.** The HTML report is meant to be opened in a browser, which you cannot do on Mjolnir. From a terminal **on your own computer** (not inside the Mjolnir SSH session — open a new local terminal), pull the report down with `rsync`:
>
> ```bash
> # Run this on your LOCAL machine — adjust the group path to your own
> rsync -avhP \
>     <KU_USER>@mjolnirgate.unicph.domain:<YOUR_GROUP_PATH>/02_reads_preprocessing/vaginal/SRR513791/SRR513791_fastp_report.html \
>     ~/Downloads/
> ```
>
> Double-click the file in `~/Downloads/` to open it in your browser. The `rsync` flags: `-a` preserves permissions/timestamps, `-v` is verbose, `-h` prints human-readable sizes, and `-P` shows a progress bar and resumes partial transfers.

---

## Step 3.1 — Build a bowtie2 index of the host genome

Before we can map reads against the host, bowtie2 needs a pre-indexed version of the host FASTA. This is a one-time step per host genome — you do not repeat it per sample.

> [!NOTE]
> **For this class, the hg38 index is already built and shared.** You do not need to run this step. The pre-built index files are at:
>
> ```
> /maps/projects/course_1/data/human_genome_db/
> ├── hg38.fa              ← the original FASTA
> ├── hg38.1.bt2           ← bowtie2 index files
> ├── hg38.2.bt2
> ├── hg38.3.bt2
> ├── hg38.4.bt2
> ├── hg38.rev.1.bt2
> └── hg38.rev.2.bt2
> ```
>
> The **basename** you will pass to `bowtie2 -x` in the next step is:
>
> ```
> /maps/projects/course_1/data/human_genome_db/hg38
> ```
>
> (That is, the path without the `.1.bt2` / `.2.bt2` / ... suffix.)

For reference, if you ever need to build your own index (e.g. for a different host organism), the command is:

```bash
module load bowtie2/2.4.2
bowtie2-build <genome.fa> <output_prefix> --threads ${THREADS}
```

For hg38 this takes ~1 hour and ~120 GB RAM. The class index was built with:

```bash
bowtie2-build /maps/projects/course_1/data/human_genome_db/hg38.fa \
              /maps/projects/course_1/data/human_genome_db/hg38 \
              --threads 31
```

---

## Step 3.2 — Map trimmed reads to the host genome

We align the quality-controlled reads to the host and stream the result directly into samtools to convert SAM → BAM → sorted BAM, avoiding a large intermediate SAM file on disk. The bowtie2 alignment summary (how many reads mapped, concordantly/discordantly, etc.) is captured with `2>` into a log file. `-p` sets bowtie2 threads; `-@` sets samtools threads.

> [!NOTE]
> From this step onwards, you will build your own submission scripts following the same pattern as steps 1 and 2: SLURM header → load software → core commands. Adjust `--cpus-per-task`, `--mem-per-cpu`, and `--time` to match the recommendations in each step.

### Loading the software

```bash
module load bowtie2/2.4.2 samtools/1.21
```

### Core commands

```bash
bowtie2 -x ${HOST_INDEX_DIR}/hg38 \
        -1 ${SAMPLE_PREP}/${ACCESSION}_1.trimmed.fastq.gz \
        -2 ${SAMPLE_PREP}/${ACCESSION}_2.trimmed.fastq.gz \
        -p ${THREADS} \
        2> ${SAMPLE_PREP}/${ACCESSION}.bowtie2.log \
    | samtools view -bS -@ ${THREADS} - \
    | samtools sort  -@ ${THREADS} -o ${SAMPLE_PREP}/${ACCESSION}.host.bam -
```

### Example: mapping SRR513791 against hg38

```bash
module load bowtie2/2.4.2 samtools/1.21

bowtie2 -x /maps/projects/course_1/data/human_genome_db/hg38 \
        -1 ./02_reads_preprocessing/vaginal/SRR513791/SRR513791_1.trimmed.fastq.gz \
        -2 ./02_reads_preprocessing/vaginal/SRR513791/SRR513791_2.trimmed.fastq.gz \
        -p 8 \
        2> ./02_reads_preprocessing/vaginal/SRR513791/SRR513791.bowtie2.log \
    | samtools view -bS -@ 8 - \
    | samtools sort  -@ 8 -o ./02_reads_preprocessing/vaginal/SRR513791/SRR513791.host.bam -
```

**SLURM recommendation:** `--cpus-per-task=20 --mem-per-cpu=10G --time=03:00:00`

**Outputs:** `SRR513791.host.bam` (coordinate-sorted BAM containing all reads mapped against hg38) and `SRR513791.bowtie2.log` (alignment summary — check the overall alignment rate).

### How your directory structure should look after step 3.2

```
02_reads_preprocessing/
└── vaginal/
    └── SRR513791/
        ├── SRR513791_1.trimmed.fastq.gz
        ├── SRR513791_2.trimmed.fastq.gz
        ├── SRR513791_fastp_report.html
        ├── SRR513791_fastp_report.json
        ├── SRR513791.bowtie2.log          ← NEW
        └── SRR513791.host.bam             ← NEW
```

---

## Step 4 — BAM statistics

Four quick samtools commands give you a feel for the mapping result. `index` builds a `.bai` so random-access tools (and `idxstats`) work; `flagstat` is a human-readable summary of mapped/unmapped/paired counts; `idxstats` reports reads per reference sequence (useful when the host has many chromosomes); `stats` is the most detailed report — insert size distribution, GC content, error rate.

### Loading the software

```bash
module load samtools/1.21
```

### Core commands

```bash
BAM=${SAMPLE_PREP}/${ACCESSION}.host.bam

samtools index    -@ ${THREADS} ${BAM}
samtools flagstat -@ ${THREADS} ${BAM} > ${SAMPLE_PREP}/${ACCESSION}.flagstat.txt
samtools idxstats -@ ${THREADS} ${BAM} > ${SAMPLE_PREP}/${ACCESSION}.idxstats.txt
samtools stats    -@ ${THREADS} ${BAM} > ${SAMPLE_PREP}/${ACCESSION}.stats.txt
```

### Example: stats for SRR513791

```bash
module load samtools/1.21

BAM=./02_reads_preprocessing/vaginal/SRR513791/SRR513791.host.bam

samtools index    -@ 8 ${BAM}
samtools flagstat -@ 8 ${BAM} > ./02_reads_preprocessing/vaginal/SRR513791/SRR513791.flagstat.txt
samtools idxstats -@ 8 ${BAM} > ./02_reads_preprocessing/vaginal/SRR513791/SRR513791.idxstats.txt
samtools stats    -@ 8 ${BAM} > ./02_reads_preprocessing/vaginal/SRR513791/SRR513791.stats.txt
```

**SLURM recommendation:** `--cpus-per-task=8 --mem-per-cpu=8G --time=03:00:00`

**Outputs:** four text reports beside the BAM. Check `flagstat` first — the fraction mapped tells you roughly how much host contamination the sample carries.

```bash
# Quick check — how many reads mapped to the host?
cat ./02_reads_preprocessing/vaginal/SRR513791/SRR513791.flagstat.txt
```

> [!TIP]
> You can combine Steps 3.2 and 4 into a single submission script — they use the same modules and run sequentially on the same BAM file.

### How your directory structure should look after step 4

```
02_reads_preprocessing/
└── vaginal/
    └── SRR513791/
        ├── SRR513791_1.trimmed.fastq.gz
        ├── SRR513791_2.trimmed.fastq.gz
        ├── SRR513791_fastp_report.html
        ├── SRR513791_fastp_report.json
        ├── SRR513791.bowtie2.log
        ├── SRR513791.host.bam
        ├── SRR513791.host.bam.bai         ← NEW
        ├── SRR513791.flagstat.txt          ← NEW
        ├── SRR513791.idxstats.txt          ← NEW
        └── SRR513791.stats.txt             ← NEW
```

---

## Step 5 — Split the BAM into microbial reads and host reads

The host BAM contains both host and microbial reads; we now separate them. SAM flag bit `12` encodes "read unmapped AND mate unmapped". `-f 12` keeps pairs where both mates failed to map to the host (these are our microbial reads); `-F 12` keeps pairs where at least one mate mapped (these are the host reads).

> [!WARNING]
> The microbial BAM **must be name-sorted** (`samtools sort -n`) before extraction because `samtools fastq` requires reads to be adjacent to their mates to pair them correctly. Skipping the name-sort can **silently misplace reads** — the output looks fine but the pairs are wrong. Do not skip this.

### Loading the software

```bash
module load samtools/1.21
```

### Core commands

```bash
mkdir -p ${CLEAN_DIR}
BAM=${SAMPLE_PREP}/${ACCESSION}.host.bam

# --- Microbial side: both mates unmapped (-f 12) ---
samtools view -b -f 12 -@ ${THREADS} ${BAM} \
    | samtools sort  -n -@ ${THREADS} - \
    | samtools fastq    -@ ${THREADS} \
        -1 ${CLEAN_DIR}/${ACCESSION}_1_clean.fq.gz \
        -2 ${CLEAN_DIR}/${ACCESSION}_2_clean.fq.gz \
        -0 /dev/null -s /dev/null -n -

# --- Host side: NOT both unmapped (-F 12) ---
samtools view -b -F 12 -@ ${THREADS} ${BAM} \
    | samtools sort     -@ ${THREADS} \
        -o ${CLEAN_DIR}/${ACCESSION}.host.sorted.bam -
```

### Example: splitting SRR513791

```bash
module load samtools/1.21

mkdir -p ./02_reads_preprocessing/vaginal/SRR513791/cleaned

BAM=./02_reads_preprocessing/vaginal/SRR513791/SRR513791.host.bam

# Microbial reads (both mates unmapped)
samtools view -b -f 12 -@ 8 ${BAM} \
    | samtools sort  -n -@ 8 - \
    | samtools fastq    -@ 8 \
        -1 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_1_clean.fq.gz \
        -2 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_2_clean.fq.gz \
        -0 /dev/null -s /dev/null -n -

# Host reads (at least one mate mapped)
samtools view -b -F 12 -@ 8 ${BAM} \
    | samtools sort     -@ 8 \
        -o ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791.host.sorted.bam -
```

**SLURM recommendation:** `--cpus-per-task=11 --mem-per-cpu=6G --time=03:00:00`

**Outputs:** cleaned microbial FASTQs (`*_1_clean.fq.gz` / `*_2_clean.fq.gz`) and a host-only sorted BAM, all inside the `cleaned/` subfolder.

> [!IMPORTANT]
> **Everything downstream uses the cleaned FASTQs.** A common mistake is to assemble or profile using the raw or trimmed reads instead of the host-depleted `*_clean.fq.gz` files. After this step, always use the files from the `cleaned/` folder.

### How your directory structure should look after step 5

```
02_reads_preprocessing/
└── vaginal/
    └── SRR513791/
        ├── cleaned/                                ← NEW directory
        │   ├── SRR513791_1_clean.fq.gz             ← microbial R1
        │   ├── SRR513791_2_clean.fq.gz             ← microbial R2
        │   └── SRR513791.host.sorted.bam           ← host-only BAM
        ├── SRR513791_1.trimmed.fastq.gz
        ├── SRR513791_2.trimmed.fastq.gz
        ├── SRR513791_fastp_report.html
        ├── SRR513791_fastp_report.json
        ├── SRR513791.bowtie2.log
        ├── SRR513791.host.bam
        ├── SRR513791.host.bam.bai
        ├── SRR513791.flagstat.txt
        ├── SRR513791.idxstats.txt
        └── SRR513791.stats.txt
```

---

## Step 6 — Taxonomic profiling with [MetaPhlAn](https://github.com/biobakery/MetaPhlAn)

[MetaPhlAn](https://github.com/biobakery/MetaPhlAn) profiles the community by mapping reads to a database of clade-specific marker genes — it gives you a fast "who is there" answer without assembly. `--bowtie2db` and `--index` point to the pre-downloaded marker-gene database and the specific release you want to use; the two input FASTQs are passed as a single comma-separated string; `--input_type fastq` tells MetaPhlAn the inputs are raw reads (rather than an existing bowtie2 mapping); `--bowtie2out` stores the intermediate mapping so you can re-run profiling without redoing the alignment.

### Loading the software

```bash
module load metaphlan/4.1.1 bowtie2
```

### Core commands

```bash
METAPHLAN_OUT=${METAPHLAN_DIR}/${BODYSITE}/${ACCESSION}
mkdir -p ${METAPHLAN_OUT}

metaphlan \
    ${CLEAN_DIR}/${ACCESSION}_1_clean.fq.gz,${CLEAN_DIR}/${ACCESSION}_2_clean.fq.gz \
    --bowtie2out ${METAPHLAN_OUT}/${ACCESSION}.mapout.bz2 \
    --bowtie2db  ${METAPHLAN_DB_DIR} \
    --index      ${METAPHLAN_INDEX} \
    --nproc      ${THREADS} \
    --input_type fastq \
    -o ${METAPHLAN_OUT}/${ACCESSION}_metaphlan.txt
```

### Example: profiling SRR513791

```bash
module load metaphlan/4.1.1 bowtie2

mkdir -p ./03_metaphlan_abd/vaginal/SRR513791

metaphlan \
    ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_1_clean.fq.gz,./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_2_clean.fq.gz \
    --bowtie2out ./03_metaphlan_abd/vaginal/SRR513791/SRR513791.mapout.bz2 \
    --bowtie2db  /maps/datasets/globe_databases/metaphlan/20241118 \
    --index      mpa_vJun23_CHOCOPhlAnSGB_202403 \
    --nproc      8 \
    --input_type fastq \
    -o ./03_metaphlan_abd/vaginal/SRR513791/SRR513791_metaphlan.txt
```

**SLURM recommendation:** `--cpus-per-task=11 --mem-per-cpu=8G --time=03:00:00`

**Outputs:** a tab-separated profile (`*_metaphlan.txt`) with relative abundances per taxonomic rank, and the compressed bowtie2 mapping (`*.mapout.bz2`).

### How your directory structure should look after step 6

```
03_metaphlan_abd/
└── vaginal/
    └── SRR513791/
        ├── SRR513791.mapout.bz2
        └── SRR513791_metaphlan.txt
```

> [!TIP]
> **Merge per-sample profiles into a single abundance table.** Once all samples have finished profiling, MetaPhlAn ships with `merge_metaphlan_tables.py` to combine them:
>
> ```bash
> module load metaphlan/4.1.1
>
> merge_metaphlan_tables.py \
>     ./03_metaphlan_abd/*/*/*_metaphlan.txt \
>     > ./03_metaphlan_abd/merged_metaphlan_abd_table.txt
> ```
>
> The two globs (`*/*/`) expand to `<bodysite>/<accession>/`, so the command picks up every sample across every bodysite. Check the result:
>
> ```bash
> head -n 5 ./03_metaphlan_abd/merged_metaphlan_abd_table.txt
> ```

> [!TIP]
> **Copy the MetaPhlAn profile to your laptop.** From a terminal **on your local computer**:
>
> ```bash
> rsync -avhP \
>     <KU_USER>@mjolnirgate.unicph.domain:<YOUR_GROUP_PATH>/03_metaphlan_abd/vaginal/SRR513791/SRR513791_metaphlan.txt \
>     ~/Downloads/
> ```

---

## Step 7 — Assembly with [MEGAHIT](https://github.com/voutcn/megahit)

[MEGAHIT](https://github.com/voutcn/megahit) is a fast de-Bruijn graph assembler built for metagenomes. We assemble only the cleaned microbial reads. `--min-contig-len 1500` discards short, fragmented contigs that would not be usable for binning anyway.

> [!WARNING]
> MEGAHIT refuses to run if its output directory already exists. If you need to re-run, delete the directory first (`rm -rf <output_dir>`) or pass `--continue` to resume a previous run.

### Loading the software

```bash
export PATH=/opt/shared_software/shared_envmodules/conda/megahit-1.2.9/bin:$PATH
megahit --version    # verify it is available
```

### Core commands

```bash
MEGAHIT_OUT=${ASSEMBLY_DIR}/${BODYSITE}/${ACCESSION}

megahit \
    -t ${THREADS} \
    --min-contig-len 1500 \
    --verbose \
    -1 ${CLEAN_DIR}/${ACCESSION}_1_clean.fq.gz \
    -2 ${CLEAN_DIR}/${ACCESSION}_2_clean.fq.gz \
    -o ${MEGAHIT_OUT}
```

### Example: assembling SRR513791

```bash
export PATH=/opt/shared_software/shared_envmodules/conda/megahit-1.2.9/bin:$PATH

megahit \
    -t 8 \
    --min-contig-len 1500 \
    --verbose \
    -1 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_1_clean.fq.gz \
    -2 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_2_clean.fq.gz \
    -o ./04_assembly_megahit/vaginal/SRR513791
```

**SLURM recommendation:** `--cpus-per-task=11 --mem-per-cpu=10G --time=05:00:00`

**Outputs:** `final.contigs.fa` inside the output directory. That file is the input for binning.

### How your directory structure should look after step 7

```
04_assembly_megahit/
└── vaginal/
    └── SRR513791/
        ├── checkpoints.txt
        ├── done
        ├── final.contigs.fa          ← the assembled contigs
        ├── intermediate_contigs/
        ├── log
        └── options.json
```

---

## Step 8 — Binning with [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/src/master/)

Binning groups contigs that likely belong to the same organism. MetaBAT2 uses two signals: **tetranucleotide composition** and **per-contig coverage depth**. Getting a good depth signal requires four sub-steps: index the assembly, map the cleaned reads back to it, compute per-contig coverage with `jgi_summarize_bam_contig_depths`, and finally run `metabat2`. The `-m 1500` matches the minimum contig length we used at assembly, `-a` points to the depth file, and `--saveCls` stores the cluster assignments for later inspection.

### Loading the software

```bash
module load bowtie2/2.4.2 samtools/1.21
export PATH=/opt/shared_software/shared_envmodules/conda/metabat2-2.17/bin:$PATH
```

### Core commands

```bash
ASM=${ASSEMBLY_DIR}/${BODYSITE}/${ACCESSION}/final.contigs.fa
SAMPLE_BIN=${BINNING_DIR}/${BODYSITE}/${ACCESSION}
mkdir -p ${SAMPLE_BIN}/bowtie2_index ${SAMPLE_BIN}/bins

# 8.1 Index the assembly
bowtie2-build --threads ${THREADS} ${ASM} ${SAMPLE_BIN}/bowtie2_index/${ACCESSION}

# 8.2 Map cleaned reads back to the assembly -> sorted BAM
bowtie2 -p ${THREADS} \
        -x ${SAMPLE_BIN}/bowtie2_index/${ACCESSION} \
        -1 ${CLEAN_DIR}/${ACCESSION}_1_clean.fq.gz \
        -2 ${CLEAN_DIR}/${ACCESSION}_2_clean.fq.gz \
    | samtools view -bS - \
    | samtools sort -@ ${THREADS} -o ${SAMPLE_BIN}/${ACCESSION}.bam -
samtools index ${SAMPLE_BIN}/${ACCESSION}.bam

# 8.3 Compute per-contig depth
jgi_summarize_bam_contig_depths \
    --outputDepth ${SAMPLE_BIN}/${ACCESSION}_metabat.depth \
    ${SAMPLE_BIN}/${ACCESSION}.bam

# 8.4 Run MetaBAT2
metabat2 \
    -i ${ASM} \
    -a ${SAMPLE_BIN}/${ACCESSION}_metabat.depth \
    -o ${SAMPLE_BIN}/bins/${ACCESSION}_bin \
    -m 1500 \
    -t ${THREADS} \
    --saveCls
```

### Example: binning SRR513791

```bash
module load bowtie2/2.4.2 samtools/1.21
export PATH=/opt/shared_software/shared_envmodules/conda/metabat2-2.17/bin:$PATH

ASM=./04_assembly_megahit/vaginal/SRR513791/final.contigs.fa
SAMPLE_BIN=./05_binning_metabat2/vaginal/SRR513791
mkdir -p ${SAMPLE_BIN}/bowtie2_index ${SAMPLE_BIN}/bins

# 8.1 Index the assembly
bowtie2-build --threads 8 ${ASM} ${SAMPLE_BIN}/bowtie2_index/SRR513791

# 8.2 Map cleaned reads -> sorted BAM
bowtie2 -p 8 \
        -x ${SAMPLE_BIN}/bowtie2_index/SRR513791 \
        -1 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_1_clean.fq.gz \
        -2 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_2_clean.fq.gz \
    | samtools view -bS - \
    | samtools sort -@ 8 -o ${SAMPLE_BIN}/SRR513791.bam -
samtools index ${SAMPLE_BIN}/SRR513791.bam

# 8.3 Compute per-contig depth
jgi_summarize_bam_contig_depths \
    --outputDepth ${SAMPLE_BIN}/SRR513791_metabat.depth \
    ${SAMPLE_BIN}/SRR513791.bam

# 8.4 Run MetaBAT2
metabat2 \
    -i ${ASM} \
    -a ${SAMPLE_BIN}/SRR513791_metabat.depth \
    -o ${SAMPLE_BIN}/bins/SRR513791_bin \
    -m 1500 \
    -t 8 \
    --saveCls
```

**SLURM recommendation:** `--cpus-per-task=15 --mem-per-cpu=10G --time=05:00:00`

**Outputs:** one FASTA per bin (`SRR513791_bin.1.fa`, `SRR513791_bin.2.fa`, …) inside `bins/`. The number of bins depends on the sample.

### How your directory structure should look after step 8

```
05_binning_metabat2/
└── vaginal/
    └── SRR513791/
        ├── bins/
        │   ├── SRR513791_bin.1.fa
        │   ├── SRR513791_bin.2.fa
        │   └── ...
        ├── bowtie2_index/
        │   ├── SRR513791.1.bt2
        │   ├── SRR513791.2.bt2
        │   └── ...
        ├── SRR513791.bam
        ├── SRR513791.bam.bai
        └── SRR513791_metabat.depth
```

### Collecting all bins for quality assessment

Before running CheckM2 in the next step, you need to copy **all bins from all samples** into a single folder. This lets CheckM2 assess everything in one run.

```bash
mkdir -p ${BINNING_DIR}/all_bins

# Copy bins from every sample into the shared folder.
# Repeat this for each bodysite/accession you processed.
cp ./05_binning_metabat2/vaginal/SRR513791/bins/*.fa ${BINNING_DIR}/all_bins/
cp ./05_binning_metabat2/vaginal/SRR059458/bins/*.fa ${BINNING_DIR}/all_bins/
cp ./05_binning_metabat2/vaginal/SRR059459/bins/*.fa ${BINNING_DIR}/all_bins/
# ... repeat for gut_adult and gut_infant accessions ...
```

> [!NOTE]
> Because the bin filenames are prefixed with the accession (e.g. `SRR513791_bin.1.fa`), there is no risk of name collisions when you merge everything into one directory.

Verify:

```bash
ls ${BINNING_DIR}/all_bins/ | head
ls ${BINNING_DIR}/all_bins/ | wc -l
```

---

## Step 9 — Bin quality with [CheckM2](https://github.com/chklovski/CheckM2)

[CheckM2](https://github.com/chklovski/CheckM2) estimates the **completeness** and **contamination** of each bin by searching for a machine-learning-curated set of marker genes. It is fast and genome-resolved — much quicker than older marker-gene approaches. `-x fa` tells it the file extension of your bins; `--database_path` points to the pre-built DIAMOND database of marker proteins.

We run CheckM2 **once on all bins** (the `all_bins` folder from the previous step), not per sample.

### Loading the software

```bash
export PATH=/opt/shared_software/shared_envmodules/conda/checkm2-1.0.2/bin:$PATH
checkm2 --version    # verify it is available
```

### Core commands

```bash
checkm2 predict \
    --threads     ${THREADS} \
    --input       ${BINNING_DIR}/all_bins \
    --output-directory ${CHECKM2_DIR} \
    --database_path    ${CHECKM2_DB} \
    -x fa
```

### Example: assessing all bins

```bash
export PATH=/opt/shared_software/shared_envmodules/conda/checkm2-1.0.2/bin:$PATH

checkm2 predict \
    --threads     8 \
    --input       ./05_binning_metabat2/all_bins \
    --output-directory ./06_quality_checkm2 \
    --database_path /maps/datasets/globe_databases/checkm2/20250215/CheckM2_database/uniref100.KO.1.dmnd \
    -x fa
```

**SLURM recommendation:** `--cpus-per-task=25 --mem-per-cpu=4G --time=05:00:00`

> [!WARNING]
> CheckM2 refuses to overwrite an existing output directory. If you need to re-run, delete it first (`rm -rf ./06_quality_checkm2`) or pass `--force`.

**Outputs:** `quality_report.tsv` inside the output directory. The key columns are `Name`, `Completeness`, `Contamination`.

```bash
# Quick look at the results
head ./06_quality_checkm2/quality_report.tsv
```

### How your directory structure should look after step 9

```
06_quality_checkm2/
├── checkm2.log
├── diamond_output/
│   └── DIAMOND_RESULTS.tsv
├── protein_files/
│   ├── SRR513791_bin.1.faa
│   ├── SRR513791_bin.2.faa
│   └── ...
└── quality_report.tsv              ← the key output
```

---

## Step 10 — Filter to high and medium quality MAGs
### ! Follow week 19 instruction from here

We use a simple scoring rule to decide which bins are worth carrying forward:

> **Keep a bin when `Completeness − 5 × Contamination ≥ 50`.**

This penalises contamination five-fold, so a bin that is 90% complete but 10% contaminated (score = 40) is rejected, while a bin that is 70% complete and 2% contaminated (score = 60) is kept. The `awk` one-liner pulls bin names that pass the threshold from the CheckM2 report, and we then copy the matching FASTAs into a single folder ready for GTDB-Tk.

### Core commands (no special software needed — just awk and cp)

```bash
mkdir -p ${HQ_MAGS_DIR}

# Pull HQ bin names (column 1 = Name, 2 = Completeness, 3 = Contamination)
awk -F'\t' 'NR>1 && ($2 - 5*$3) >= 50 { print $1 }' \
    ${CHECKM2_DIR}/quality_report.tsv \
    > ${HQ_MAGS_DIR}/hq_bin_names.txt

# See how many passed
wc -l ${HQ_MAGS_DIR}/hq_bin_names.txt

# Copy the corresponding FASTAs into the HQ folder
while read -r name; do
    cp ${BINNING_DIR}/all_bins/${name}.fa ${HQ_MAGS_DIR}/
done < ${HQ_MAGS_DIR}/hq_bin_names.txt
```

### Example

```bash
mkdir -p ./07_all_hq_mags

awk -F'\t' 'NR>1 && ($2 - 5*$3) >= 50 { print $1 }' \
    ./06_quality_checkm2/quality_report.tsv \
    > ./07_all_hq_mags/hq_bin_names.txt

echo "High-quality bins:"
wc -l ./07_all_hq_mags/hq_bin_names.txt

while read -r name; do
    cp ./05_binning_metabat2/all_bins/${name}.fa ./07_all_hq_mags/
done < ./07_all_hq_mags/hq_bin_names.txt

# Verify
ls ./07_all_hq_mags/*.fa | wc -l
```

> [!TIP]
> This step is fast (just `awk` + `cp`). You can run it directly on the login node — no SLURM job needed.

**Outputs:** a single folder `07_all_hq_mags/` containing only the bins that passed the quality filter.

### How your directory structure should look after step 10

```
07_all_hq_mags/
├── hq_bin_names.txt
├── ERR2641635_bin.10.fa
├── ERR2641635_bin.13.fa
├── SRR513791_bin.1.fa
├── SRR513791_bin.3.fa
└── ...                        ← only bins that passed the filter
```

---

## Step 11 — Taxonomic classification with [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk)

[GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) assigns a standardised GTDB taxonomy to each MAG using a combination of marker-gene placement and whole-genome ANI (Average Nucleotide Identity) against the GTDB reference database. `classify_wf` runs the full pipeline (identify → align → classify) end to end. `--place_species` additionally performs pplacer tree placement on top of the default ANI screen — it is slower but more accurate at the species level. The environment variable `GTDBTK_DATA_PATH` **must** point to the reference data release matching your GTDB-Tk version (R232 for 2.7).

### Loading the software

```bash
export PATH=/opt/shared_software/shared_envmodules/conda/gtdbtk-2.7.0/bin:$PATH
gtdbtk --version    # verify it is available

# GTDB-Tk requires this environment variable to find its database
export GTDBTK_DATA_PATH=/maps/projects/course_1/data/gtdb232/release232
```

### Core commands

```bash
gtdbtk classify_wf \
    --genome_dir ${HQ_MAGS_DIR} \
    --out_dir    ${GTDBTK_DIR} \
    --cpus       ${THREADS} \
    --extension  fa \
    --place_species
```

### Example: classifying all HQ MAGs

```bash
export PATH=/opt/shared_software/shared_envmodules/conda/gtdbtk-2.7.0/bin:$PATH
export GTDBTK_DATA_PATH=/maps/projects/course_1/data/gtdb232/release232

gtdbtk classify_wf \
    --genome_dir ./07_all_hq_mags \
    --out_dir    ./08_taxa_gtdbtk \
    --cpus       8 \
    --extension  fa \
    --place_species
```

> [!CAUTION]
> **Memory requirement:** GTDB-Tk R232 needs **≥ 140 GB RAM** for the pplacer step. In your SLURM header, request accordingly (e.g. `--cpus-per-task=30 --mem-per-cpu=6G` gives 180 GB). If you do not need species-level placement, omit `--place_species` for a faster, lower-memory run that uses ANI only.

**SLURM recommendation:** `--cpus-per-task=30 --mem-per-cpu=6G --time=10:00:00`

> [!WARNING]
> Like CheckM2, GTDB-Tk refuses to overwrite an existing output directory. Delete it first or pass `--force` to re-run.

**Outputs:** `gtdbtk.bac120.summary.tsv` (bacterial MAGs) and/or `gtdbtk.ar53.summary.tsv` (archaeal MAGs) inside the output directory. The `classification` column gives the full GTDB taxonomy string for each MAG.

```bash
# Quick look at the taxonomy assignments
head ./08_taxa_gtdbtk/gtdbtk.bac120.summary.tsv
```

### How your directory structure should look after step 11

```
08_taxa_gtdbtk/
├── align/
│   ├── gtdbtk.bac120.filtered.tsv
│   ├── gtdbtk.bac120.msa.fasta.gz
│   └── gtdbtk.bac120.user_msa.fasta.gz
├── classify/
│   ├── ani_screen/
│   │   └── gtdbtk.bac120.ani_summary.tsv
│   ├── gtdbtk.bac120.classify.tree.*.tree
│   ├── gtdbtk.bac120.summary.tsv        ← main output
│   └── gtdbtk.bac120.tree.mapping.tsv
├── gtdbtk.bac120.summary.tsv -> classify/gtdbtk.bac120.summary.tsv
├── gtdbtk.json
├── gtdbtk.log
├── gtdbtk.warnings.log
└── identify/
    ├── gtdbtk.ar53.markers_summary.tsv
    ├── gtdbtk.bac120.markers_summary.tsv
    ├── gtdbtk.failed_genomes.tsv
    └── gtdbtk.translation_table_summary.tsv
```

---

## End-to-end summary

After running all eleven steps you should have:

| Output                                             | From step | What it is                                      |
|----------------------------------------------------|-----------|-------------------------------------------------|
| `${ACCESSION}_{1,2}.fastq`                         | 1         | Raw paired-end reads                            |
| `${ACCESSION}_{1,2}.trimmed.fastq.gz`              | 2         | Quality-trimmed reads + fastp report            |
| `${ACCESSION}.host.bam` + stats                    | 3–4       | Host-mapping BAM and mapping reports            |
| `${ACCESSION}_{1,2}_clean.fq.gz`                   | 5         | Host-depleted microbial reads                   |
| `${ACCESSION}_metaphlan.txt`                       | 6         | Relative-abundance taxonomic profile            |
| `final.contigs.fa`                                 | 7         | MEGAHIT assembly                                |
| `${ACCESSION}_bin.*.fa`                            | 8         | MetaBAT2 draft bins                             |
| `quality_report.tsv`                               | 9         | CheckM2 completeness / contamination per bin    |
| `07_all_hq_mags/*.fa`                              | 10        | Filtered high-quality MAGs                      |
| `gtdbtk.bac120.summary.tsv`                        | 11        | GTDB taxonomy per MAG                           |

### Complete directory structure

```
your-group-project/week18-preprocessing/
├── 01_raw_reads/
│   ├── gut_adult/
│   │   ├── ERR2641635/
│   │   ├── ERR2641677/
│   │   └── ERR2641733/
│   ├── gut_infant/
│   │   ├── SRR8692206/
│   │   ├── SRR8692207/
│   │   └── SRR8692213/
│   └── vaginal/
│       ├── SRR059458/
│       ├── SRR059459/
│       └── SRR513791/
├── 02_reads_preprocessing/
│   ├── gut_adult/
│   │   └── <accession>/
│   │       ├── cleaned/
│   │       │   ├── <accession>_1_clean.fq.gz
│   │       │   ├── <accession>_2_clean.fq.gz
│   │       │   └── <accession>.host.sorted.bam
│   │       ├── <accession>_1.trimmed.fastq.gz
│   │       ├── <accession>_2.trimmed.fastq.gz
│   │       ├── <accession>_fastp_report.html
│   │       ├── <accession>_fastp_report.json
│   │       ├── <accession>.bowtie2.log
│   │       ├── <accession>.host.bam
│   │       ├── <accession>.host.bam.bai
│   │       ├── <accession>.flagstat.txt
│   │       ├── <accession>.idxstats.txt
│   │       └── <accession>.stats.txt
│   ├── gut_infant/
│   │   └── ...
│   └── vaginal/
│       └── ...
├── 03_metaphlan_abd/
│   ├── gut_adult/<accession>/<accession>_metaphlan.txt
│   ├── gut_infant/...
│   ├── vaginal/...
│   └── merged_metaphlan_abd_table.txt
├── 04_assembly_megahit/
│   └── <bodysite>/<accession>/final.contigs.fa
├── 05_binning_metabat2/
│   ├── all_bins/                  ← all bins from all samples
│   └── <bodysite>/<accession>/
│       ├── bins/
│       ├── bowtie2_index/
│       ├── <accession>.bam
│       └── <accession>_metabat.depth
├── 06_quality_checkm2/
│   ├── quality_report.tsv
│   ├── diamond_output/
│   └── protein_files/
├── 07_all_hq_mags/
│   └── *.fa                       ← only HQ bins
└── 08_taxa_gtdbtk/
    ├── classify/gtdbtk.bac120.summary.tsv
    ├── align/
    └── identify/
```

---

## Tips and common pitfalls

- **Re-running tools:** MEGAHIT, GTDB-Tk and CheckM2 refuse to overwrite existing output directories. Delete the directory (or pass `--force` where supported) before a rerun.
- **SLURM resource requests:** in particular, GTDB-Tk needs a lot of memory (≥140 GB for R232 with `--place_species`), and MetaBAT2 benefits from many threads. Each step above includes recommended values.
- **Database versions matter:** MetaPhlAn, CheckM2 and GTDB-Tk each ship with a specific reference release. Using a mismatched release usually fails loudly, but silent mistakes are possible — always stick to the paths given above.
- **Use the cleaned reads everywhere after step 5.** A common student mistake is to assemble or profile using the raw or trimmed reads instead of the host-depleted ones. After step 5, the files you should be using are always the `*_clean.fq.gz` files inside the `cleaned/` subfolder.
- **Check your outputs at every step.** Before moving on, confirm the expected files exist and have a reasonable size (`ls -lh`). A 0-byte file usually means something went wrong silently.

---

## Using the reference scripts

The instructor provides a set of pre-written reference scripts that automate the entire workflow, including input validation, batch processing (all accessions at once), and error handling. These scripts implement the exact same core commands shown above, but wrapped in argument parsing and safety checks.

### Where to find them

The reference scripts are available in the course project files. They are numbered to match the workflow steps:

| Script                    | Step  | What it does                                       |
|---------------------------|-------|----------------------------------------------------|
| `01_slurm_download_sra.sh`| 1     | Download and extract one SRA accession              |
| `02_run_fastp.sh`          | 2     | Quality trimming with fastp (single or batch)       |
| `03_1_index_bowtie2.sh`   | 3.1   | Build a bowtie2 index from a FASTA                  |
| `03_2_map_host.sh`        | 3.2   | Map reads to host genome (single or batch)          |
| `04_get_bam_stats.sh`     | 4     | Compute BAM statistics (single or batch)            |
| `05_split_host_reads.sh`  | 5     | Split host/microbial reads (single or batch)        |
| `06_metaphlan_abd.sh`     | 6     | MetaPhlAn profiling (single or batch)               |
| `07_assembly_megahit.sh`  | 7     | MEGAHIT assembly (single or batch)                  |
| `08_binning_metabat2.sh`  | 8     | Full MetaBAT2 pipeline (single or batch)            |
| `09_quality_checkm2.sh`   | 9     | CheckM2 quality assessment                          |
| `10_filter_hq_mags.sh`    | 10    | Filter HQ MAGs from CheckM2 report                 |
| `11_taxa_gtdbtk_v2.sh`    | 11    | GTDB-Tk taxonomic classification                    |

### How to use them

**1. Copy the scripts to your own working directory.** Do not edit the originals:

```bash
cd /maps/projects/course_1/scratch/group3/group-project-group-3/week18-preprocessing
mkdir -p scripts
cp /path/to/reference/scripts/*.sh ./scripts/
```

**2. Edit the SLURM headers.** Open each script and update:

- `--output` and `--error`: replace the user path with your own logs directory
- `--mail-user`: put your own KU email

```bash
# For example, using sed to replace the user in all scripts at once:
sed -i 's|/maps/projects/course_1/people/fvb335/logs|/maps/projects/course_1/people/<KU_USER>/logs|g' ./scripts/*.sh
sed -i 's|jonas.kasmanas@bio.ku.dk|<your.name>@bio.ku.dk|g' ./scripts/*.sh
```

**3. Submit with the appropriate flags.** Each script accepts command-line flags. Here is how to run each one for a single accession (using SRR513791 / vaginal as the example):

**Step 1 — Download SRA:**

```bash
sbatch ./scripts/01_slurm_download_sra.sh \
    -a SRR513791 \
    -o ./01_raw_reads/vaginal
```

**Step 2 — fastp (single accession):**

```bash
sbatch ./scripts/02_run_fastp.sh \
    -a SRR513791 \
    -b vaginal \
    -r ./01_raw_reads \
    -p ./02_reads_preprocessing
```

**Step 2 — fastp (batch — all accessions in one bodysite):**

```bash
sbatch ./scripts/02_run_fastp.sh \
    -A \
    -b vaginal \
    -r ./01_raw_reads \
    -p ./02_reads_preprocessing
```

**Step 3.2 — Map to host (single accession):**

```bash
sbatch ./scripts/03_2_map_host.sh \
    -a SRR513791 \
    -b vaginal \
    -i /maps/projects/course_1/data/human_genome_db \
    -p ./02_reads_preprocessing
```

**Step 3.2 — Map to host (batch):**

```bash
sbatch ./scripts/03_2_map_host.sh \
    -A \
    -b vaginal \
    -i /maps/projects/course_1/data/human_genome_db \
    -p ./02_reads_preprocessing
```

**Step 4 — BAM stats (single accession):**

```bash
sbatch ./scripts/04_get_bam_stats.sh \
    -a SRR513791 \
    -b vaginal \
    -p ./02_reads_preprocessing
```

**Step 4 — BAM stats (batch):**

```bash
sbatch ./scripts/04_get_bam_stats.sh \
    -A \
    -b vaginal \
    -p ./02_reads_preprocessing
```

**Step 5 — Split reads (single accession):**

```bash
sbatch ./scripts/05_split_host_reads.sh \
    -a SRR513791 \
    -b vaginal \
    -p ./02_reads_preprocessing
```

**Step 5 — Split reads (batch):**

```bash
sbatch ./scripts/05_split_host_reads.sh \
    -A \
    -b vaginal \
    -p ./02_reads_preprocessing
```

**Step 6 — MetaPhlAn (single accession):**

```bash
sbatch ./scripts/06_metaphlan_abd.sh \
    -1 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_1_clean.fq.gz \
    -2 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_2_clean.fq.gz \
    -a SRR513791 \
    -o ./03_metaphlan_abd/vaginal/SRR513791
```

**Step 6 — MetaPhlAn (batch):**

```bash
sbatch ./scripts/06_metaphlan_abd.sh \
    -p ./02_reads_preprocessing \
    -b vaginal \
    -o ./03_metaphlan_abd
```

**Step 7 — MEGAHIT assembly (single accession):**

```bash
sbatch ./scripts/07_assembly_megahit.sh \
    -1 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_1_clean.fq.gz \
    -2 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_2_clean.fq.gz \
    -o ./04_assembly_megahit/vaginal/SRR513791
```

**Step 7 — MEGAHIT assembly (batch):**

```bash
sbatch ./scripts/07_assembly_megahit.sh \
    -p ./02_reads_preprocessing \
    -b vaginal \
    -o ./04_assembly_megahit
```

**Step 8 — MetaBAT2 binning (single accession):**

```bash
sbatch ./scripts/08_binning_metabat2.sh \
    -f ./04_assembly_megahit/vaginal/SRR513791/final.contigs.fa \
    -1 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_1_clean.fq.gz \
    -2 ./02_reads_preprocessing/vaginal/SRR513791/cleaned/SRR513791_2_clean.fq.gz \
    -n SRR513791 \
    -o ./05_binning_metabat2/vaginal/SRR513791
```

**Step 8 — MetaBAT2 binning (batch):**

```bash
sbatch ./scripts/08_binning_metabat2.sh \
    -p ./02_reads_preprocessing \
    -a ./04_assembly_megahit \
    -b vaginal \
    -o ./05_binning_metabat2
```

**Step 9 — CheckM2 (run once on all bins):**

```bash
sbatch ./scripts/09_quality_checkm2.sh \
    -i ./05_binning_metabat2/all_bins \
    -o ./06_quality_checkm2
```

**Step 10 — Filter HQ MAGs:**

```bash
# This script runs fast — you can run it directly without sbatch
bash ./scripts/10_filter_hq_mags.sh \
    -c ./06_quality_checkm2/quality_report.tsv \
    -b ./05_binning_metabat2/all_bins \
    -o ./07_all_hq_mags
```

**Step 11 — GTDB-Tk:**

```bash
sbatch ./scripts/11_taxa_gtdbtk_v2.sh \
    -i ./07_all_hq_mags \
    -o ./08_taxa_gtdbtk
```

# List of Files to push to the GitHub Repo

```
02_reads_preprocessing/<body_site>/<sample_accession>/<sample_accession>_fastp_report.html
02_reads_preprocessing/<body_site>/<sample_accession>/cleaned/<sample_accession>.hostreads
02_reads_preprocessing/<body_site>/<sample_accession>/cleaned/<sample_accession>.metareads
03_metaphlan_abd/merged_metaphlan_abd_table.txt
04_assembly_megahit/assembly_general_stats.txt
05_binning_metabat2/<body_site>/<sample_accession>/<sample_accession>.tsv
06_quality_checkm2/quality_report.tsv
scripts/*
```


### Key differences between the reference scripts and the core commands

The reference scripts add several features on top of the core commands shown in the main tutorial:

- **Argument parsing** with named flags (`-a`, `-b`, `-p`, etc.) instead of hardcoded paths.
- **Batch mode** (`-A` flag in steps 2–5, or `-p`/`-b` flags in steps 6–8) to process all accessions in a bodysite with a single `sbatch` command. In batch mode, the scripts warn and skip failed samples rather than aborting the entire run.
- **Input validation** — every script checks that required files and directories exist before running, and gives informative error messages if something is missing.
- **Resumability** — several scripts skip steps if outputs already exist (e.g. the bowtie2 index in step 8), so re-submitting a partially completed job is safe.
- **SLURM integration** — each script includes a pre-tuned SLURM header with appropriate CPU, memory, and time requests for that step.
