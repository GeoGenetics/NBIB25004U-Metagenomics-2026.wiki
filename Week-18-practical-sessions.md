## Objectives

From raw sequencing reads on SRA to taxonomically classified, high-quality Metagenome-Assembled Genomes (MAGs).

In this practical, you will go from paired-end shotgun metagenomic samples to taxonomically classified MAGs. The workflow has four conceptual phases:

1. **Data acquisition & QC** (steps 1–2): download raw reads from SRA and trim them with [fastp](https://github.com/OpenGene/fastp).
2. **Host decontamination** (steps 3–5): map reads to the host genome, inspect the mapping, and split the library into host-derived reads and microbial reads.
3. **Community profiling & assembly** (steps 6–7): profile the microbial community with [MetaPhlAn](https://github.com/biobakery/MetaPhlAn) and assemble the microbial reads into contigs with [MEGAHIT](https://github.com/voutcn/megahit).
4. **MAG recovery & characterisation** (steps 8–11): bin contigs into draft genomes with [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/src/master/), assess bin quality with [CheckM2](https://github.com/chklovski/CheckM2), filter to high-quality MAGs, and assign taxonomy with [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk).

Every step reuses the outputs of the previous step, so it helps to settle on a consistent directory structure from the start.

## Example workflow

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

## Step 0 — Connect to the Mjolnir server
 
All of the work in this practical runs on **Mjolnir**, KU's HPC cluster. Your laptop is only a terminal — nothing heavy runs locally. To connect to Mjolnir, you first need to be on the KU network (physically or via VPN) before you can reach it.
 
**Connect to the KU IT VPN.** Open the Cisco Secure Client (or the VPN client your faculty uses), connect to the KU IT VPN endpoint. Make sure to approve the **two-factor authentication (2FA)** prompt on your phone when it pops up — the connection will not complete until you do.
 
**SSH into Mjolnir.** Once the VPN indicator shows "connected", open a terminal (Terminal on macOS/Linux. For Windows users, you should have the WSL) and run:
 
```bash
ssh <KU_USER>@mjolnirgate.unicph.domain
```
 
Replace `<KU_USER>` with your KU username. You will be prompted for your KU password. The first time you connect, SSH will ask you to accept the server's fingerprint — type `yes`.
 
**Verify you are in.** After a successful login you should see a welcome banner and a shell prompt on the server. Your prompt should now show the Mjolnir hostname rather than your laptop's.
 
![Screenshot support figure: successful SSH login on Mjolnir](support_figures/mjolnir_screenshot.png)

 
From this shell, every subsequent command in this handout runs **on Mjolnir, not on your laptop**. If you ever lose your connection (VPN drops, laptop sleeps, etc.), simply redo steps 0.1 and 0.2.
 
---
 
## Step 0.1 — Prepare and submit a SLURM job
 
Mjolnir is a shared cluster, so you do not just, for instance, run [`fastp`](https://github.com/OpenGene/fastp) or [`megahit`](https://github.com/voutcn/megahit) directly in your login shell — that would hog the login node that everyone else is using. Instead, you **submit a job** to SLURM, which queues it and assigns it to a compute node with the CPUs, memory, and time you requested.
 
### The SLURM header
 
Every script in this project starts with a block of `#SBATCH` lines. SLURM reads these as it loads the script and uses them to reserve resources. Here is the header pattern used throughout the project, annotated:
 
```bash
#!/bin/bash
#SBATCH --job-name=fastpQC                                       # name shown in squeue. It can be anything.
#SBATCH --output=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.out   # stdout log. Make sure to create your logs folder
#SBATCH --error=/maps/projects/course_1/people/<KU_USER>/logs/%x_%j.err    # stderr log
#SBATCH --ntasks=1                                               # one task (one process group)
#SBATCH --cpus-per-task=10                                       # CPUs available to that task
#SBATCH --mem-per-cpu=10G                                        # RAM per CPU (total = cpus * mem-per-cpu)
#SBATCH --time=03:00:00                                          # HH:MM:SS wall-clock limit
#SBATCH --mail-type=end                                          # email me when it finishes
#SBATCH --mail-type=fail                                         # email me if it fails
#SBATCH --mail-user=<your.name>@bio.ku.dk                        # your KU email
#SBATCH --reservation=NBIB25004U                                 # class reservation. Specific for this course. Bent reserved a node for us.
#SBATCH --account=teaching                                       # class billing account
```
 
A few things to configure **before you submit any job**:
 
- `--output` / `--error`: replace `<KU_USER>` with your KU username and make sure the `logs/` directory exists (`mkdir -p ~/logs`). The `%x` is expanded to the job name and `%j` to the job ID, so each run gets a unique filename.
- `--mail-user`: put your own KU email here, otherwise job notifications go nowhere useful.
- `--cpus-per-task`, `--mem-per-cpu`, `--time`: scale these to the step. Here some experience is required. Of course, in this class, we will have some recommendations.
- `--reservation` and `--account`: leave these as given — they tell SLURM the job should run against the class's allocation.
### Submitting the job
 
Once the header is set, submit the script (The one you will create) with `sbatch`:
 
```bash
sbatch 02_run_fastp.sh -a ${ACCESSION} -b ${BODYSITE}
```
 
SLURM responds with something like:
 
```
Submitted batch job 1234567
```
 
That number is the **job ID** and you will use it to track the job.
 
### Monitoring the job
 
Use `squeue` to see what your jobs are doing:
 
```bash
squeue -u <KU_USER>
```
  
While the job runs — and after it finishes — the two log files grow in real time. `tail` lets you watch them live:
 
```bash
# Watch standard output (program messages, progress, etc.)
tail ~/logs/fastpQC_1234567.out
 
# Watch standard error (warnings and errors)
tail ~/logs/fastpQC_1234567.err
```
 
If you need to cancel a job, use `scancel <JOBID>`.
 
> **Rule of thumb:** every time you submit something, check `squeue -u <KU_USER>` to confirm it's queued, then `tail` the `.out` file to confirm it started doing what you expected. If the `.err` file fills up immediately, something is wrong — read it before resubmitting.

---

## Example samples

We will work with the following samples:
gut_adult:
ERR2641635  ERR2641677  ERR2641733

gut_infant:
SRR8692206  SRR8692207  SRR8692213

vaginal:
SRR059458  SRR059459  SRR513791

## Step 1 — Download and extract reads from SRA

[`sra-tools`](https://github.com/ncbi/sra-tools/wiki/01.-Downloading-SRA-Toolkit) splits the job into three commands: **prefetch** pulls the compressed `.sra` archive from NCBI, **vdb-validate** checks its integrity (you do not want to spend the afternoon debugging a corrupted download), and **fasterq-dump** extracts the actual reads into `_1.fastq` / `_2.fastq`, for instance. The `--max-size 1t` flag on prefetch lifts the default size cap so that large metagenomes are not rejected, and `-e` controls how many threads fasterq-dump uses for extraction.

```bash
module load sratoolkit

# 1. Download the .sra archive
prefetch ${ACCESSION} --max-size 1t -p -O ${RAW_DIR}/${BODYSITE}

# 2. Validate the download
vdb-validate ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}.sra > "${VALIDATION_LOG}" 2>&1

# 3. Extract to paired-end FASTQ
fasterq-dump ${RAW_DIR}/${BODYSITE}/${ACCESSION}/${ACCESSION}.sra \
    -e ${THREADS} \
    -O ${RAW_DIR}/${BODYSITE}/${ACCESSION} \
    -p
```

**Outputs:** `${ACCESSION}_1.fastq` and `${ACCESSION}_2.fastq` inside the accession directory.

---

## Step 2 — Quality trimming with [fastp](https://github.com/OpenGene/fastp)

[fastp](https://github.com/OpenGene/fastp) performs adapter trimming, quality filtering, and basic read sanitisation in a single pass, and produces an HTML/JSON report that you should skim before moving on. The flags used follow the class's standard preset: `--trim_poly_g` and `--trim_poly_x` remove artefactual poly-G (Illumina sequencing bias) and poly-X tails; `--low_complexity_filter` drops low-complexity reads; `--n_base_limit 5` discards reads with more than 5 N bases; `--qualified_quality_phred 20` requires Phred ≥ 20 for a base to count as "qualified"; and `--length_required 60` drops reads shorter than 60 bp after trimming.

```bash
module load fastp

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

**Outputs:** trimmed gzipped FASTQs and an HTML report. Open the HTML and check: duplication rate, quality curves, and how many reads survived filtering.

> **Tip — Copy the fastp report to your laptop.** The HTML report is meant to be opened in a browser, which you cannot do on Mjolnir. From a terminal **on your own computer** (not inside the Mjolnir SSH session — open a new local terminal, or type `exit` to come back to your laptop first), pull the report down with `rsync`:
>
> ```bash
> # Run this on your LOCAL machine
> rsync -avhP \
>     <KU_USER>@mjolnirgate.unicph.domain:/maps/projects/course_1/people/<KU_USER>/preprocessing/<BODYSITE>/<ACCESSION>/<ACCESSION>_fastp_report.html \
>     ~/Downloads/
> ```
>
> Replace `<KU_USER>`, `<BODYSITE>` and `<ACCESSION>` with your values, then double-click the file in `~/Downloads/` to open it in your browser. `-a` preserves permissions/timestamps, `-v` is verbose, `-h` prints human-readable sizes, and `-P` shows a progress bar and resumes partial transfers.).

---

## Step 3.1 — Build a bowtie2 index of the host genome

Before we can map reads against the host, bowtie2 needs a pre-indexed version of the host FASTA. This step is done **once per host** — you do not repeat it per sample.

```bash
module load bowtie2/2.4.2

mkdir -p ${HOST_INDEX_DIR}
bowtie2-build ${HOST_FASTA} ${HOST_INDEX_DIR}/host --threads ${THREADS}
```

**Outputs:** `host.1.bt2`, `host.2.bt2`, …, `host.rev.2.bt2` inside `${HOST_INDEX_DIR}`. The basename `${HOST_INDEX_DIR}/host` is what you pass to `bowtie2 -x` in the next step.

---

## Step 3.2 — Map trimmed reads to the host genome

We align the quality-controled reads to the host and stream the result directly into samtools to convert SAM → BAM → sorted BAM, avoiding a large intermediate SAM file on disk. The bowtie2 alignment summary (how many reads mapped, concordantly/discordantly, etc.) is captured with `2> ${bt2_log}`. `-p` sets bowtie2 threads; `-@` sets samtools threads.

```bash
module load bowtie2/2.4.2 samtools/1.21

bowtie2 -x ${HOST_INDEX_DIR}/host \
        -1 ${SAMPLE_PREP}/${ACCESSION}_1.trimmed.fastq.gz \
        -2 ${SAMPLE_PREP}/${ACCESSION}_2.trimmed.fastq.gz \
        -p ${THREADS} \
        2> ${SAMPLE_PREP}/${ACCESSION}.bowtie2.log \
    | samtools view -bS -@ ${THREADS} - \
    | samtools sort  -@ ${THREADS} -o ${SAMPLE_PREP}/${ACCESSION}.host.bam -
```

**Outputs:** `${ACCESSION}.host.bam` (coordinate-sorted) and `${ACCESSION}.bowtie2.log` (alignment summary).

---

## Step 4 — BAM statistics

Four quick samtools commands give you a feel for the mapping result. `index` builds a `.bai` so random-access tools (and `idxstats`) work; `flagstat` is a human-readable summary of mapped/unmapped/paired counts; `idxstats` reports reads per reference sequence (useful when the host has many chromosomes); `stats` is the most detailed report — insert size distribution, GC content, error rate.

```bash
module load samtools/1.21

BAM=${SAMPLE_PREP}/${ACCESSION}.host.bam

samtools index    -@ ${THREADS} ${BAM}
samtools flagstat -@ ${THREADS} ${BAM} > ${SAMPLE_PREP}/${ACCESSION}.flagstat.txt
samtools idxstats -@ ${THREADS} ${BAM} > ${SAMPLE_PREP}/${ACCESSION}.idxstats.txt
samtools stats    -@ ${THREADS} ${BAM} > ${SAMPLE_PREP}/${ACCESSION}.stats.txt
```

**Outputs:** four text reports beside the BAM. Check `flagstat` first — the fraction mapped tells you roughly how much host contamination the sample carries.

---

## Step 5 — Split the BAM into microbial reads and host reads

The host BAM contains both host and microbial reads; we now separate them. SAM flag bit `12` encodes "read unmapped AND mate unmapped". `-f 12` keeps pairs where both mates failed to map to the host (these are our microbial reads); `-F 12` keeps pairs where at least one mate mapped (these are the host reads). The microbial BAM is **name-sorted** before extraction because `samtools fastq` requires reads to be adjacent to their mates to pair them correctly. The host side is coordinate-sorted instead, since that is what downstream tools usually expect.

```bash
module load samtools/1.21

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

**Outputs:** cleaned microbial FASTQs (`*_1_clean.fq.gz` / `*_2_clean.fq.gz`) and a host-only sorted BAM, all inside `${CLEAN_DIR}`. Everything downstream uses the cleaned FASTQs.

---

## Step 6 — Taxonomic profiling with [MetaPhlAn](https://github.com/biobakery/MetaPhlAn)

[MetaPhlAn](https://github.com/biobakery/MetaPhlAn) profiles the community by mapping reads to a database of clade-specific marker genes — it gives you a fast "who is there" answer without assembly. `--bowtie2db` and `--index` point to the pre-downloaded marker-gene database and the specific release you want to use; the two input FASTQs are passed as a single comma-separated string; `--input_type fastq` tells [MetaPhlAn](https://github.com/biobakery/MetaPhlAn) the inputs are raw reads (rather than an existing bowtie2 mapping); `--bowtie2out` stores the intermediate mapping so you can re-run profiling without redoing the alignment.

```bash
module load metaphlan/4.1.1 bowtie2

METAPHLAN_OUT=./metaphlan/${BODYSITE}/${ACCESSION}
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

**Outputs:** a tab-separated profile (`*_metaphlan.txt`) with relative abundances per taxonomic rank.

> **Tip — Copy the MetaPhlAn profile to your laptop.** You will want to inspect the profile (and later merge profiles across samples) in a spreadsheet or Python/R session on your own machine. From a terminal **on your local computer** (not the Mjolnir SSH session), pull the file down with `rsync`:
>
> ```bash
> # Run this on your LOCAL machine
> rsync -avhP \
>     <KU_USER>@mjolnirgate.unicph.domain:/maps/projects/course_1/people/<KU_USER>/metaphlan/<BODYSITE>/<ACCESSION>/<ACCESSION>_metaphlan.txt \
>     ~/Downloads/
> ```
>
> Replace `<KU_USER>`, `<BODYSITE>` and `<ACCESSION>` with your values. To grab every sample in one go, pull the whole tree (note the trailing slash — rsync treats "`dir/`" and "`dir`" differently):
>
> ```bash
> # Run this on your LOCAL machine
> rsync -avhP \
>     <KU_USER>@mjolnirgate.unicph.domain:/maps/projects/course_1/people/<KU_USER>/metaphlan/ \
>     ~/Downloads/metaphlan/
> ```

> **Tip — Merge per-sample profiles into a single abundance table.** [MetaPhlAn](https://github.com/biobakery/MetaPhlAn) ships with `merge_metaphlan_tables.py`, which stitches every `*_metaphlan.txt` into one wide table. Run it **on Mjolnir** once all samples have finished profiling, so you only transfer the merged table to your laptop afterwards:
>
> ```bash
> module load metaphlan/4.1.1  # provides merge_metaphlan_tables.py
>
> merge_metaphlan_tables.py \
>     ./metaphlan/*/*/*_metaphlan.txt \
>     > ./metaphlan/merged_metaphlan_abd_table.txt
> ```
>
> The two globs (`*/*/`) expand to `<bodysite>/<accession>/`, so the command picks up every sample across every bodysite. Inspect the merged table with `head -n 5 ./metaphlan/merged_metaphlan_abd_table.txt`, then pull it to your laptop with the same `rsync` pattern as above.

---

## Step 7 — Assembly with [MEGAHIT](https://github.com/voutcn/megahit)

[MEGAHIT](https://github.com/voutcn/megahit) is a fast de-Bruijn graph assembler built for metagenomes. We assemble only the cleaned microbial reads. `--min-contig-len 1500` discards short, fragmented contigs that would not be usable for binning anyway. Note that [MEGAHIT](https://github.com/voutcn/megahit) refuses to run if its output directory already exists — if you need to re-run, delete the directory first.

```bash
module load megahit  # or: export PATH=/opt/.../megahit-1.2.9/bin:$PATH

MEGAHIT_OUT=${ASSEMBLY_DIR}/${BODYSITE}/${ACCESSION}

megahit \
    -t ${THREADS} \
    --min-contig-len 1500 \
    -1 ${CLEAN_DIR}/${ACCESSION}_1_clean.fq.gz \
    -2 ${CLEAN_DIR}/${ACCESSION}_2_clean.fq.gz \
    -o ${MEGAHIT_OUT} \
    --verbose
```

**Outputs:** `final.contigs.fa` inside `${MEGAHIT_OUT}`. That file is the input for binning.

---

## Step 8 — Binning with [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/src/master/)

Binning groups contigs that likely belong to the same organism. MetaBAT, specifically, uses essentially two signals: **tetranucleotide composition** and **per-contig coverage depth**. Getting a good depth signal requires four sub-steps: index the assembly, map the cleaned reads back to it, compute per-contig coverage with `jgi_summarize_bam_contig_depths`, and finally run `metabat2`. [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/src/master/)'s `-m 1500` matches the minimum contig length we used at assembly, `-a` points to the depth file, and `--saveCls` stores the cluster assignments for later inspection.

```bash
module load bowtie2/2.4.2 samtools/1.21
# plus: export PATH=/opt/.../metabat2-2.17/bin:$PATH

ASM=${MEGAHIT_OUT}/final.contigs.fa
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

**Outputs:** one FASTA per bin (`${ACCESSION}_bin.1.fa`, `${ACCESSION}_bin.2.fa`, …) inside `${SAMPLE_BIN}/bins/`.

---

## Step 9 — Bin quality with [CheckM2](https://github.com/chklovski/CheckM2)

[CheckM2](https://github.com/chklovski/CheckM2) estimates the **completeness** and **contamination** of each bin by searching for a machine-learning-curated set of marker genes. It is fast and genome-resolved — much quicker than the older marker-gene approaches. `-x fa` tells it the file extension of your bins; `--database_path` points to the pre-built DIAMOND database of marker proteins.

```bash
# export PATH=/opt/.../checkm2-1.0.2/bin:$PATH

CHECKM2_OUT=${CHECKM2_DIR}/${BODYSITE}/${ACCESSION}

checkm2 predict \
    --threads           ${THREADS} \
    --input             ${SAMPLE_BIN}/bins \
    --output-directory  ${CHECKM2_OUT} \
    --database_path     ${CHECKM2_DB} \
    -x fa
```

**Outputs:** `quality_report.tsv` inside `${CHECKM2_OUT}`. The key columns are `Name`, `Completeness`, `Contamination`.

---

## Step 10 — Filter to high-quality MAGs

We use a simple scoring rule to decide which bins are worth carrying forward:

> **Keep a bin when `Completeness − 5 × Contamination ≥ 50`.**

This penalises contamination five-fold, so a bin that is 90% complete but 10% contaminated (score = 40) is rejected, while a bin that is 70% complete and 2% contaminated (score = 60) is kept. The awk one-liner pulls bin names that pass the threshold from the [CheckM2](https://github.com/chklovski/CheckM2) report, and we then copy the matching FASTAs into a single folder ready for [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk).

```bash
mkdir -p ${HQ_MAGS_DIR}

# Pull HQ bin names (column 1 = Name, 2 = Completeness, 3 = Contamination)
awk -F'\t' 'NR>1 && ($2 - 5*$3) >= 50 { print $1 }' \
    ${CHECKM2_OUT}/quality_report.tsv \
    > ${HQ_MAGS_DIR}/${ACCESSION}_hq_bins.txt

# Copy the corresponding FASTAs into the HQ folder
while read -r name; do
    cp ${SAMPLE_BIN}/bins/${name}.fa ${HQ_MAGS_DIR}/
done < ${HQ_MAGS_DIR}/${ACCESSION}_hq_bins.txt
```

**Outputs:** a single folder `${HQ_MAGS_DIR}` containing only the bins that passed the quality filter.

---

## Step 11 — Taxonomic classification with [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk)

[GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) assigns a standardised GTDB taxonomy to each MAG using a combination of marker-gene placement and whole-genome ANI (Average Nucleotide Identity) against the GTDB reference database. `classify_wf` runs the full pipeline (identify → align → classify) end to end. `--place_species` additionally performs pplacer tree placement on top of the default ANI screen — it is slower but more accurate at the species level. `GTDBTK_DATA_PATH` **must** point to the reference data release matching your [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) version (R232 for 2.7).

```bash
# export PATH=/opt/.../gtdbtk-2.7.0/bin:$PATH

export GTDBTK_DATA_PATH=${GTDBTK_DB}

gtdbtk classify_wf \
    --genome_dir ${HQ_MAGS_DIR} \
    --out_dir    ${GTDBTK_DIR} \
    --cpus       ${THREADS} \
    --extension  fa \
    --place_species
```

> **Memory warning:** [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) R232 needs ≥ 140 GB RAM for the pplacer step. On a SLURM cluster, request accordingly (e.g. `--cpus-per-task=30 --mem-per-cpu=6G`).

**Outputs:** `gtdbtk.bac120.summary.tsv` (bacterial MAGs) and/or `gtdbtk.ar53.summary.tsv` (archaeal MAGs) inside `${GTDBTK_DIR}`. The `classification` column gives the full GTDB taxonomy string for each MAG.

---

## End-to-end summary

After running all eleven steps for a single accession, you should have:

| Output                                             | From step | What it is                                      |
|----------------------------------------------------|-----------|-------------------------------------------------|
| `${ACCESSION}_{1,2}.fastq`                         | 1         | Raw paired-end reads                            |
| `${ACCESSION}_{1,2}.trimmed.fastq.gz`              | 2         | Quality-trimmed reads + fastp report            |
| `${ACCESSION}.host.bam` + stats                    | 3–4       | Host-mapping BAM and mapping reports            |
| `${ACCESSION}_{1,2}_clean.fq.gz`                   | 5         | Host-depleted microbial reads                   |
| `${ACCESSION}_metaphlan.txt`                       | 6         | Relative-abundance taxonomic profile            |
| `final.contigs.fa`                                 | 7         | [MEGAHIT](https://github.com/voutcn/megahit) assembly                                |
| `${ACCESSION}_bin.*.fa`                            | 8         | [MetaBAT2](https://bitbucket.org/berkeleylab/metabat/src/master/) draft bins                             |
| `quality_report.tsv`                               | 9         | [CheckM2](https://github.com/chklovski/CheckM2) completeness / contamination per bin    |
| `${HQ_MAGS_DIR}/*.fa`                              | 10        | Filtered high-quality MAGs                      |
| `gtdbtk.bac120.summary.tsv`                        | 11        | GTDB taxonomy per MAG                           |


## Example results

For example results, go to ```/maps/projects/course_1/people/fvb335``` in mjolnir
