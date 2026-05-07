# 🧬 MAG Processing & Annotation Workflow

## 📌 Overview

In this practical you will taxonomically classify and functionally annotate MAGs. The workflow has four conceptual phases:

1. **Filter high-quality MAGs**
2. **MAG taxonomic classification with [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk)**  
3. **Protein annotation with [Bakta](https://github.com/oschwengers/bakta)** 
4. **Carbohydrate-active enzymes (CAZymes) annotation with [dbCAN](https://github.com/bcb-unl/run_dbcan)**
4. **Identify secondary metabolite biosynthesis gene clusters annotation with [antiSMASH](https://antismash.secondarymetabolites.org/#!/about)**
---

> 🧬 **In-class vs after-class**
> - **During the class** you will run the **annotation** pipeline (Bakta → dbCAN → summary) on **three shared reference genomes** at `/maps/projects/course_1/data/ref_genomes`. This keeps runtimes short and gives everyone identical, comparable results.
> - **After the class**, re-run the same pipeline on your own **HQ MAGs** (`07_1_hq_mags/`). Each script has a comment block at the top showing the exact `INPUT_DIR` / `OUT_DIR` lines to swap in — drop the `_ref` suffix in the output path and point the input at your MAGs.
> - **GTDB-Tk** is run on your own HQ MAGs from the start — that is the point of classification.

> ⚙️ **Directory layout used by the scripts**
> ```
> /maps/projects/course_1/data/
> └── ref_genomes/                       # 3 shared reference genomes (in-class input for Bakta)
>
> /maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/
> ├── 07_1_hq_mags/                      # HQ MAGs (.fa) — used by GTDB-Tk, and after class for Bakta+dbCAN
> ├── 08_gtdbtk/                         # GTDB-Tk output (HQ MAGs)
> ├── 09_annotation_bakta_ref/           # Bakta output — IN CLASS (reference genomes)
> ├── 09_annotation_bakta/               # Bakta output — AFTER CLASS (your HQ MAGs)
> ├── 10_annotation_cazymes_ref/         # dbCAN output — IN CLASS
> └── 10_annotation_cazymes/             # dbCAN output — AFTER CLASS
> ```


## 🧪 1. Extract High-Quality MAGs (Step-by-Step)

### 🔹 Step 1 — SLURM header + safety settings
```bash
#!/bin/bash
#SBATCH --job-name=extract_hq_mags
#SBATCH --output=/maps/projects/course_1/scratch/<group_#>/logs/extract_hq_mags_%x_%j.out   # stdout log
#SBATCH --error=/maps/projects/course_1/scratch/<group_#>/logs/extract_hq_mags_%x_%j.err    # stderr log
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00

set -euo pipefail
```

---

### 🔹 Step 2 — Define input/output paths (setting variables)
```bash
MAGS_DIR="/maps/projects/course_1/people/fvb335/07_all_hq_mags/"
CHECKM2_file="/maps/projects/course_1/people/fvb335/06_quality_checkm2/quality_report.tsv"
HQ_DIR="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/07_1_hq_mags/"
EXTENSION="fa"
```
> 💡 **Note on variables**
> We define input and output paths once at the beginning of the script.  
> These variables can then be reused throughout the script by referencing them with the `$` sign.  
> For example, the variable `MAGS_DIR` can later be accessed as `$MAGS_DIR`.

> ⚠️ **Notes on Input Data & Permissions**
> 📂 **Input data source**  
> The MAGs and CheckM2 results come from **Jonas’ output directory**.  
> This ensures everyone works with the **same input data**, giving consistent and comparable results across the class.

> 🔐 **File permissions**  
> The MAG files have permissions like:
> ```
> -rw-r--r--
> ```
> This is **sufficient for running GTDB-Tk**, since the tool only requires **read access** to the input files. Outputs will be written to your own directory.


### 🔹 Step 3 — Check inputs exist
Here we are using variables we set in Step 2
```bash
echo "Checking inputs..."
[[ -d "$MAGS_DIR" ]] || { echo "❌ Missing directory: $MAGS_DIR"; exit 1; }
[[ -f "$CHECKM2_file" ]] || { echo "❌ Missing file: $CHECKM2_file"; exit 1; }
echo "✅ Inputs look good"
```

---

### 🔹 Step 4 — Create output directory
```bash
mkdir -p "$HQ_DIR"
```

---

### 🔹 Step 5 — Print run summary
```bash
echo "=========================================="
echo "Starting HQ MAG extraction"
echo "Input dir:  $MAGS_DIR"
echo "Report:     $CHECKM2_file"
echo "Output dir: $HQ_DIR"
echo "Criteria:   Completeness > 90 % AND Contamination < 5 %"
echo "=========================================="
```

---

### 🔹 Step 6 — Initialise counter
```bash
count=0
```

---


### 🔹 Step 7 — Loop over selected MAGs
```bash
while read -r mag; do
    # Define input/output file paths
    src="${MAGS_DIR}/${mag}.${EXTENSION}"
    HQ_MAGS="${HQ_DIR}/${mag}.${EXTENSION}"

    echo "Processing: $mag"

    # Skip if there are already processed files
    if [[ -f "$HQ_MAGS" ]]; then
        echo "Skipping $mag (already exists)"
        continue
    fi
   
    # Copy MAG to HQ folder
    cp "$src" "$HQ_MAGS"
    ((++count))

# End loop
done < <(awk -F '\t' 'NR>1 && $2 > 90 && $3 < 5 {print $1}' "$CHECKM2_file")
```

---

### 🔹 Step 8 — Print summary
```bash
echo "=========================================="
echo "Finished."
echo "Total MAGs copied: $count"
echo "Output folder:     $HQ_DIR"
echo "=========================================="
```

---

## 🧬 2. GTDB-Tk Classification 

### 🔹 Step 1 — SLURM header + safety
```bash
#!/bin/bash
#SBATCH --job-name=gtdbtk
#SBATCH --output=/maps/projects/course_1/scratch/<group_#>/logs/gtdbtk_%j.out
#SBATCH --error=/maps/projects/course_1/scratch/<group_#>/logs/gtdbtk_%j.err
#SBATCH --cpus-per-task=30
#SBATCH --mem-per-cpu=6G         # GTDB-Tk R232 requires ≥140 GB RAM (30*6=180 GB)
#SBATCH --time=10:00:00

set -euo pipefail
```

---

### 🔹 Step 2 — Define paths
```bash
INPUT_DIR="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/07_1_hq_mags/"
OUT_DIR="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/08_gtdbtk/"
DB="/maps/projects/course_1/data/gtdb232/release232"
```
> 💡 **Note on variables**
> We define input and output paths once at the beginning of the script.  
> These variables can then be reused throughout the script by referencing them with the `$` sign.  
> For example, the variable `INPUT_DIR` can later be accessed as `$INPUT_DIR`.
---

### 🔹 Step 3 — Load GTDB-Tk environment
```bash
export PATH=/opt/shared_software/shared_envmodules/conda/gtdbtk-2.7.1/bin:$PATH
export GTDBTK_DATA_PATH="$DB"
```

---

### 🔹 Step 4 — Check GTDB-Tk installation
```bash
command -v gtdbtk >/dev/null 2>&1 || {
    echo "ERROR: 'gtdbtk' not found in PATH." >&2
    exit 1
}
gtdbtk --version  
```

---

### 🔹 Step 5 — Check inputs
```bash
[[ -d "$INPUT_DIR" ]] || { echo "❌ Missing input dir"; exit 1; }
[[ -d "$DB" ]] || { echo "❌ Missing GTDB database"; exit 1; }
```

---

### 🔹 Step 6 — Create output directory
```bash
mkdir -p "$OUT_DIR"
```

---

### 🔹 Step 7 — Print summary
```bash
echo "Running GTDB-Tk..."
echo "Input:  $INPUT_DIR"
echo "Output: $OUT_DIR"
```

---

### 🔹 Step 8 — Run classification
```bash
gtdbtk classify_wf \
    --genome_dir "$INPUT_DIR" \
    --out_dir "$OUT_DIR" \
    --cpus 30 \
    --extension fa \
    --place_species
echo "Done."
```

### 🔹 (Optional) Step 9 — Explore most abundant taxa among MAGs
Run after GTDB-tk is done
```
# Extracts column 2 from the GTDB-Tk summary file
cut -f2 /maps/projects/course_1/scratch/<group#>/<group-project-group-#>/08_gtdbtk/gtdbtk.bac120.summary.tsv | grep -oP 's__[^;]*' | sort | uniq -c | sort -rn | head 
cut -f2 /maps/projects/course_1/scratch/<group#>/<group-project-group-#>/08_gtdbtk/gtdbtk.bac120.summary.tsv | grep -oP 's__[^;]*' | sort | uniq -c | sort -rn 
```

| Command | Description |
|--------|------------|
| **cut -f2** | # Extract taxonomy column (column 2) from GTDB-Tk summary output |
| **grep -oP 's__[^;]*'** | Extract only species-level names (e.g. s__Escherichia_coli) |
| **sort** | Sort entries before counting |
| **uniq -c** | Count occurrences of each species |
| **sort -rn** | Sort by abundance (highest count first) |

> 🧠 Discussion: Does MAG recovery reflect the real community?

## 🧫 3. Protein Annotation with Bakta 

[Bakta](https://github.com/oschwengers/bakta) calls genes and assigns rich functional labels (CDS, rRNA, tRNA, ncRNA, CRISPR, …). It is the modern, GenBank-compliant replacement for Prokka and is what we use for everything downstream. We use the **light** Bakta database (`bakta_db_light`) to keep runtimes manageable.

> 🧬 **Input during class**
> The default `INPUT_DIR` points at the **three shared reference genomes** in `/maps/projects/course_1/data/ref_genomes`. After the class, swap it to your own HQ MAGs (see Step 2).

### 🔹 Step 1 — SLURM header + safety settings

```bash
#!/bin/bash
#SBATCH --job-name=bakta
#SBATCH --output=/maps/projects/course_1/scratch/<group_#>/logs/bakta_%x_%j.out
#SBATCH --error=/maps/projects/course_1/scratch/<group_#>/logs/bakta_%x_%j.err
#SBATCH --cpus-per-task=6
#SBATCH --mem-per-cpu=6G
#SBATCH --time=10:00:00
#SBATCH --reservation=NBIB25004U
#SBATCH --account=teaching

```

---

### 🔹 Step 2 — Define input/output paths (setting variables)

```bash
# In class: run on the three shared reference genomes.
# After class: swap to your HQ MAGs and drop the _ref suffix:
#   INPUT_DIR="/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/07_1_hq_mags/"
#   OUT_DIR="/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/09_annotation_bakta/"
INPUT_DIR="/maps/projects/course_1/data/ref_genomes"
OUT_DIR="/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/09_annotation_bakta_ref/"
DB="/maps/projects/course_1/data/bakta_db_light"
```

> 💡 **Why two output directories?**
> Keeping the in-class (`_ref`) and after-class outputs separate means you can keep both around for comparison, and re-running one will not overwrite the other.

---

### 🔹 Step 3 — Activate the Bakta environment

```bash
export PATH=/opt/shared_software/shared_envmodules/conda/bakta-1.11.3/bin:$PATH
```

---

### 🔹 Step 4 — Check inputs exist

```bash
bakta --version
command -v bakta >/dev/null 2>&1 || {
    echo "ERROR: 'bakta' not found in PATH." >&2
    exit 1
}

echo "Checking inputs..."
[[ -d "$INPUT_DIR" ]] || { echo "❌ Missing directory: $INPUT_DIR"; exit 1; }
[[ -d "$DB" ]]        || { echo "❌ Missing directory: $DB"; exit 1; }
echo "✅ Inputs look good"
```

---

### 🔹 Step 5 — Create output directory

```bash
mkdir -p "$OUT_DIR"
```

---

### 🔹 Step 6 — Collect input genomes

```bash
mapfile -t BINS < <(ls "$INPUT_DIR"/*.fa 2>/dev/null | sort)
[[ "${#BINS[@]}" -gt 0 ]] || { echo "❌ No .fa genome files found in $INPUT_DIR"; exit 1; }
```

> 💡 **What `mapfile` does**
> It reads the `ls` output line-by-line into an array called `BINS`. We then loop over `BINS` so each genome is annotated in turn.

---

### 🔹 Step 7 — Print run summary

```bash
echo "=========================================="
echo "Running Bakta..."
echo "Input:    $INPUT_DIR"
echo "Output:   $OUT_DIR"
echo "Database: $DB"
echo "Genomes:  ${#BINS[@]}"
echo "=========================================="
```

---

### 🔹 Step 8 — Loop over genomes and run Bakta

```bash
for bin in "${BINS[@]}"; do
    sample=$(basename "$bin" .fa)
    sample_out="$OUT_DIR/$sample"

    # Skip if already annotated
    if [[ -s "$sample_out/$sample.gff3" ]]; then
        echo "[$sample] Already annotated — skipping."
        continue
    fi

    mkdir -p "$sample_out"
    echo "[$sample] Annotating..."

    bakta \
        --threads 6 \
        --db "$DB" \
        --compliant \
        --verbose \
        --force \
        --prefix "$sample" \
        --output "$sample_out" \
        "$bin"

    echo "[$sample] Done"
done

echo "Done."
```
## 🦠 3.1 Beta-lactam look-up
 
Bakta's `.gff3` output is a plain-text annotation table. Once it's done, we can quickly query it for any gene family of interest — here, **β-lactamases** (genes that confer resistance to β-lactam antibiotics like penicillins and cephalosporins). We'll start with one genome to learn the syntax, then scan across all genomes at once.
 
> 🧬 **Run on a login node**
> These are quick `grep` queries — no SLURM needed. Run them from the directory that contains `09_annotation_bakta_ref/` (or use absolute paths).
 
### 🔹 Step 1 — Inspect a single genome's GFF3
 
```bash
cat 09_annotation_bakta_ref/Lactobacillus_crispatus/Lactobacillus_crispatus.gff3
```
 
> 💡 **What you're looking at**
> Each non-comment line describes one feature (CDS, tRNA, rRNA, …) with attributes like `ID=…;Name=…;gene=…;product=…` in the last column. Useful attributes for our look-up are `Name=` (curated short label) and `gene=` (gene symbol, e.g. `bla`).
 
---
 
### 🔹 Step 2 — Find β-lactamase entries in one genome
 
```bash
grep -i "Name=Beta-lactamase;" 09_annotation_bakta_ref/Lactobacillus_crispatus/Lactobacillus_crispatus.gff3
```
 
> 💡 **Why `-i`?**
> Case-insensitive match — Bakta sometimes capitalises differently (`Beta-lactamase` vs `beta-lactamase`). The trailing `;` anchors the match to the end of the `Name=` attribute so we don't catch substrings like `Name=Beta-lactamase-domain-protein`.
 
---
 
### 🔹 Step 3 — Count them
 
```bash
grep -i -c "Name=Beta-lactamase;" 09_annotation_bakta_ref/Lactobacillus_crispatus/Lactobacillus_crispatus.gff3
```
 
> 💡 **What `-c` does**
> `grep -c` prints the **count** of matching lines instead of the lines themselves. A `0` here means no β-lactamases were annotated in that genome.
 
---
 
### 🔹 Step 4 — Scan across all annotated genomes
 
```bash
grep -iE "Name=.*beta-lactamase|gene=bla;" 09_annotation_bakta_ref/*/*.gff3 \
    | grep -v -iE "domain|inhibitor|pepsy" \
    | cut -d: -f1 | sort | uniq -c
```

> 💡 **What each piece does**
> - `grep -iE "Name=.*beta-lactamase|gene=bla;"` — case-insensitive **extended regex** that matches either a `Name=` attribute containing `beta-lactamase` *or* a `gene=bla;` symbol.
> - `grep -v -iE "domain|inhibitor|pepsy"` — `-v` **excludes** noise hits: standalone β-lactamase domains in unrelated proteins, β-lactamase **inhibitor** proteins, and PepSY-domain proteins (which sometimes carry the same Pfam clan annotation but aren't true β-lactamases).
> - `cut -d: -f1` — when grep searches multiple files it prefixes each match with `path:line`; `cut -d: -f1` keeps only the file path.
> - `sort | uniq -c` — counts how many surviving hits came from each genome.

---

### 🔹 Step 5 — Plot Antimicrobial Resistance (AMR) gene counts
```bash
module load anaconda3/5.3.1
python scripts/12_1_bakta_AMR.py /maps/projects/course_1/scratch/<group#>/<group-project-group-#>/09_annotation_bakta_ref -o /maps/projects/course_1/scratch/<group#>/<group-project-group-#>/amr_plots
```
Full script: [12_1_bakta_AMR.py](https://github.com/GeoGenetics/NBIB25004U-Metagenomics-2026/blob/main/week19_reference_scripts/12_2_bakta_AMR.py)

---
## 🍬 4. CAZyme Annotation with dbCAN

[run_dbCAN](https://github.com/bcb-unl/run_dbcan) annotates carbohydrate-active enzymes by comparing predicted proteins against the [CAZy](http://www.cazy.org/) database (using HMMER, DIAMOND and dbCAN-sub). The relevant families for us are mostly **GHs** (glycoside hydrolases) and **PLs** (polysaccharide lyases) — these tell you what kinds of carbohydrates / polysaccharides each genome can break down. We feed dbCAN the **`<sample>.faa`** file produced by Bakta in step 3 with `--mode protein`.

> 🧬 **Input during class**
> The default `INPUT_DIR` points at the in-class Bakta output (`09_annotation_bakta_ref/`). After the class, change `_ref` → no suffix in both paths to run on your HQ MAGs.


### 🔹 Step 1 — SLURM header + safety settings

```bash
#!/bin/bash
#SBATCH --job-name=dbcan
#SBATCH --output=/maps/projects/course_1/scratch/<group_#>/logs/dbcan_%x_%j.out
#SBATCH --error=/maps/projects/course_1/scratch/<group_#>/logs/dbcan_%x_%j.err
#SBATCH --cpus-per-task=15
#SBATCH --mem-per-cpu=6G
#SBATCH --time=10:00:00
#SBATCH --reservation=NBIB25004U
#SBATCH --account=teaching

```

---

### 🔹 Step 2 — Define input/output paths (setting variables)

```bash
# In class: run on Bakta-annotated genomes from the three shared reference genomes.
# After class: swap to your HQ-MAG Bakta output and drop the _ref suffix:
#   INPUT_DIR="/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/09_annotation_bakta/"
#   OUT_DIR="/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/10_annotation_cazymes/"
INPUT_DIR="/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/09_annotation_bakta_ref/"
OUT_DIR="/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/10_annotation_cazymes_ref/"
DB="/maps/projects/course_1/data/dbcan_db"
```

---

### 🔹 Step 3 — Activate the dbCAN environment

```bash
export PATH=/opt/shared_software/shared_envmodules/conda/dbcan-5.2.8/bin:$PATH
```

---

### 🔹 Step 4 — Check inputs exist

```bash
run_dbcan version
command -v run_dbcan >/dev/null 2>&1 || {
    echo "ERROR: 'run_dbcan' not found in PATH." >&2
    exit 1
}

echo "Checking inputs..."
[[ -d "$INPUT_DIR" ]] || { echo "❌ Missing directory: $INPUT_DIR"; exit 1; }
[[ -d "$DB" ]]        || { echo "❌ Missing directory: $DB"; exit 1; }
echo "✅ Inputs look good"
```

---

### 🔹 Step 5 — Create output directory

```bash
mkdir -p "$OUT_DIR"
```

---

### 🔹 Step 6 — Enumerate genomes via .fna

```bash
mapfile -t bins < <(ls "$INPUT_DIR"/*/*.fna 2>/dev/null | sort)
[[ "${#bins[@]}" -gt 0 ]] || { echo "❌ No .fna files found in $INPUT_DIR"; exit 1; }
```

> 💡 **Why enumerate on `.fna`?**
> Bakta writes one folder per genome, with both `<sample>.faa` and `<sample>_hypotheticals.faa` inside. Listing `*.faa` would yield two paths per genome and run dbCAN twice. The `.fna` file is unique per genome — perfect as the loop anchor. We then look up the canonical `<sample>.faa` inside the loop body for the actual annotation.

---

### 🔹 Step 7 — Print run summary

```bash
echo "=========================================="
echo "Running dbCAN on Bakta-annotated genomes..."
echo "Input:    $INPUT_DIR"
echo "Output:   $OUT_DIR"
echo "Database: $DB"
echo "Genomes:  ${#bins[@]}"
echo "=========================================="
```

---

### 🔹 Step 8 — Loop over genomes and run dbCAN

```bash
for bin in "${bins[@]}"; do
    sample=$(basename "$bin" .fna)
    sample_out="$OUT_DIR/$sample"
    faa_file="$INPUT_DIR/$sample/$sample.faa"

    # Make sure the protein file actually exists
    if [[ ! -s "$faa_file" ]]; then
        echo "[$sample] No .faa file found at $faa_file — skipping."
        continue
    fi

    # Skip if already annotated (overview.tsv is the canonical dbCAN output)
    if [[ -s "$sample_out/overview.tsv" ]]; then
        echo "[$sample] Already annotated — skipping."
        continue
    fi

    mkdir -p "$sample_out"
    echo "[$sample] Running dbCAN on $faa_file"

    run_dbcan CAZyme_annotation \
        --input_raw_data "$faa_file" \
        --mode protein \
        --output_dir "$sample_out" \
        --db_dir "$DB" \
        --threads 15

    echo "[$sample] Done"
done

echo "Done."
```

> 💡 **Why `--mode protein`?**
> We're feeding dbCAN Bakta's already-predicted proteins (`<sample>.faa`), so no gene-prediction step is needed. This is faster than `--mode prok` and keeps the CAZyme calls consistent with Bakta's gene annotations elsewhere in the project.

> ⚠️ **`<sample>.faa` vs `<sample>_hypotheticals.faa`**
> The lookup `$INPUT_DIR/$sample/$sample.faa` deliberately points at the canonical `.faa` (all CDS proteins, including hypotheticals). `<sample>_hypotheticals.faa` is a *subset* — including it would inflate CAZyme counts. The loop anchor on `.fna` and the explicit `$sample.faa` lookup together guarantee one dbCAN run per genome, against the right file.

> 📂 **What you get** (per genome, in `10_annotation_cazymes_ref/<sample>/` in class)
> - `overview.tsv` — one row per protein with predicted CAZy family and substrate.
> - Tool-specific outputs from HMMER, DIAMOND and dbCAN-sub.

---

## 📊 4.1 CAZyme summaries

Once dbCAN is done, three companion scripts turn the per-genome `overview.tsv` files into report-ready tables and figures. They live alongside `13_annotate_cazyme.sh` and reuse its outputs:

| # | Script | Mode | Input | Output |
| --- | --- | --- | --- | --- |
| 1 | `13_2_cazyme_summary_ref.sh` | bash (login node) | `10_annotation_cazymes_ref/` (3 reference genomes, in class) | `cazyme_summary_ref.tsv` |
| 2 | `13_3_cazyme_plots.py` | python | any dbCAN output dir | `01_cazyme_class_counts.png`, `02_substrate_categories.png`, CSVs |
| 3 | `13_4_cazyme_summary_mags.sh` | sbatch | `10_annotation_cazymes/` (HQ MAGs, after class) + GTDB-Tk taxonomy | `cazyme_summary_mags.tsv` |

> ⚠️ **Why awk-based counting?**
> Both summary scripts use `count_family()` / `count_recommendations()` / `count_unique_substrates()` helpers built around `awk gsub`. The earlier `grep -oE 'GH[0-9]+' | wc -l` pattern aborts under `set -euo pipefail` when a genome has zero GH hits — `grep` returns exit 1, the pipe fails, the script dies mid-loop. `awk gsub` returns `0` cleanly when there are no matches, so the script always finishes.

### 🔹 Step 1 — In-class summary (3 reference genomes)

A small bash script that reads the 3 reference-genome dbCAN outputs, writes one combined TSV, and echoes it back to stdout for visibility.

Run from a login node (no SLURM needed):

```bash
bash 13_2_cazyme_summary_ref.sh
```
Full script: [13_2_cazyme_summary_ref.sh](https://github.com/GeoGenetics/NBIB25004U-Metagenomics-2026/blob/main/week19_reference_scripts/13_2_cazyme_summary_ref.sh)

> 📂 **Output**
> Writes `cazyme_summary_ref.tsv` next to the dbCAN reference-genome outputs and prints it to stdout. The TSV has five sections, each with a `## …` header — easy to import into pandas with `pd.read_csv(..., sep='\t', comment='#')` or to copy into a spreadsheet.

---

### 🔹 Step 2 — Plot CAZyme summaries

A Python script that reads any dbCAN output directory and produces:

- `01_cazyme_class_counts.png` — stacked-bar of GH + PL domain counts per sample
- `02_substrate_categories.png` — multi-panel figure: HMO GH families, plant substrates, glycogen / α-glucan families
- accompanying CSVs for each panel

Run on a login node (Python only — no SLURM needed):

```bash
module load anaconda3/5.3.1
python scripts/13_3_cazyme_plots.py /maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/10_annotation_cazymes_ref 
    -ocazyme_plots_ref
```
Full script: [week19_reference_scripts](https://github.com/GeoGenetics/NBIB25004U-Metagenomics-2026/tree/main/week19_reference_scripts)
> 🧬 **What the script counts**
> - **CAZyme classes** (GH, PL) — counted from the *Recommend Results* column (column 7).
> - **Family categories** — three curated lists baked into the script:
>   - **HMO GH families:** `GH112`, `GH136` (human-milk oligosaccharides — relevant for the gut_infant set).
>   - **Plant substrates:** `pectin`, `xylan`, `xyloglucan` — read from the *Substrate* column (column 8).
>   - **α-glucan / glycogen families:** `GH13_20`, `GH13_30`, `GH13_31`, `GH31_1`, `GH65` — relevant for *Lactobacillus* metabolism.
> Edit the `HMO_FAMILIES`, `PLANT_SUBSTRATES`, `ALPHA_GLUCAN_FAMILIES` lists at the top of the script if you want to track different families.

---

### 🔹 Step 3 — After-class summary (HQ MAGs, taxonomy-aware)

This is the **sbatch** version. It does everything Step 1 does, plus joins each MAG's CAZyme counts with its **GTDB-Tk taxonomy** and groups MAGs by **bodysite**. Output table columns:

| bodysite | genome | total | GH | PL | unique_substrates | taxonomy |

Submit with:

```bash
sbatch 13_4_cazyme_summary_mags.sh
```

Full script: [13_4_cazyme_summary_mags.sh](https://github.com/GeoGenetics/NBIB25004U-Metagenomics-2026/blob/main/week19_reference_scripts/13_4_cazyme_summary_mags.sh)

> 🧬 **Bodysite grouping**
> Our HQ MAGs come from **three bodysites** with three samples each:
> - `gut_adult` — `ERR2641635`, `ERR2641677`, `ERR2641733`
> - `gut_infant` — `SRR8692206`, `SRR8692207`, `SRR8692213`
> - `vaginal` — `SRR059458`, `SRR059459`, `SRR513791`
>
> The script ships with a small `get_bodysite()` lookup that maps each accession to its bodysite. Each MAG name is expected to **contain its source accession** (e.g. `ERR2641635_bin.3`) — that's the substring used to assign the bodysite. Edit the `case` block if you add or rename samples.
> 🧬 **Taxonomy lookup**
> Taxonomy is loaded from your own GTDB-Tk bac120 summary at `08_gtdbtk/gtdbtk.bac120.summary.tsv`. Match is by **exact MAG name** (column 1, `user_genome`). MAGs missing from the GTDB-Tk file get `taxonomy = n/a`.

> 📂 **Output**
> Writes `cazyme_summary_mags.tsv` next to your HQ-MAG dbCAN outputs. Eyeball it with `column -t -s $'\t' cazyme_summary_mags.tsv | less -S`, or open it in Excel / pandas. The SLURM `.out` log only carries status messages.

---

## 🔁 Re-running on your own HQ MAGs (after class)

For Bakta, dbCAN and the summary script, the only thing you need to change is the path block at the top:

| Script | In-class default | After-class change |
| --- | --- | --- |
| `12_annotate_bakta.sh` | `INPUT_DIR=…/data/ref_genomes` <br> `OUT_DIR=…/09_annotation_bakta_ref/` | `INPUT_DIR=…/07_1_hq_mags/` <br> `OUT_DIR=…/09_annotation_bakta/` |
| `13_annotate_dbcan.sh` | `INPUT_DIR=…/09_annotation_bakta_ref/` <br> `OUT_DIR=…/10_annotation_cazymes_ref/` | `INPUT_DIR=…/09_annotation_bakta/` <br> `OUT_DIR=…/10_annotation_cazymes/` |
| `13_2_cazyme_summary_ref.sh` | (in class only — reference genomes) | — |
| `13_4_cazyme_summary_mags.sh` | — | (after class only — HQ MAGs, no path edits needed) |

---


## 📤 Submission: push to GitHub

When the pipeline is done, push **the scripts you ran and the small summary tables** to your group's GitHub repository. We are **not** pushing raw Bakta / dbCAN output trees — they are large and reproducible from the scripts.

> 📦 **Files to push**
> - **All SLURM / bash / Python scripts** you used:
>   - `10_1_filter_hq_mags.sh`
>   - `11_taxa_gtdbtk.sh`
>   - `12_annotate_bakta.sh`
>   - `13_annotate_cazyme.sh`
>   - `13_2_cazyme_summary_ref.sh`
>   - `13_3_cazyme_plots.py`
>   - `13_4_cazyme_summary_mags.sh`
> - **GTDB-Tk taxonomy summary** (from `08_gtdbtk/`):
>   - `gtdbtk.bac120.summary.tsv` (and `gtdbtk.ar53.summary.tsv` if you have archaea)
> - **CAZyme summary for the three reference genomes** (in-class, from `10_annotation_cazymes_ref/`):
>   - `cazyme_summary_ref.tsv`
> - **CAZyme summary for your HQ MAGs** (after-class, from `10_annotation_cazymes/`):
>   - `cazyme_summary_mags.tsv`

> 🗂 **Suggested repo layout**
> ```
> <your-group-repo>/
> ├── scripts/
> │   ├── 10_1_filter_hq_mags.sh
> │   ├── 11_taxa_gtdbtk.sh
> │   ├── 12_annotate_bakta.sh
> │   ├── 13_annotate_cazyme.sh
> │   ├── 13_2_cazyme_summary_ref.sh
> │   ├── 13_3_cazyme_plots.py
> │   └── 13_4_cazyme_summary_mags.sh
> └── results/
>     ├── gtdbtk.bac120.summary.tsv
>     ├── cazyme_summary_ref.tsv      # in-class, reference genomes
>     └── cazyme_summary_mags.tsv     # after-class, HQ MAGs (with bodysite + taxonomy)
> ```

### 🔹 Step 1 — Clone your group's repo (once)

```bash
cd ~
git clone git@github.com:<your-org>/<your-group-repo>.git
cd <your-group-repo>
mkdir -p scripts results
```

---

### 🔹 Step 2 — Copy the files in

Replace `<group_#>` and `<group-project-group-#>` with your own values.

```bash
REPO=~/<your-group-repo>
SCRATCH=/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>

# Scripts
cp $SCRATCH/scripts/10_1_filter_hq_mags.sh        "$REPO/scripts/"
cp $SCRATCH/scripts/11_taxa_gtdbtk.sh             "$REPO/scripts/"
cp $SCRATCH/scripts/12_annotate_bakta.sh          "$REPO/scripts/"
cp $SCRATCH/scripts/13_annotate_cazyme.sh         "$REPO/scripts/"
cp $SCRATCH/scripts/13_2_cazyme_summary_ref.sh    "$REPO/scripts/"
cp $SCRATCH/scripts/13_3_cazyme_plots.py          "$REPO/scripts/"
cp $SCRATCH/scripts/13_4_cazyme_summary_mags.sh   "$REPO/scripts/"

# GTDB-Tk taxonomy
cp $SCRATCH/08_gtdbtk/gtdbtk.bac120.summary.tsv "$REPO/results/"

# CAZyme summary — in class (3 reference genomes)
cp $SCRATCH/10_annotation_cazymes_ref/cazyme_summary_ref.tsv  "$REPO/results/"

# CAZyme summary — after class (HQ MAGs)
cp $SCRATCH/10_annotation_cazymes/cazyme_summary_mags.tsv     "$REPO/results/"
```

---

### 🔹 Step 3 — Commit and push

```bash
cd "$REPO"
git add scripts/ results/
git status                         # sanity-check what you're about to commit
git commit -m "Week 20: annotation pipeline scripts + GTDB-Tk + CAZyme summaries"
git push
```

> ⚠️ **Don't push raw outputs**
> The `09_annotation_bakta*/` and `10_annotation_cazymes*/` folders contain hundreds of MB of HMMER / DIAMOND intermediate files. We only push the small `*.tsv` summaries. If you accidentally `git add` a big folder, run `git rm --cached -r <folder>` before committing.

> 💡 **Add a one-line README in `results/`**
> A short note saying which dataset each TSV came from saves a lot of confusion later. Example:
> ```
> gtdbtk.bac120.summary.tsv      — GTDB-Tk classification of our HQ MAGs (release 232)
> cazyme_summary_ref.tsv         — dbCAN summary, in-class, 3 reference genomes
> cazyme_summary_mags.tsv        — dbCAN summary, after-class, our HQ MAGs (with bodysite + taxonomy)
> ```

---
## 🧪 5. BGC Annotation with antiSMASH
 
**antiSMASH** (the antibiotics & Secondary Metabolite Analysis SHell) scans annotated genomes for **biosynthetic gene clusters (BGCs)** — contiguous stretches of DNA that code for the production of secondary metabolites such as antibiotics, siderophores, ribosomally-synthesised peptides (RiPPs), terpenes and bacteriocins. BGCs are the chemistry our gut and vaginal microbes use to compete, communicate and shape their host environment, so finding them in our reference genomes is a natural follow-up to Bakta and dbCAN.
 
We feed antiSMASH the per-genome `.gbff` produced by Bakta in step 3 with `--genefinding-tool none`, so antiSMASH inherits Bakta's gene calls instead of running Prodigal again. This keeps every gene ID consistent across the whole annotation pipeline.
 
> 🧬 **Input during class** The default `INPUT_DIR` points at the in-class Bakta output (`09_annotation_bakta_ref/`). After the class, drop the `_ref` suffix on both paths to run on your HQ MAGs.
 
---

### 🔹 Step 1 — SLURM header + safety settings
 
```bash
#!/bin/bash
#SBATCH --job-name=antiSMASH
#SBATCH --output=/maps/projects/course_1/scratch/<group_#>/logs/antiSMASH_%j.out
#SBATCH --error=/maps/projects/course_1/scratch/<group_#>/logs/antiSMASH_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=50G
#SBATCH --time=10:00:00
```
---

### 🔹 Step 2 — Load the antiSMASH environment
 
```bash
module purge
module load antismash/8.0.1
```

---

### 🔹 Step 3 — Pick the sample (per-genome variable)
 
```bash
##########################
###### first genome ######
##########################
sample1="Lactobacillus_crispatus"
```
 
> 💡 **What this variable does** `sample1` is just the genome's basename — the same string Bakta used for the per-genome folder and the `.gbff` filename. We define it once and reuse it on the next two lines, which means a typo only ever needs to be fixed in one place.

---

### 🔹 Step 4 — Define input/output paths
 
```bash
INPUT1="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/09_annotation_bakta_ref/${sample1}/${sample1}.gbff"
OUTDIR1="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/11_annotation_BGC_ref/${sample1}"
```
 
> 💡 **`${sample1}` substitution** Bash replaces `${sample1}` with `Lactobacillus_crispatus` everywhere it appears. So `INPUT1` resolves to `…/09_annotation_bakta_ref/Lactobacillus_crispatus/Lactobacillus_crispatus.gbff` — Bakta's per-genome GenBank file from step 3. `OUTDIR1` is the matching antiSMASH output folder.

---

### 🔹 Step 5 — Create the output directory
 
```bash
mkdir -p "${OUTDIR1}"
```
 
> 💡 **Why `-p`?** It creates parent folders as needed and stays silent if the directory already exists, so re-running the script doesn't error out on a "directory exists" message.
 
---

### 🔹 Step 6 — Print a status line
 
```bash
echo "Starting antiSMASH annotation for ${sample1}"
```
 
> 💡 **Why echo?** SLURM logs are long. A clear "Starting …" / "Done …" pair around each genome makes it trivial to skim the `.out` file later and see exactly where each genome started and finished.

---

### 🔹 Step 7 — Run antiSMASH
 
```bash
antismash --genefinding-tool none --cpus 8 --cb-knownclusters --cb-subclusters --asf --rre --tfbs --output-dir "${OUTDIR1}" "${INPUT1}"
```
 
| Flag | What it does |
| --- | --- |
| `--genefinding-tool none` | Trust Bakta's gene calls; don't re-run Prodigal. |
| `--cpus 8` | Match the SLURM CPU request. |
| `--cb-knownclusters` | Compare detected BGCs to the **MIBiG** database of characterised clusters. |
| `--cb-subclusters` | Add subcluster (precursor / tailoring module) comparisons. |
| `--asf` | Run the **active-site finder** for catalytic-domain predictions. |
| `--rre` | Detect **RiPP recognition elements** — relevant for peptide BGCs in lactobacilli. |
| `--tfbs` | Predict transcription-factor binding sites near each cluster. |
| `--output-dir` | Where antiSMASH writes its results. |
| Final positional | The Bakta `.gbff` to scan. |

---

### 🔹 Step 8 — Print a "done" banner
 
```bash
echo =========================================================================
echo "antiSMASH annotation completed for ${sample1}. Output in ${OUTDIR1}"
echo =========================================================================
```
 
> 💡 **Why the banner lines?** They are visual anchors in the log — a quick `grep ====` on the `.out` file gives you a one-line-per-genome summary of the run.

---

### 🔹 Step 9 — Repeat the block for each genome
 
The same six lines (`sample`, `INPUT`, `OUTDIR`, `mkdir`, status echo, `antismash`, done banner) are repeated for `sample2="Bifidobacterium_infantis"` and `sample3="Bacteroides_thetaiotaomicron"`. Only the suffix (`1`, `2`, `3`) changes — everything else is identical.
 
```bash
##########################
###### second genome #####
##########################

sample2="Bifidobacterium_infantis"
INPUT2="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/09_annotation_bakta_ref/${sample2}/${sample2}.gbff"
OUTDIR2="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/11_annotation_BGC_ref/${sample2}"
mkdir -p "${OUTDIR2}"
echo "Starting antiSMASH annotation for ${sample2}"

antismash --genefinding-tool none --cpus 8 --cb-knownclusters --cb-subclusters --asf --rre --tfbs --output-dir "${OUTDIR2}" "${INPUT2}"

echo =========================================================================
echo "antiSMASH annotation completed for ${sample2}. Output in ${OUTDIR2}"
echo =========================================================================


##########################
###### third genome ######
##########################

sample3="Bacteroides_thetaiotaomicron"
INPUT3="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/09_annotation_bakta_ref/${sample3}/${sample3}.gbff"
OUTDIR3="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/11_annotation_BGC_ref/${sample3}"
mkdir -p "${OUTDIR3}"
echo "Starting antiSMASH annotation for ${sample3}"

antismash --genefinding-tool none --cpus 8 --cb-knownclusters --cb-subclusters --asf --rre --tfbs --output-dir "${OUTDIR3}" "${INPUT3}"

echo =========================================================================
echo "antiSMASH annotation completed for ${sample3}. Output in ${OUTDIR3}"
echo =========================================================================
```
 
> 💡 **Why suffix the variable names?** Bash variables are global to the script. If we re-used `sample`, `INPUT` and `OUTDIR` for every block, the third block would simply overwrite the values from the first two — fine here (each `antismash` call runs immediately) but easy to break later if anyone reorders or parallelises the blocks. The numeric suffix keeps each genome's variables distinct and makes the log easy to read.

---
### ⚖️ Explicit blocks vs a `for` loop
 
The script as written is **deliberately verbose** — three near-identical blocks, one per genome. The same job could be expressed in ~10 lines with a `for` loop:
 
```bash
for sample in Lactobacillus_crispatus Bifidobacterium_infantis Bacteroides_thetaiotaomicron; do
    INPUT="/maps/projects/course_/scratch/<group#>/<group-project-group-#>/09_annotation_bakta_ref/${sample}/${sample}.gbff"
    OUTDIR="/maps/projects/course_1/scratch/<group#>/<group-project-group-#>/11_annotation_BGC_ref/${sample}"
    mkdir -p "${OUTDIR}"
    echo "Starting antiSMASH annotation for ${sample}"
    antismash --genefinding-tool none --cpus 8 --cb-knownclusters \
              --cb-subclusters --asf --rre --tfbs \
              --output-dir "${OUTDIR}" "${INPUT}"
    echo "Done with ${sample}"
done
```
 
Both forms produce the **same outputs**. The trade-off is teaching clarity vs maintainability:
 
| Aspect | Three explicit blocks (current) | Single `for` loop |
| --- | --- | --- |
| **Readability for beginners** | ✅ Each genome is a self-contained block — easy to read top to bottom. | ⚠️ Requires understanding loops, variable expansion inside a loop, and that `${sample}` changes value each iteration. |
| **Editing one genome** | ✅ Just edit that block — other genomes untouched. | ⚠️ Edit happens via the genome list; harder to change *only* one genome's flags. |
| **Adding a fourth genome** | ⚠️ Copy a block (~7 lines) and bump the suffix. | ✅ Add one word to the genome list. |
| **Risk of typos** | ⚠️ Three near-duplicate blocks → easy to fix one and forget another. | ✅ One source of truth for the antiSMASH command. |
| **Running a subset interactively** | ✅ Just run the lines for `sample1`. | ⚠️ Have to comment out items in the loop list or restructure. |
| **Parallelism (later)** | ⚠️ Sequential by construction. | ✅ Trivial to convert into a SLURM job array. |📥 Copy the results down to inspect them
The antiSMASH report is an interactive HTML page (index.html) plus a tree of supporting JS, CSS, SVG and JSON files. It only renders properly when the whole folder is together — opening index.html over ssh -X won't work. Pull the folder to your laptop with rsync and open it locally.

---

### 📥 Copy the results down to inspect them
 
The antiSMASH report is an interactive HTML page (`index.html`) plus a tree of supporting JS, CSS, SVG and JSON files. It only renders properly when the whole folder is together. Pull the folder to your laptop with **rsync** and open it locally.
 
> 🧬 **Run this from your laptop**, not from the cluster. Open a terminal on your own machine and run:
 
```bash
# Pick a local destination on your laptop
LOCAL_DIR=~/antismash_results
mkdir -p "$LOCAL_DIR"
 
# Copy everything (3 reference genomes — in class)
rsync -avh --progress \
    <user>@mjolnirgate01fl.unicph.domain:/maps/projects/course_1/<group#>/<group-project-group-#>/11_annotation_BGC_ref/ \
    "$LOCAL_DIR/"
```
 
Replace `<user>` with your KU username. After it finishes, open the report in your browser:
 
> 💡 **What each rsync flag does**
> - `-a` — archive mode: recursive, preserves permissions, symlinks and timestamps.
> - `-v` — verbose: lists files as they're transferred.
> - `-h` — human-readable file sizes (KB / MB / GB).
> - `--progress` — shows a progress bar per file; handy because the `clusterblast/` folders can be a few hundred MB.
 

## 📤 Submission: push to GitHub
- `14_annotate_antiSMASH.sh`
-  index.html files of each ref genomes