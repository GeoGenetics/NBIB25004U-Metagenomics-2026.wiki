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

## 🧬 2. GTDB-Tk Classification (Step-by-Step)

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
cut -f2 /maps/projects/course_1/scratch/<group#>/<group-project-group-#>/08_gtdbtk/08_taxa_gtdbtk/gtdbtk.bac120.summary.tsv | grep -oP 's__[^;]*' | sort | uniq -c | sort -rn 
```

| Command | Description |
|--------|------------|
| **cut -f2** | # Extract taxonomy column (column 2) from GTDB-Tk summary output |
| **grep -oP 's__[^;]*'** | Extract only species-level names (e.g. s__Escherichia_coli) |
| **sort** | Sort entries before counting |
| **uniq -c** | Count occurrences of each species |
| **sort -rn** | Sort by abundance (highest count first) |

> 🧠 Discussion: Does MAG recovery reflect the real community?

## 🧫 3. Protein Annotation with Bakta (Step-by-Step)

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

set -euo pipefail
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

> ⚠️ **Re-running**
> The script skips any genome that already has a `<sample>.gff3` output, so re-submitting after a crash is safe. `--force` is set on the Bakta call only to overwrite a partial output folder for the current genome.

> 📂 **What you get** (per genome, in `09_annotation_bakta_ref/<sample>/` in class)
> - `<sample>.gff3` — annotation in GFF3 format
> - `<sample>.faa` — predicted proteins (used by dbCAN below)
> - `<sample>.gbff`, `.tsv`, `.json`, `.txt` — additional formats / summary

---

## 🍬 4. CAZyme Annotation with dbCAN (Step-by-Step)

[run_dbCAN](https://github.com/bcb-unl/run_dbcan) annotates carbohydrate-active enzymes by comparing predicted proteins against the [CAZy](http://www.cazy.org/) database (using HMMER, DIAMOND and dbCAN-sub). The relevant families for us are mostly **GHs** (glycoside hydrolases) and **PLs** (polysaccharide lyases) — these tell you what kinds of polysaccharides each genome can break down. We feed dbCAN the **`.faa` proteomes produced by Bakta** in step 3.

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

set -euo pipefail
```

---

### 🔹 Step 2 — Define input/output paths (setting variables)

```bash
# In class: run on Bakta proteomes from the three shared reference genomes.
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

### 🔹 Step 6 — Collect Bakta proteomes (.faa)

```bash
mapfile -t FAAS < <(ls "$INPUT_DIR"/*/*.faa 2>/dev/null | sort)
[[ "${#FAAS[@]}" -gt 0 ]] || { echo "❌ No .faa files found in $INPUT_DIR"; exit 1; }
```

> 💡 **Why `*/*.faa`?**
> Bakta writes one folder per genome, so the `.faa` files live one level deeper than the input genomes did. The double wildcard catches them all.

---

### 🔹 Step 7 — Print run summary

```bash
echo "=========================================="
echo "Running dbCAN on Bakta proteomes..."
echo "Input:    $INPUT_DIR"
echo "Output:   $OUT_DIR"
echo "Database: $DB"
echo "Genomes:  ${#FAAS[@]}"
echo "=========================================="
```

---

### 🔹 Step 8 — Loop over proteomes and run dbCAN

```bash
for faa in "${FAAS[@]}"; do
    sample=$(basename "$faa" .faa)
    sample_out="$OUT_DIR/$sample"

    # Skip if already annotated
    if [[ -s "$sample_out/overview.tsv" ]]; then
        echo "[$sample] Already annotated — skipping."
        continue
    fi

    mkdir -p "$sample_out"
    echo "[$sample] Annotating CAZymes from $faa"

    run_dbcan CAZyme_annotation \
        --input_raw_data "$faa" \
        --mode protein \
        --output_dir "$sample_out" \
        --db_dir "$DB" \
        --threads 15

    echo "[$sample] Done"
done

echo "Done."
```

> 📂 **What you get** (per genome, in `10_annotation_cazymes_ref/<sample>/` in class)
> - `overview.tsv` — one row per protein with predicted CAZy family and substrate.
> - Tool-specific outputs from HMMER, DIAMOND and dbCAN-sub.

> ⚠️ **Memory**
> dbCAN can use a lot of memory on long proteomes. If you hit OOM, drop `--cpus-per-task` to 10 (still 60 GB) or split very large genomes into separate jobs.

---

### 🔹 (Optional) Step 9 — Per-genome CAZyme summary

Run after dbCAN is done. This is a small **interactive** script (no SLURM job needed) that prints four short tables you can paste into your report. It uses two columns of `overview.tsv`:

- column 7 — the per-tool consensus / recommendation
- column 8 — predicted substrate(s)

```bash
#!/bin/bash
# Quick summary of dbCAN CAZyme annotations across genomes.
# Run interactively from a login node with: bash dbcan_summary.sh

set -euo pipefail

# In class: summarise the reference-genome run.
# After class: drop the _ref suffix to summarise your HQ-MAG dbCAN output.
DBCAN_DIR="/maps/projects/course_1/scratch/<group_#>/<group-project-group-#>/10_annotation_cazymes_ref/"

echo "Checking inputs..."
[[ -d "$DBCAN_DIR" ]] || { echo "❌ Missing directory: $DBCAN_DIR"; exit 1; }
shopt -s nullglob
overviews=("$DBCAN_DIR"/*/overview.tsv)
[[ "${#overviews[@]}" -gt 0 ]] || { echo "❌ No overview.tsv files found in $DBCAN_DIR"; exit 1; }
echo "✅ Inputs look good (${#overviews[@]} genomes)"

echo "=========================================="
echo "Summarising dbCAN results..."
echo "Input: $DBCAN_DIR"
echo "=========================================="

# 1. GH family hits per genome
echo ""
echo "=== GH hits ==="
for f in "${overviews[@]}"; do
    genome=$(basename "$(dirname "$f")")
    gh=$(awk -F'\t' 'NR>1 {print $7}' "$f" | grep -oE 'GH[0-9]+' | wc -l)
    printf "%s\t%s\n" "$genome" "$gh"
done

# 2. PL family hits per genome
echo ""
echo "=== PL hits ==="
for f in "${overviews[@]}"; do
    genome=$(basename "$(dirname "$f")")
    pl=$(awk -F'\t' 'NR>1 {print $7}' "$f" | grep -oE 'PL[0-9]+' | wc -l)
    printf "%s\t%s\n" "$genome" "$pl"
done

# 3. Total recommendation counts per genome
echo ""
echo "=== Total recommendations ==="
for f in "${overviews[@]}"; do
    genome=$(basename "$(dirname "$f")")
    total=$(awk -F'\t' 'NR>1 && $7!="-" {print $7}' "$f" | wc -l)
    printf "%s\t%s\n" "$genome" "$total"
done

# 4. Unique predicted substrates per genome
echo ""
echo "=== Unique substrates ==="
for f in "${overviews[@]}"; do
    genome=$(basename "$(dirname "$f")")
    subs=$(awk -F'\t' 'NR>1 && $8!="-" {print $8}' "$f" | tr ',' '\n' | sort -u | wc -l)
    printf "%s\t%s\n" "$genome" "$subs"
done

echo ""
echo "Done."
```


