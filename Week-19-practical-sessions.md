# 🧬 MAG Processing & Annotation Workflow

## 📌 Overview

In this practical you will taxonomically classify and functionally annotate MAGs. The workflow has four conceptual phases:

1. **Filter high-quality MAGs**
2. **MAG taxonomic classification with [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk)**  
3. **Protein annotation with [Bakta](https://github.com/oschwengers/bakta)** 
4. **Carbohydrate-active enzymes (CAZymes) annotation with [dbCAN](https://github.com/bcb-unl/run_dbcan)**
4. **Identify secondary metabolite biosynthesis gene clusters annotation with [antiSMASH](https://antismash.secondarymetabolites.org/#!/about)**
---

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


### 🧫 Protein Annotation (Bakta)


### 🍬 CAZyme Annotation
