## VPN access and login to Mjölnir
- **Link to instructions:**<br>
  https://mjolnirucph-help.freshdesk.com/support/solutions/articles/154000127142-vpn-access-and-login-to-mjolnir

- **SSH login command:**  
  `ssh <KU-ID>@mjolnirgate.unicph.domain`

## How to submit and manage jobs using SLURM
### Submitting jobs
```text
#!/bin/bash
#SBATCH --job-name=<name>
#SBATCH --output=<name>.%A.%a.out
#SBATCH --error=<name>.%A.%a.err
#SBATCH --array=1-10%4
#SBATCH --time=00:04:00
#SBATCH --reservation=NBIB25004U
#SBATCH --account=teaching
#SBATCH --cpus-per-task=5
#SBATCH --mem-per-cpu=50
```

- **Link to instructions:**<br>
  https://mjolnir-ucph.readthedocs.io/en/latest/submitting_jobs.html
- **Modify your sbatch script to run on the course setup by following the instructions:**<br>
  https://mjolnirucph-help.freshdesk.com/support/solutions/articles/154000218956-using-the-teaching-qos-for-educational-sessions

### Cancelling jobs
- **Link to instructions:**<br>
  https://mjolnir-ucph.readthedocs.io/en/latest/cancel_jobs.html

### Monitoring jobs
- **Link to instructions:**<br>
  https://mjolnir-ucph.readthedocs.io/en/latest/monitor_jobs.html

## Working environments
### Path to working directory and structure
```text
/maps/projects/course_1/scratch/<group#>

├── 01_raw_reads
├── 02_reads_preprocessing
├── 03_metaphlan_abd
├── 04_assembly_megahit
├── 05_binning_metabat2
├── 06_quality_checkm2
├── 07_all_hq_mags
├── 08_taxa_gtdbtk
└── logs
```

### Path to databases
`/maps/projects/course_1/data/<db>`

### Load modules
- **Link to instructions:**<br>
https://mjolnir-ucph.readthedocs.io/en/latest/software.html#modules
