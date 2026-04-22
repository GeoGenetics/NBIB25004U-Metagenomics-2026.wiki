**Complete steps 1 to 4 before the practical session in week 18**

## Step 1 - Create a GitHub account

In order to access this course's GitHub classroom, and to create the repository you will be working with throughout this course you will need a GitHub account. If you do not already have one, create one by signing up at [github.com/signup](https://github.com/signup). You may use either your KU email or a personal email.


## Step 2 - Accept the invitation to the GitHub classroom

To join the GitHub classroom created for this course, accept the following invitation from your instructors:
[Join the GitHub classroom for the course Metagenomic Analyses of Microbiomes 2026](https://classroom.github.com/a/chnnVZoE)

Sign in with your GitHub account when prompted.


## Step 3 - Join your team

The class will be split into groups of 4 students. Each group will share a single repository for all practicals (weeks 18 to 21) and the final project (weeks 22 to 24). The first member of each group creates the team (e.g. "group-1"). The remaining 3 group members join the same team. **Coordinate with your group beforehand to avoid creating duplicate teams for your group**. A maximum of 4 members will be allowed per team.


## Step 4 - Clone your repository

Once you accept, GitHub creates your group's repository automatically. Clone it on Mjølnir or on your local machine as follows:

```bash
git clone https://github.com/geogenetics-edu/metagenomics-2026-<your-team>.git
cd metagenomics-2026-<your-team>
```


## Step 5 - Start working

Each weekly folder has a README with that week's objectives and a link to the detailed instructions on the course's wiki. Follow the wiki and save your work in the corresponding folder.

> \[!WARNING]
> **NEVER** commit large data files (FASTQ, BAM, FASTA, etc) to git. By default, your team's repository will ignore them (using the hidden file .gitignore). Only commit scripts, notebooks, and small result summaries.


## Repository structure

|Folder                    | What goes here                                 |
|--------------------------|------------------------------------------------|
|week18-preprocessing/     |Read QC, assembly, and binning                  |
|week19-mags/              |MAG quality, taxonomy, and functional annotation|
|week20-community-analysis/|Diversity metrics, phyloseq, ordination         |
|week21-differential/      |Differential abundance testing, machine learning|
|project/                  |Your group project (weeks 22–24)                |
|report/                   |Final report (start from report-template.md)    |
|scripts/                   |Shared utility scripts your group writes       |

Each weekly folder contains a **data/** folder for input symlinks and a **results/** folder for outputs. Your team's repository will ignore the contents of the **results/** folders (using the hidden file .gitignore).


## Git quick reference

You will use the following commands regularly. All group members should commit their own work.
|Command                  |What it does                              |
|-------------------------|------------------------------------------|
|```git pull```           |Get your teammates’ latest changes        |
|```git add <files>```    |Stage files you want to save              |
|```git commit -m "msg"```|Save a snapshot with a description        |
|```git push```           |Upload your commits to GitHub             |
|```git status```         |See what has changed since previous commit|
|```git log --oneline```  |View recent commit history                |

> \[!TIP]
>**Always** run ```git pull``` before you start working to avoid merge conflicts.


## Peer learning

All group repositories are visible to everyone in the course. This means that you can browse other groups' repos to view how they work on the same exercises. **This is encouraged!** - learning from different approaches is part of the course. Since each group works on a different dataset for the final project, there is no risk of copying others' work.