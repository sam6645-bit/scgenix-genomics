# SCGenix

SCGenix is an R Shiny application for integrated genomic analysis. The app currently includes:

- Sequence Alignment Analysis
- Motif Discovery and Logo Analysis
- Coverage Analysis
- Genome Visualization

## Project Structure

- `app.R`: main Shiny entry point
- `global.R`: package loading and global configuration
- `ui.R`: top-level navbar UI
- `server.R`: top-level server wiring
- `R/`: module UI, server logic, and helper functions
- `www/`: static assets such as CSS and images
- `run_app.R`: simple R launcher script
- `run_app.bat`: Windows launcher script

## Requirements

### Operating system and external tools

The BLAST and motif workflows currently require all of the following:

- Windows with WSL installed and available as `wsl`
- A Linux environment inside WSL
- Conda installed inside WSL
- A Conda environment named `seqforge`
- `seqforge` installed inside that environment
- BLAST+ tools available to `seqforge` inside that environment

The coverage and genome visualization modules are R-based, but the full app still depends on the WSL and SeqForge setup if you want the BLAST and motif tabs to work.

### R version

Recommended:

- R 4.5 or newer

### Required R packages

The app loads the following R packages directly from `global.R`:

- shiny
- gggenomes
- ggplot2
- dplyr
- readr
- plotly
- DT
- stringr
- scales
- RColorBrewer
- Biostrings
- ggcoverage
- rtracklayer
- GenomicRanges
- data.table
- png
- grid
- reshape2
- pheatmap
- BSgenome

You may also need supporting Bioconductor packages pulled in as dependencies, depending on your local setup.

## R Package Setup

Install CRAN packages:

```r
install.packages(c(
  "shiny",
  "ggplot2",
  "dplyr",
  "readr",
  "plotly",
  "DT",
  "stringr",
  "scales",
  "RColorBrewer",
  "data.table",
  "png",
  "reshape2",
  "pheatmap"
))
```

Install Bioconductor packages:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "Biostrings",
  "ggcoverage",
  "rtracklayer",
  "GenomicRanges",
  "BSgenome"
))
```

Install `gggenomes` if it is not already available in your environment:

```r
install.packages("gggenomes")
```

Note: some BSgenome data packages are only needed for specific coverage views. For example, if you want to use `hg19` GC or ideogram-related features, install the matching BSgenome package such as:

```r
BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")
```

## WSL Requirement

The BLAST and motif modules call Linux commands through WSL from inside R. Before running those tabs, confirm that this works in PowerShell or Command Prompt:

```powershell
wsl echo ok
```

If WSL is not installed, the BLAST and motif modules will fail.

## Conda Requirement

Inside WSL, this app currently expects Conda initialization at:

```bash
~/miniconda3/etc/profile.d/conda.sh
```

It also expects an environment named:

```bash
seqforge
```

If your Conda install lives somewhere else, you will need to update the command strings in:

- `R/server_blast.R`
- `R/server_motif.R`

## SeqForge Environment Setup

Example WSL setup:

```bash
source ~/miniconda3/etc/profile.d/conda.sh
conda create -n seqforge python=3.11 -y
conda activate seqforge
```

Install `seqforge` and any required dependencies inside that environment using the method your SeqForge distribution requires.

After installation, confirm that SeqForge is available:

```bash
source ~/miniconda3/etc/profile.d/conda.sh
conda activate seqforge
seqforge --help
```

## How to Launch the App

### Option 1: from R

Open the project folder in R or RStudio and run:

```r
shiny::runApp()
```

Or run:

```r
source("run_app.R")
```

### Option 2: from Windows batch file

Double-click:

- `run_app.bat`

This uses `Rscript.exe` from your system `PATH`.

### Option 3: from a terminal

From the project folder:

```powershell
Rscript run_app.R
```

## Notes for GitHub

This repository should not include local runtime or session artifacts. A `.gitignore` file is included to ignore common R history/workspace files and generated app output.

## Known Environment Assumptions

The current code still assumes:

- WSL is available
- Conda is installed in WSL under `~/miniconda3`
- the SeqForge environment is named `seqforge`

Those assumptions are not secrets, but they are portability constraints for anyone cloning the repo.
