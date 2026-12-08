# *S. pombe* Genome Accessibility Analysis

[![DOI](https://img.shields.io/badge/DOI-10.6084%2Fm9.figshare.30870503-blue)](https://doi.org/10.6084/m9.figshare.30870503)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

A command-line tool for analyzing genome accessibility in *Schizosaccharomyces pombe* (fission yeast) using DNA methylation kinetics.

**[Overview](#overview) | [Features](#features) | [Installation](#installation) | [Usage](#usage) | [Citation](#citation)**

## Overview

This tool analyzes genome accessibility in *S. pombe* probed with DNA methyltransferase. It takes BigWig files of methylated fractions, calculates methylation rates with pseudo-first-order kinetics, and normalizes them to the median genome methylation rate (chromosomes I, II and III; mitochondrial DNA excluded). It then summarizes methylation rates by genomic feature and quantifies nucleosome phasing relative to the transcription start site (TSS) using sine-wave analysis (Xu *et al.*, *Science Advances* 2025; https://doi.org/10.1126/sciadv.adw7108).

## Features

- **Methylation rate analysis**: calculates genome-wide methylation rates using pseudo-first-order kinetics
- **Feature analysis**: summarizes methylation rates across genomic features
- **Sine-wave phasing analysis**: quantifies the average phasing pattern of *S. pombe* genes relative to the TSS
- **Full pipeline**: runs methylation rate analysis and feature analysis in one command
- **TOML configuration**: sets all analysis parameters in one configuration file
- **Read filter**: standalone script `misc_script/filter_nonzero_bam.py` that keeps reads with at least one mCpG site above a probability threshold (default 0.9)

## Installation

```bash
git clone https://github.com/zhuweix/Spombe_Accessible_2025.git
cd Spombe_Accessible_2025
pip install -e .
```

The version of the code used in the paper is archived at Figshare: https://doi.org/10.6084/m9.figshare.30870503

## Requirements

- Python 3.11 or later
- Dependencies are listed in `pyproject.toml`

## Configuration

All commands require a TOML configuration file and sample sheets that list the BigWig files of methylated fractions for live-cell and nuclei samples.

- Example configuration file: `config/example_config.toml`
- Example sample sheet for live cells: `config/Spombe_Live_Samplesheet.csv`
- Example sample sheet for nuclei: `config/Spombe_Nuclei_Samplesheet.csv`

## Usage

The tool provides three commands: `full`, `methrate` and `feature`.

### Full pipeline

```bash
spombeanalysis full config.toml
```

Runs methylation rate analysis and feature analysis in sequence. Methylation rate BigWig files are written to `<output_folder>/Methylation_Rate_BigWig`; all other results are written to `<output_folder>/source`.

### Methylation rate analysis

```bash
spombeanalysis methrate config.toml
```

For each sample, the genome methylation rate is estimated by fitting pseudo-first-order kinetics to the median methylated fraction of chromosomes I, II and III at each time point (time 0 excluded). Per-site methylation rates are fitted in the same way and divided by the genome methylation rate to give relative methylation rates.

Outputs:
- Relative methylation rate BigWig files: `<output_folder>/Methylation_Rate_BigWig`
- Genome methylation rates: `<output_folder>/source`

### Feature analysis

```bash
spombeanalysis feature config.toml
```

Calculates:
1. Median relative methylation rate of each genomic feature
2. Relative methylation rates of all sites in each feature
3. Average methylation rates and methylated fractions of genes relative to the TSS
4. Sine-wave fit of the average phasing pattern
5. Phasing analysis of genes grouped by expression quintile

Results are written to `<output_folder>/source`.

### Read filter

```bash
python misc_script/filter_nonzero_bam.py \
    -i <input BAM> \
    -r <reference FASTA> \
    -o <output BAM> \
    [-t <probability threshold, default 0.9>]
```

Keeps reads that contain at least one mCpG site with methylation probability above the threshold. The input must be an aligned BAM file; only mCpG sites aligned to the reference genome are counted.

## Help

```bash
spombeanalysis --help
spombeanalysis full --help
spombeanalysis methrate --help
spombeanalysis feature --help
python misc_script/filter_nonzero_bam.py --help
```

## Citation

If you use this tool, please cite:


Panigrahi L.†, Xu Z.†, Clark D. J. Histone H3K9 methylation and HP1 do not limit DNA accessibility in living Schizosaccharomyces pombe cells. Communications Biology (2026, in press). 

†These authors contributed equally.

Code archive:

Xu Z. Spombe_Accessible_2025. Figshare (2026). https://doi.org/10.6084/m9.figshare.30870503

For the sine-wave phasing analysis, please also cite:

Xu Z. *et al.* *Science Advances* (2025). https://doi.org/10.1126/sciadv.adw7108

## License

MIT License. See the `LICENSE` file for details.

## Acknowledgments

This work was conducted in the David Clark lab at NIH/NICHD.

## Author

Zhuwei Xu\
Email: zhuweix8@gmail.com\
GitHub: [@zhuweix](https://github.com/zhuweix)

## Repository

- Homepage: https://github.com/zhuweix/Spombe_Accessible_2025
- Issues: https://github.com/zhuweix/Spombe_Accessible_2025/issues
- Archived version: https://doi.org/10.6084/m9.figshare.30870503
