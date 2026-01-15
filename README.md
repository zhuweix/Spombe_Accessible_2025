# S. pombe Genome Accessibility Analysis

A command-line tool for analyzing genome accessibility in *S. pombe* cells through DNA methylation kinetics and genomic feature analysis.

**[Overview](#overview) | [Features](#features) | [Installation](#installation) | [Usage](#usage) | [Citation](#citation)**

## Overview

We used DNA methyltransferase to probe the genome accessibility in *Schizosaccharomyces pombe* (fission yeast). This tool provides a pipeline to analyze the methylated fractions in BigWig files. It calculated methylation rates using pseudo-first order kinetics, normalized by median genome methylation rates (excluding mtDNA). It also calcalated the
statistics of genomic features in *S.pombe*. Lastly, it performed the sine wave analysis (Xu *et al.* *Science Advances* 2025) of phasing pattern of methylation rates relative to gene TSS.

## Features

- **Methylation Rate Analysis**: Analyze genome-wide methylation rates using pseudo first-order kinetics
- **Feature-based Analysis**: Examine methylation statistics across genomic features
- **Sine-wave Phasing Analysis**: Analyze the average phasing pattern of *S. pombe* genes relative to TSS
- **Full Pipeline**: Run complete analysis workflow from methylation to feature analysis
- **TOML Configuration**: Flexible configuration system for analysis parameters
- **Filter Non-zero mCpG Reads**: Standalone script `filter_nonzero_bam.py` in `misc_script/` that filters reads containing at least one mCpG site above a user-defined probability threshold (default=0.9)

## Installation

```bash
git clone https://github.com/zhuweix/Spombe_Accessible_2025.git
cd Spombe_Accessible_2025
pip install -e .
```

## Usage

The tool provides three main commands, all requiring a TOML configuration file and sample sheets for BigWig files with methylated fractions of live and nuclei samples.

The example TOML configuration file is `config/example_config.toml`

The example sample sheet of live and nuclei samples are `config/Spombe_Live_Samplesheet.csv` and `config/Spombe_Nuclei_Samplesheet.csv`, respectively.


### Full Analysis Pipeline

Run the complete analysis workflow:

The genome-wide methylation rates are stored in BigWig files in `<output_folder>/Methylation_Rate_BigWig` and other analysis results are stored in `<output_folder>/source`.

```bash
spombeanalysis full config.toml
```

This executes both methylation rate analysis and feature analysis sequentially.

### Methylation Rate Analysis

Analyze relative genome-wide methylation rates (normalized to median genome methylation rates).

The genome-wide methylation rates are stored in BigWig files in `<output_folder>/Methylation_Rate_BigWig`.

The median genome methlyation rates are stored in `<output_folder>/source`. 

The methylation rate is calculated by the median methylated fraction of S.pombe chromosomes (I, II and III) of each time point (excluding Time=0) using pseudo first-order kinetics. The methylation rates of individual sites are also calculated using pseudo first-order kinetics (excluding Time=0).

```bash
spombeanalysis methrate config.toml
```

### Feature Analysis

Analyze statistics of genomic features:

 1. The median methylation rate for each feature.
 2. Raw relative methylation rates in each feature.
 3. Average gene methylation rates/methylated fractions relative to TSS
 4. Sinewave analysis of quantitative analysis of average phasing.
 5. Phasing analysis for genes by expression quintiles.



The analysis results are stored in `<output_folder>/source`.

```bash
spombeanalysis feature config.toml
```

### Filter reads with non-zero mCpG sites

This is a standalone script that filters reads containing at least one mCpG site above a user-defined probability threshold (default=0.9). This script processes aligned BAM files, and the mCpG site in the read must be aligned to the reference genome.

```bash

python misc_script/filter_nonzero_bam.py \
    -i <input bam file> \
    -r <reference FASTA file> \
    -o <output bam file> \
    -t [optional] <probability threshold, default=.9>


```

## Configuration File

The example TOML configuration file is `config/example_config.toml`

The example sample sheet of live and nuclei samples are `config/Spombe_Live_Samplesheet.csv` and `config/Spombe_Nuclei_Samplesheet.csv`, respectively.


## Requirements

- Python 3.11+
- Dependencies specified in `pyproject.toml`

## Help

Get help for any command:

```bash
# General help
spombeanalysis --help

# Command-specific help
spombeanalysis full --help
spombeanalysis methrate --help
spombeanalysis feature --help

# Help for filter reads
python misc_script/filter_nonzero_bam.py --help
```

## Output

Analysis results are logged and saved according to the output directory specified in your configuration file.

## Citation

If you use this tool in your research, please cite:

```
TBD
```

## License

This project is licensed under the MIT License - see the LICENSE file for details.

## Acknowledgments

This research was conducted at the David Clark lab at NIH/NICHD.


## Author

**Zhuwei Xu**  

Email: zhuweix8@gmail.com  
GitHub: [@zhuweix](https://github.com/zhuweix)

## Repository

- Homepage: https://github.com/zhuweix/Spombe_Accessible_2025
- Issues: https://github.com/zhuweix/Spombe_Accessible_2025/issues
