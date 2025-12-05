"""Analyze Methylation Rate using Pseudo first order kinetics"""
import os
import logging
import gc
from typing import Annotated, List
from pathlib import Path
import typer
import pandas as pd
import pyBigWig
import numpy as np
from analysis_spombe.utility import (setup_logging, load_config_file, 
    load_sample_sheet, calc_kinetic_rate)

app = typer.Typer(
    help='''Analyze Methylation Rate using Pseudo first order kinetics. 
The methylation rates are normalized to median of chromosomes.''',
    name="Genome methylation rate analysis"
)

@app.command()
def cli(
    config_fn: Annotated[
        Path,
        typer.Argument(
            exists=True,
            dir_okay=False,
            help="Run Configuration TOML file"
        )
    ],
):
    """
    Calculate the methylation rate using pseudo first order kinetics
    """
    analyze_genome_methylation(config_fn)


def analyze_genome_methylation(config_fn: Path) -> None:
    """
    Analyze genome-wide methylation rates for multiple assemblies.
    
    This function processes methylation data for sacCer3 and YHP827 genome assemblies,
    calculates genome-wide median methylation rates, and generates relative methylation
    rate BigWig files for each sample.
    
    Parameters
    ----------
    config_fn : Path
        Path to the configuration file containing data and output specifications
        
    Returns
    -------
    None
    """    

    logger = logging.getLogger("analyze_spombe")
    config_dict = load_config_file(config_fn)
    live_sample_fn = Path(config_dict['data']['live_sample_sheet'])
    live_sample_pd = load_sample_sheet(live_sample_fn, 'Live')
    
    output_dn = Path(config_dict['output']['output_folder'])
    os.makedirs(output_dn, exist_ok=True)

    rate_dn = output_dn / 'Methylation_Rate_BigWig'
    os.makedirs(rate_dn, exist_ok=True)
    source_dn = output_dn / 'source'
    os.makedirs(source_dn, exist_ok=True)

    prefix = config_dict['output']['prefix']

    def _process_assembly(sample_pd, assembly, chrom_list, prefix, source_dn, rate_dn, logger):
        """Helper function to process a single genome assembly."""
        rate_fn = source_dn / f'{prefix}.{assembly}.GenomeRate.csv'
        sample_pd_assembly = sample_pd.loc[sample_pd['Assembly'] == assembly]  # More descriptive name
        
        if not rate_fn.exists():
            genome_rate_pd, genome_median_pd, genome_rate_raw = calc_genome_median_rate(
                sample_pd_assembly, chrom_list, cutoff=99)
            genome_rate_pd.to_csv(rate_fn, index=False)
            genome_median_pd.to_csv(source_dn / f'{prefix}.{assembly}.GenomeMedian.csv', index=False)
            genome_rate_raw.to_csv(source_dn / f'{prefix}.{assembly}.GenomeRateRaw.csv', index=False)
            logger.info(f'Genome median methylation rate of {assembly} genome is calculated.')
        else:
            genome_rate_pd = pd.read_csv(rate_fn)
            logger.info(f'Genome median methylation rate of {assembly} genome is loaded.')

        genome_median_rate_dict = dict(zip(genome_rate_pd["Sample"], genome_rate_pd['RawRate']))
        logger.info(f'Start calculation of methylation rates in {assembly} assembly')
        raw_rate_file_pd = calc_genome_relative_rate(sample_pd_assembly, prefix, genome_median_rate_dict,
                                rate_dn, assembly, cutoff=.99)
        logger.info(f'Calculation of methylation rates in {assembly} assembly is finished.')
        return raw_rate_file_pd

    # Assembly configuration
    assembly_configs = {
        'Pombase': ['I', 'II', 'III'],
        'SP10L': ['I', 'II', 'III']
    }
    output_pd = []
    for assembly, chrom_list in assembly_configs.items():
        raw_rate_file_pd = _process_assembly(live_sample_pd, assembly, chrom_list, prefix, source_dn, rate_dn, logger)
        output_pd.append(raw_rate_file_pd)
    output_pd = pd.concat(output_pd, ignore_index=True)
    output_fn = output_dn/'Methylation_Rate_BigWig'/f'{prefix}.MethylationRate.Samplesheet.csv'
    output_pd.to_csv(output_fn, index=False)
    logger.info('Methylation rate sample sheet is saved to %s', output_fn)


def calc_genome_median_rate(sample_pd: pd.DataFrame, chrom_list: List[str], cutoff=99) -> tuple[
        pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Calculate genome-wide median rates from BigWig files across multiple samples and timepoints.
    
    This function processes BigWig files to compute median values across specified chromosomes
    for each sample at different time points, then calculates kinetic rates using pseudo-first order 
    reaction kinetics.
    
    Parameters
    ----------
    sample_pd : pd.DataFrame
        Input DataFrame containing sample metadata with columns:
        - 'Experiment': Experiment identifier
        - 'Enzyme': Methyltransferase used
        - 'Rep': Replicate number
        - 'Sample': Sample identifier
        - 'Time': Time point value
        - 'Filename': Path to BigWig file
    chrom_list : List[str]
        List of chromosome names to analyze
    cutoff : int, optional
        Maximum threshold value for median calculations (default=99).
        Values above this threshold are capped to prevent log transformation issues.
    
    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]
        A tuple containing three DataFrames:
        
        1. genome_rate_pd: Kinetic rate parameters
           - Columns: ['Experiment', 'Rep', 'Sample', 'R2', 'RawRate', 'Intercept']
           - Contains fitted kinetic rate, R-squared, and intercept for each sample
           
        2. genome_median_pd: Raw median values
           - Columns: ['Experiment', 'Rep', 'Sample', 'Time', 'P50']
           - Contains median values for each sample at each time point
           
        3. genome_rate_raw: Raw data for rate calculation.
           - Columns: ['Experiment', 'Rep', 'Sample', 'Time', 'ln(1-Frac)']
           - Contains log-transformed values used for rate calculation
    
    Notes
    -----
    - Time point 0 is excluded from rate calculations
    - Median unmethylated fractions are log-transformed using ln(1 - median/100) formula
    - If multiple positions exceed the cutoff, only the first is retained (others set to NaN)
    - Memory management is implemented with explicit garbage collection
    - Requires pyBigWig library for BigWig file access
    - Depends on calc_kinetic_rate() function for rate fitting

    """
    genome_median_pd = []
    genome_rate_pd = []
    genome_rate_raw = []
    logger = logging.getLogger("analyze_mat")
    
    for (exp_, rep, enz, sample), tmp_pd in sample_pd.groupby(['Experiment', 'Rep', 'Enzyme', 'Sample'], sort=False):
        tmp_pd = tmp_pd.sort_values(by='Time')
        tmp_median = []
        time_list = []        
        
        for time_, fn in zip(tmp_pd['Time'], tmp_pd['Filename']):
            tmp = []  # Initialize tmp list for each time point
            with pyBigWig.open(fn) as inbw:
                for chrom in chrom_list:
                    values = inbw.values(chrom, 0, inbw.chroms()[chrom], numpy=True)
                    values = values[~np.isnan(values)]
                    tmp.append(values)
            tmp = np.concatenate(tmp)
            median = np.median(tmp)
            tmp_median.append(median)
            time_list.append(time_)
            genome_median_pd.append((exp_, enz, rep, sample, time_, median))
            del tmp, values
            gc.collect()
            
        times2 = []
        medians2 = []
        for i, t in enumerate(time_list):
            if t == 0:
                continue
            times2.append(t)
            medians2.append(tmp_median[i])
            
        times2 = np.array(times2)
        medians2 = np.array(medians2)
        pos_max = np.where(medians2 >= cutoff)[0]
        medians2[pos_max] = cutoff
        
        if len(pos_max) > 1:
            medians2[pos_max[1:]] = np.nan
            
        medians2 = np.log(1 - medians2/100)
        
        for t, m in zip(times2, medians2):
            genome_rate_raw.append((exp_, enz, rep, sample, t, m))
            
        rate, cons, r2 = calc_kinetic_rate(medians2, times2)
        genome_rate_pd.append((exp_, enz, rep, sample, r2, rate, cons))
        
    genome_median_pd = pd.DataFrame(genome_median_pd, 
        columns=['Experiment', 'Enzyme', 'Rep', 'Sample', 'Time', 'P50'])
    genome_rate_raw = pd.DataFrame(genome_rate_raw,
        columns=['Experiment', 'Enzyme', 'Rep', 'Sample', 'Time', 'ln(1-Frac)'])
    genome_rate_pd = pd.DataFrame(genome_rate_pd,
        columns=['Experiment', 'Enzyme', 'Rep', 'Sample', 'R2', 'RawRate', 'Intercept'])
    logger.info('Genome median rate is calculated')
    return genome_rate_pd, genome_median_pd, genome_rate_raw


def calc_genome_relative_rate(sample_pd: pd.DataFrame, prefix: str, genome_rate_dict: dict,
                              output_dn: Path, assembly: str, cutoff=.99) -> None:
    """
    Calculate genome-wide relative methylation rates and save as BigWig files.
    
    This function processes methylation data across multiple time points for each sample,
    calculates kinetic rates, normalizes them relative to genomic median rates, and outputs
    the results as BigWig files for genome browser visualization.
    
    Args:
        sample_pd (pd.DataFrame): DataFrame containing sample metadata with columns:
            'Experiment', 'Rep', 'Sample', 'Time', 'Filename'
        prefix (str): Prefix for output BigWig filenames
        genome_rate_dict (dict): Dictionary mapping sample names to their genome-wide
            median methylation rates for normalization
        output_dn (Path): Output directory path where BigWig files will be saved
        assembly (str): Genome assembly name (used for directory structure)
        cutoff (float, optional): Maximum methylation rate cutoff value. Defaults to 0.99.
    
    Returns:
        pd.DataFrame: DataFrame containing output file information with columns:
            'Experiment', 'Rep', 'Sample', 'Assembly', 'Filename'
    
    Raises:
        RuntimeError: If a sample is not found in genome_rate_dict
        
    Notes:
        - Creates BigWig files in: output_dn/assembly/
        - Filename format: {prefix}.{assembly}.{experiment}.{rep}.{sample}.bw
        - Applies first-order kinetics to calculate methylation rates over time
        - Normalizes rates relative to genomic median for each sample
    """

    
    logger = logging.getLogger("analyze_mat")
    output_bw_dir = output_dn / assembly
    os.makedirs(output_bw_dir, exist_ok=True)    
    output_pd = []
    for (exp_, enz, rep, sample), tmp_sample_pd in sample_pd.groupby(['Experiment', 'Enzyme', 'Rep', 'Sample'], sort=False):
        rate_fn = output_bw_dir / f'{prefix}.{assembly}.{exp_}.{enz}.{rep}.{sample}.bw'
        output_pd.append((exp_, enz, rep, sample, assembly, rate_fn))
        genome_rate = genome_rate_dict.get(sample, None)
        if genome_rate is None:
            msg = f'{sample} not found in genome median rate'
            logger.error(msg)
            raise RuntimeError(msg)
        tmp_sample_pd = tmp_sample_pd.sort_values(by='Time')
        time_list = tmp_sample_pd['Time'].to_numpy()
        time_list = time_list[time_list > 0]
        chrom_size_list = None
        raw_pd = None
        for time_ in time_list:
            bw_fn = tmp_sample_pd.loc[tmp_sample_pd['Time'] == time_]['Filename'].values[0]
            tmp_raw_pd = []
            with pyBigWig.open(bw_fn) as inbw:
                if chrom_size_list is None:
                    chrom_size_list = [(chrom, csize) for (chrom, csize) in inbw.chroms().items()]
                for chrom, csize in chrom_size_list:
                    values = inbw.values(chrom, 0, csize, numpy=True)
                    pos = np.where(~np.isnan(values))[0]
                    if len(pos) == 0:
                        continue                 
                    values = values[pos] / 100
                    values[values > cutoff] = cutoff
                    tmp_raw_pd.append(pd.DataFrame({'Chrom': chrom,
                                        'Pos': pos,
                                         str(time_): values}))
            tmp_raw_pd = pd.concat(tmp_raw_pd, ignore_index=True)
            if raw_pd is None:
                raw_pd = tmp_raw_pd
            else:
                raw_pd = pd.merge(raw_pd, tmp_raw_pd, on=['Chrom', 'Pos'], how='outer', validate='1:1')
        value_columns = [str(time_) for time_ in time_list]
        tmp_value = raw_pd[value_columns].to_numpy()
        for ridx in range(tmp_value.shape[0]):
            row = tmp_value[ridx]
            max_pos = np.where(row >= cutoff)[0]
            if len(max_pos) > 1:
                tmp_value[ridx, max_pos[1]:] = np.nan
        tmp_value = np.log(1 - tmp_value)
        rates = np.apply_along_axis(calc_kinetic_rate, 1, tmp_value, time_list)
        rates = rates[:,0] / genome_rate
        raw_pd['Relative Rate'] = rates
        raw_pd.drop(columns=value_columns, inplace=True)
        raw_pd.sort_values(by=['Chrom', 'Pos'], inplace=True)
        with pyBigWig.open(str(rate_fn), 'w') as outbw:
            header = [(c, s) for c, s in chrom_size_list]
            outbw.addHeader(header)
            for chrom, _ in header:
                tmp_pd = raw_pd.loc[raw_pd['Chrom'] == chrom]
                if len(tmp_pd) > 0:
                    pos = tmp_pd['Pos'].values
                    rate = tmp_pd['Relative Rate'].values
                    valid_pos = ~np.isnan(rate)
                    pos = pos[valid_pos]
                    rate = rate[valid_pos]
                    chroms = np.repeat(chrom, len(pos))
                    outbw.addEntries(chroms, pos, ends=pos+1, values=rate)
                    del rate, pos, valid_pos, chroms
                    gc.collect()
        logger.info("Methylation Rate of %s in %s is calculated.", sample, assembly)
    output_pd = pd.DataFrame(output_pd, columns=['Experiment', 'Enzyme', 'Rep', 'Sample', 'Assembly', 'Filename'])
    return output_pd


if __name__ == '__main__':
    setup_logging()
    app()