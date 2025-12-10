"""Time course analysis for features in S.pombe genome."""
from cmath import phase
import os
import logging
import gc
from typing import Annotated, Literal
from pathlib import Path
import typer
import pandas as pd
import pyBigWig
import numpy as np
from .utility import (setup_logging,
        load_config_file, load_genome_feature,
        load_sample_sheet, calc_kinetic_rate,
        calc_sine_fit
        )

app = typer.Typer(
    help='''Time course analysis for Spombe features. 
The individual and combined time course and median methylation rates are analyzed.''',
    name="Time course analysis for Spombe features"
)

@app.command()
def cli(
    config_file: Annotated[Path, typer.Argument(
        help="Path to configuration file in TOML format",
        exists=True,
        file_okay=True,
        dir_okay=False,
        resolve_path=True)]    
) -> None:
    """
    Analysis of features in sacCer3 genome.
    """
    analyze_feature(config_file)


def analyze_feature(config_file: Path) -> None:
    """
    Comprehensive time course analysis pipeline for Spombe features.
    
    """    

    config_dict = load_config_file(config_file)
    live_sample_fn = Path(config_dict['data']['live_sample_sheet'])
    live_sample_pd = load_sample_sheet(live_sample_fn, 'Live')
    nuclei_sample_fn = Path(config_dict['data']['nuclei_sample_sheet'])
    nuclei_sample_pd = load_sample_sheet(nuclei_sample_fn, 'Nuclei')
    output_dn = Path(config_dict['output']['output_folder'])
    os.makedirs(output_dn, exist_ok=True)

    source_dn =output_dn / 'source'
    os.makedirs(source_dn, exist_ok=True)

    prefix = Path(config_dict['output']['prefix'])
    gene_pd, other_pd, sp10l_pd = load_genome_feature(config_dict)

    # Time course analysis for individual features
    feature_timecourse_live_pd = calc_individual_feature(live_sample_pd, 
                                                    gene_pd, other_pd, 
                                                    sp10l_pd,
                                                    group='Live')   
    out_fn = source_dn / f'{prefix}.Feature.MethFrac.Live.csv'
    feature_timecourse_live_pd.to_csv(out_fn, index=False)


    # Analysis for features in nuclei samples
    feature_timecourse_nuclei_pd = calc_individual_feature(nuclei_sample_pd, 
                                                    gene_pd, other_pd, 
                                                    sp10l_pd,
                                                    group='Nuclei')
    
    out_fn = source_dn / f'{prefix}.Feature.MethFrac.Nuclei.csv'
    feature_timecourse_nuclei_pd.to_csv(out_fn, index=False)


    # Phasing analysis for live samples
    phase_live_pd = calc_average_phasing_methfrac(live_sample_pd,
                                            gene_pd,
                                            group='Live')
    out_fn = source_dn / f'{prefix}.Gene.Phasing.MethFrac.Live.csv'
    phase_live_pd.to_csv(out_fn, index=False)

    # Phasing analysis for nuclei samples
    phase_nuclei_pd = calc_average_phasing_methfrac(nuclei_sample_pd,
                                            gene_pd,
                                            group='Nuclei')
    out_fn = source_dn / f'{prefix}.Gene.Phasing.MethFrac.Nuclei.csv'
    phase_nuclei_pd.to_csv(out_fn, index=False)

    # Load median genome rates
    rate_pombase_fn = source_dn / f'{prefix}.Pombase.GenomeRate.csv'
    rate_sp10l_fn = source_dn / f'{prefix}.SP10L.GenomeRate.csv'
    if not rate_pombase_fn.exists():
        raise FileNotFoundError(f'Genome rate file not found: {rate_pombase_fn}. Please run methrate first')
    if not rate_sp10l_fn.exists():
        raise FileNotFoundError(f'Genome rate file not found: {rate_sp10l_fn}. Please run methrate first')
    genome_rate_pd1 = pd.read_csv(rate_pombase_fn)
    genome_rate_pd2 = pd.read_csv(rate_sp10l_fn)
    genome_rate_pd1['Assembly'] = 'Pombase'
    genome_rate_pd2['Assembly'] = 'SP10L'
    genome_rate_pd = pd.concat([genome_rate_pd1, genome_rate_pd2], ignore_index=True)
    genome_median_rate_dict = {}
    for _, row in genome_rate_pd.iterrows():
        genome_median_rate_dict[row['Sample'], row['Assembly']] = row['RawRate']

    # Calculate median rates for features in live samples
    feature_rate_live_raw_pd, feature_rate_live_pd = calc_feature_rate(
        feature_timecourse_live_pd,
        genome_median_rate_dict,
        cutoff=99)
    
    out_fn = source_dn / f'{prefix}.Feature.MedianRate.Live.csv'
    feature_rate_live_pd.to_csv(out_fn, index=False)
    out_fn = source_dn / f'{prefix}.Feature.MedianRate.Live.Raw.csv'
    feature_rate_live_raw_pd.to_csv(out_fn, index=False)

    # Raw Relative Methylation Rate for genome features

    sample_rate_fn = output_dn / 'Methylation_Rate_BigWig' / f'{prefix}.MethylationRate.Samplesheet.csv'

    if not sample_rate_fn.exists():
        raise FileNotFoundError(f'Sample rate file not found: {sample_rate_fn}. Please run methrate first')

    sample_rate_pd = pd.read_csv(sample_rate_fn)

    feature_relrate_live_pd = extract_feature_rel_rate(
        sample_rate_pd,
        gene_pd,
        other_pd,
        sp10l_pd)
    out_fn = source_dn / f'{prefix}.Feature.RelRate.Live.csv.gz'
    feature_relrate_live_pd.to_csv(out_fn, index=False)

    # Phasing analysis for relative methylation rate in live samples
    phase_rate_live_pd, phase_rate_level_live_pd = calc_average_phasing_rate(
        sample_rate_pd,
        gene_pd,
        flank=1010)
    out_fn = source_dn / f'{prefix}.Gene.Phasing.RelRate.Live.csv'
    phase_rate_live_pd.to_csv(out_fn, index=False)
    out_fn = source_dn / f'{prefix}.Gene.Phasing.RelRate.Live.Quintile.csv'
    phase_rate_level_live_pd.to_csv(out_fn, index=False)

    # Sine wave analysis for phasing data
    sinewave_nuclei_pd = sine_wave_analyis(
        phase_nuclei_pd,
        group='Nuclei',
        left=0,
        right=700)
    out_fn = source_dn / f'{prefix}.Gene.Phasing.MethFrac.Nuclei.SineWave.All.csv'
    sinewave_nuclei_pd.to_csv(out_fn, index=False)
    sinewave_live_pd = sine_wave_analyis(
        phase_rate_live_pd,
        group='Live',
        left=0,
        right=700)
    out_fn = source_dn / f'{prefix}.Gene.Phasing.RelRate.Live.SineWave.All.csv'
    sinewave_live_pd.to_csv(out_fn, index=False)
    sinewave_level_live_pd = sine_wave_analyis(
        phase_rate_level_live_pd,
        group='Live Quintile',
        left=0,
        right=700)
    out_fn = source_dn / f'{prefix}.Gene.Phasing.RelRate.Live.SineWave.Quintile.csv'
    sinewave_level_live_pd.to_csv(out_fn, index=False)
    

def calc_individual_feature(sample_pd: pd.DataFrame,
                            gene_pd: pd.DataFrame,
                            other_pd: pd.DataFrame,
                            sp10l_pd: pd.DataFrame,
                            group: Literal["Live", "Nuclei"]="Live") -> pd.DataFrame:
    """
    Calculate percentile statistics for genomic features across time course experiments.

    Processes BigWig files from time course experiments to compute percentile
    distributions (5th, 15th, 25th, 50th, 75th, 85th, 95th) of signal values
    within specified genomic features.

    Parameters
    ----------
    sample_pd : pd.DataFrame
        Sample sheet containing experiment metadata with columns:
        - Experiment : experiment identifier
        - Enzyme : enzyme name
        - Sample : sample name
        - Rep : replicate number  
        - Time : time point / - Dam : concentration
        - Filename : path to BigWig file
    gene_pd : pd.DataFrame
        Gene annotations in Pombase with columns:
        - Chrom : chromosome name
        - Start : start coordinate
        - End : end coordinate
    other_pd : pd.DataFrame
        Other genomic feature in Pombase annotations with columns:
        - Chrom : chromosome name
        - Start : start coordinate
        - End : end coordinate
        - Feature : feature type name
    sp10l_pd : pd.DataFrame
        Sp10L genomic feature in Pombase annotations with columns:
        - Chrom : chromosome name
        - Start : start coordinate
        - End : end coordinate
        - Feature : feature type name
        
    Returns
    -------
    pd.DataFrame
        Time course percentile data with columns:
        - Feature : str, feature type
        - Experiment : str, experiment identifier
        - Enzyme : str, enzyme name
        - Sample : str, sample name
        - Rep : int, replicate number
        - Assembly : str, assembly name
        - Time : numeric, time point / - Dam concentration
        - P05, P15, P25, P50, P75, P85, P95 : float, percentile values
        
    Notes
    -----
    - Automatically adds 'GeneBody' feature type from gene_pd
    - Processes BigWig files chromosome by chromosome for memory efficiency
    - Excludes NaN values from percentile calculations
    - Uses garbage collection to manage memory during processing
    """

    logger = logging.getLogger("analyze_spombe")
    p_list = [5, 15, 25, 50, 75, 85, 95]

    pombase_feat_pd = pd.concat([gene_pd[['Chrom', 'Start', 'End', 'Feature']],
                         other_pd[['Chrom', 'Start', 'End', 'Feature']],])
    
    
    feature_timecourse_pd = []

    if group == "Live":
        condition = 'Time'
    elif group == "Nuclei":
        condition = 'Dam'
    else:
        msg = f"Unsupported group: {group}"
        logger.error(msg)
        raise ValueError(msg)

    for (exp_, enz, rep, sample, assem), tmp_pd in sample_pd.groupby(['Experiment', 
                                                                      'Enzyme', 
                                                                      'Rep', 'Sample', 
                                                                      'Assembly'], sort=False):
        if assem == 'Pombase':
            feat_pd = pombase_feat_pd
        elif assem == 'SP10L':
            feat_pd = sp10l_pd
        else:
            msg = f"Unsupported assembly: {assem}"
            logger.error(msg)
            raise ValueError(msg)
        for time_, fn in zip(tmp_pd[condition], tmp_pd['Filename']):
            tmp_dict = {}
            with pyBigWig.open(fn) as inbw:
                for chrom, tmp_anno in feat_pd.groupby('Chrom', sort=False):
                    csize = inbw.chroms()[chrom]
                    values = inbw.values(chrom, 0, csize, numpy=True)
                    for feat, tmp_anno2 in tmp_anno.groupby('Feature', sort=False):
                        for _, row in tmp_anno2.iterrows():
                            gs = row['Start']
                            ge = row["End"]
                            tmp = values[gs: ge]
                            tmp = tmp[~np.isnan(tmp)]
                            if len(tmp) > 0:
                                tmp_dict.setdefault(feat, [])
                                tmp_dict[feat].append(tmp)
                    del values
                    gc.collect()
            for feat in tmp_dict:
                v = tmp_dict[feat]
                v = np.concatenate(v)
                p_val = [np.percentile(v, p) for p in p_list]
                feature_timecourse_pd.append([feat, exp_, enz, rep, sample, assem, time_] + p_val)
            del tmp_dict

    feature_timecourse_pd = pd.DataFrame(feature_timecourse_pd, 
        columns=["Feature", 'Experiment', 'Enzyme', 'Rep', 'Sample', 'Assembly', condition] + [f'P{p:02d}' for p in p_list])
    logger.info(f'Feature Fraction Methylation of {group} sample is analyzed.')

    return feature_timecourse_pd


def calc_average_phasing_methfrac(sample_pd: pd.DataFrame,
                         gene_pd: pd.DataFrame,
                         group: Literal["Live", "Nuclei"]="Live",
                         flank=1010) -> pd.DataFrame:
    """
    Calculate average phasing patterns for genomic features across time course experiments.

    Parameters
    ----------
    sample_pd : pd.DataFrame
        Sample sheet containing experiment metadata.
    gene_pd : pd.DataFrame
        Gene annotations in Pombase.
    group : Literal["Live", "Nuclei"], optional
        Type of sample group, either "Live" or "Nuclei" (default is "Live")

    Returns
    -------
    pd.DataFrame
        Average phasing data with columns:
        - Experiment : str, experiment identifier
        - Enzyme : str, enzyme name
        - Sample : str, sample name
        - Rep : int, replicate number
        - Pos: int, position relative to TSS
        - Value : float, average signal value at position
    """
    logger = logging.getLogger("analyze_spombe")

    phase_pd = []
    if group == "Live":
        condition = 'Time'
    elif group == "Nuclei":
        condition = 'Dam'
    else:
        msg = f"Unsupported group: {group}"
        logger.error(msg)
        raise ValueError(msg)

    for (exp_, enz, rep, sample, assem), tmp_pd in sample_pd.groupby(['Experiment', 
                                                                      'Enzyme', 'Rep', 
                                                                      'Sample', 
                                                                      'Assembly'], sort=False):
        if assem != 'Pombase':
            continue
        for time_, fn in zip(tmp_pd[condition], tmp_pd['Filename']):        
            tmp_array = np.zeros((2, 2*flank))
            with pyBigWig.open(fn) as inbw:
                for chrom, tmp_anno in gene_pd.groupby('Chrom', sort=False):
                    csize = inbw.chroms()[chrom]
                    values = inbw.values(chrom, 0, csize, numpy=True)
                    values = np.pad(values, flank, mode='constant', constant_values=np.nan)
                    for _, row in tmp_anno.iterrows():
                        start = row['Start']
                        end = row['End']
                        strand = row['Strand']
                        if strand == '+':
                            tss = start + flank
                            gend = end + flank
                            tmp = values[tss - flank: tss + flank].copy()
                            if tss + flank > gend:
                                tmp[-(tss + flank - gend):] = np.nan
                        else:
                            tss = end + flank
                            gend = start + flank
                            tmp = values[tss - flank: tss + flank].copy()
                            if tss - flank < gend:
                                tmp[0: gend - (tss - flank)] = np.nan
                            tmp = tmp[::-1]
                        valid = ~np.isnan(tmp)
                        tmp_array[0, valid] += tmp[valid]
                        tmp_array[1, valid] += 1
                    del values
                    gc.collect()
            valid = tmp_array[1, :] > 0
            ave_values = tmp_array[0, valid] / tmp_array[1, valid]
            positions = np.arange(-flank, flank)[valid]
            tmp_phase_pd = pd.DataFrame({
                'Experiment': exp_,
                'Enzyme': enz,
                'Rep': rep,
                'Sample': sample,
                condition: time_,
                'Pos': positions,
                'Value': ave_values
            })
            phase_pd.append(tmp_phase_pd)
            del tmp_array
    phase_pd = pd.concat(phase_pd, ignore_index=True)
    logger.info(f'Phasing analysis of methylated fraction is completed.')
    return phase_pd
                        

def calc_feature_rate(feature_pd: pd.DataFrame, genome_rate: dict, cutoff=99) -> tuple[
            pd.DataFrame, pd.DataFrame]:
    """
    Calculate feature-specific kinetic rates normalized by genome-wide rates.
    
    This function processes feature-level data to calculate kinetic rates for individual
    genomic features and normalizes them by the
    corresponding genome median rate to obtain relative rates.
    
    Parameters
    ----------
    feature_pd : pd.DataFrame
        DataFrame containing feature-level data with columns:
        - 'Experiment': experiment identifier
        - 'Enzyme': enzyme name
        - 'Rep': replicate number
        - 'Sample': sample identifier
        - 'Feature': feature identifier
        - 'Assembly': assembly name
        - 'Time': time point
        - 'P50': median value for the feature at this time point
    genome_rate : dict
        Dictionary mapping sample identifiers and assembly names to their genome-wide raw rates.
        Keys should match the 'Sample', 'Assembly' values in feature_pd.
    cutoff : int, default=99
        Maximum value cutoff for P50 calculations. Values at or above this are capped
        and subsequent values are set to NaN.
    
    Returns
    -------
    tuple[pd.DataFrame, pd.DataFrame]
        A tuple containing two DataFrames:
        
        1. feature_rate_raw: DataFrame with time-series rate data
           - Columns: 'Feature', 'Experiment', 'Rep', 'Sample', 'R2', 
                     'RelativeRate', 'RawRate', 'Intercept', 'Time', 'ln(1-Frac)'
           - Contains one row per feature per time point
           
        2. feature_rate_pd: DataFrame with summarized rate calculations
           - Columns: 'Feature', 'Experiment', 'Rep', 'Sample', 'R2',
                     'RelativeRate', 'RawRate', 'Intercept'
           - Contains one row per feature (time-independent summary)
    """

    logger = logging.getLogger("analyze_spombe")
    feature_rate_raw = []
    feature_rate_pd = []
    
    for (exp_, enz, rep, sample, assem), tmp_pd in feature_pd.groupby(['Experiment', 
                                                                'Enzyme', 'Rep', 

                                                                'Sample', 'Assembly'], sort=False):
        rawrate = genome_rate[(sample, assem)]
        for feat, tmp_pd2 in tmp_pd.groupby('Feature', sort=False):
            tmp_pd2 = tmp_pd2.sort_values('Time')
            times = tmp_pd2['Time'].values
            p50s = tmp_pd2['P50'].values
            times2 = []
            p50s2 = []
            
            for i, t in enumerate(times):
                if t == 0:
                    continue
                times2.append(t)
                p50s2.append(p50s[i])
                
            times2 = np.array(times2)
            p50s2 = np.array(p50s2)
            num_max = np.where(p50s2 >= cutoff)[0]
            p50s2[num_max] = cutoff
            
            if len(num_max) > 1:
                p50s2[num_max[1]:] = np.nan
                
            p50s2 = np.log(1 - p50s2/100)
            rrate, cons, r2 = calc_kinetic_rate(p50s2, times2)
            rate = rrate / rawrate
            feature_rate_pd.append((feat, exp_, enz, rep, sample, assem, r2, rate, rrate, cons))
            for t, q in zip(times2, p50s2):
                feature_rate_raw.append((feat, exp_, enz, rep, sample, assem, r2, rate, rrate, cons, t, q))
                
    feature_rate_raw = pd.DataFrame(feature_rate_raw, columns=['Feature', 'Experiment', 'Enzyme', 'Rep',
        'Sample', 'Assembly', 'R2', 'RelativeRate', 'RawRate', 'Intercept', 'Time', 'ln(1-Frac)'])
    feature_rate_pd = pd.DataFrame(feature_rate_pd, columns=['Feature', 'Experiment', 'Enzyme', 'Rep',
        'Sample', 'Assembly', 'R2', 'RelativeRate', 'RawRate', 'Intercept',])
    logger.info('Methylation rates of features are calculated')

    return feature_rate_raw, feature_rate_pd


def extract_feature_rel_rate(sample_rate_pd: pd.DataFrame,
                             gene_pd: pd.DataFrame,
                             other_pd: pd.DataFrame,
                             sp10l_pd: pd.DataFrame) -> pd.DataFrame:
    """
    Extract relative methylation rates for genomic features from BigWig files.
    
    Processes methylation rate BigWig files and extracts rate values within specified
    genomic features for YHP827 assembly, combining data across all samples and experiments.
    
    Parameters
    ----------
    sample_rate_pd : pd.DataFrame
        Sample sheet for rate BigWig files with columns:
        - 'Experiment': experiment identifier
        - 'Enzyme': enzyme name
        - 'Rep': replicate number
        - 'Sample': sample identifier
        - 'Assembly': genome assembly name
        - 'Filename': path to BigWig file containing relative rates
    gene_pd : pd.DataFrame
        Gene annotations in Pombase with columns:
        - Chrom : chromosome name
        - Start : start coordinate
        - End : end coordinate
        - ExpressionLevel : expression level category
    other_pd : pd.DataFrame
        Other genomic feature in Pombase annotations with columns:
        - Chrom : chromosome name
        - Start : start coordinate
        - End : end coordinate
        - Feature : feature type name
    sp10l_pd : pd.DataFrame
        Sp10L genomic feature in Pombase annotations with columns:
        - Chrom : chromosome name
        - Start : start coordinate
        - End : end coordinate
        - Feature : feature type name
    
    Returns
    -------
    pd.DataFrame
        DataFrame with relative rate values:
        - 'Feature': feature type
        - 'Experiment': experiment identifier
        - 'Enzyme': enzyme name
        - 'Rep': replicate number
        - 'Sample': sample identifier
        - 'Assembly': genome assembly name
        - 'RelRate': relative methylation rate values (one row per position)
    
    Notes
    -----
    - Excludes NaN values from output
    """    
    logger = logging.getLogger("analyze_spombe")
    
    feature_rate_pd = []

    for _, row in sample_rate_pd.iterrows():
        exp_ = row['Experiment']
        enz = row['Enzyme']
        rep = row['Rep']
        sample = row["Sample"]
        fn = row['Filename']
        assem = row['Assembly']
        if assem == 'Pombase':
            feat_pd = pd.concat([gene_pd[['Chrom', 'Start', 'End', 'Feature', 'ExpressionLevel']],
                         other_pd[['Chrom', 'Start', 'End', 'Feature', 'ExpressionLevel']],])
        elif assem == 'SP10L':
            feat_pd = sp10l_pd
        else:
            msg = f"Unsupported assembly: {assem}"
            logger.error(msg)
            raise ValueError(msg)
        tmp_dict = {}
        with pyBigWig.open(fn) as inbw:
            for chrom, tmp_anno in feat_pd.groupby('Chrom', sort=False):
                csize = inbw.chroms()[chrom]
                values = inbw.values(chrom, 0, csize, numpy=True)
                for feat, tmp_anno2 in tmp_anno.groupby('Feature', sort=False):
                    for _, row in tmp_anno2.iterrows():
                        gs = row['Start']
                        ge = row["End"]
                        tmp = values[gs: ge]
                        tmp = tmp[~np.isnan(tmp)]
                        if len(tmp) > 0:
                            tmp_dict.setdefault(feat, [])
                            tmp_dict[feat].append(tmp)
                            if feat == 'Promoter':
                                level = row['ExpressionLevel']
                                if level in ['Q1', 'Q2', 'Q3', 'Q4', 'Q5']:
                                    feat2 = f'Promoter_{level}'
                                    tmp_dict.setdefault(feat2, [])
                                    tmp_dict[feat2].append(tmp)
                            elif feat == 'Genebody':
                                level = row['ExpressionLevel']
                                if level in ['Q1', 'Q2', 'Q3', 'Q4', 'Q5']:
                                    feat2 = f'Genebody_{level}'
                                    tmp_dict.setdefault(feat2, [])
                                    tmp_dict[feat2].append(tmp)
                    
                del values
                gc.collect()
        for feat in tmp_dict:
            v = tmp_dict[feat]
            v = np.concatenate(v)
            feature_rate_pd.append(pd.DataFrame({'Feature':feat, 
                                                'Experiment': exp_, 
                                                'Enzyme': enz,
                                                'Rep': rep, 
                                                'Sample': sample, 
                                                'Assembly': assem,
                                                'RelRate': v}))
        del tmp_dict

    feature_rate_pd = pd.concat(feature_rate_pd, ignore_index=True)
    logger.info('Relative rate data of Features are extracted.')

    return feature_rate_pd


def calc_average_phasing_rate(sample_rate_pd: pd.DataFrame,
                         gene_pd: pd.DataFrame,
                         flank=1010) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Calculate average phasing patterns for genomic features across time course experiments.

    Parameters
    ----------
    sample_rate_pd : pd.DataFrame
        Sample sheet containing methylation rate data.
    gene_pd : pd.DataFrame
        Gene annotations in Pombase.
    group : Literal["Live", "Nuclei"], optional
        Type of sample group, either "Live" or "Nuclei" (default is "Live")

    Returns
    -------
    pd.DataFrame
        Average phasing data with columns:
        - Experiment : str, experiment identifier
        - Enzyme : str, enzyme name
        - Sample : str, sample name
        - Rep : int, replicate number
        - Pos: int, position relative to TSS
        - Value : float, average signal value at position
    
    """
    logger = logging.getLogger("analyze_spombe")

    phase_pd = []
    phase_level_pd = []
    for _, row in sample_rate_pd.iterrows():
        exp_ = row['Experiment']
        enz = row['Enzyme']
        rep = row['Rep']
        sample = row["Sample"]
        fn = row['Filename']
        assem = row['Assembly']
        if assem != 'Pombase':
            continue     
        tmp_array = np.zeros((2, 2*flank))
        tmp_dict = {f'Q{i}': np.zeros((2, 2*flank)) for i in range(1, 6)}
        with pyBigWig.open(fn) as inbw:
            for chrom, tmp_anno in gene_pd.groupby('Chrom', sort=False):
                csize = inbw.chroms()[chrom]
                values = inbw.values(chrom, 0, csize, numpy=True)
                values = np.pad(values, flank, mode='constant', constant_values=np.nan)
                for _, row in tmp_anno.iterrows():
                    start = row['Start']
                    end = row['End']
                    strand = row['Strand']
                    level = row['ExpressionLevel']
                    if level not in tmp_dict:
                        continue
                    if strand == '+':
                        tss = start + flank
                        gend = end + flank
                        tmp = values[tss - flank: tss + flank].copy()
                        if tss + flank > gend:
                            tmp[-(tss + flank - gend):] = np.nan
                    else:
                        tss = end + flank
                        gend = start + flank
                        tmp = values[tss - flank: tss + flank].copy()
                        if tss - flank < gend:
                            tmp[0: gend - (tss - flank)] = np.nan
                        tmp = tmp[::-1]
                    valid = ~np.isnan(tmp)
                    tmp_array[0, valid] += tmp[valid]
                    tmp_array[1, valid] += 1
                    tmp_dict[level][0, valid] += tmp[valid]
                    tmp_dict[level][1, valid] += 1
                del values
                gc.collect()
        valid = tmp_array[1, :] > 0
        ave_values = tmp_array[0, valid] / tmp_array[1, valid]
        positions = np.arange(-flank, flank)[valid]
        tmp_phase_pd = pd.DataFrame({
            'Experiment': exp_,
            'Enzyme': enz,
            'Rep': rep,
            'Sample': sample,
            'Pos': positions,
            'Value': ave_values
        })
        phase_pd.append(tmp_phase_pd)
        del tmp_array
        for level, tmp_array in tmp_dict.items():
            valid = tmp_array[1, :] > 0
            ave_values = tmp_array[0, valid] / tmp_array[1, valid]
            positions = np.arange(-flank, flank)[valid]
            tmp_phase_level_pd = pd.DataFrame({
                'Experiment': exp_,
                'Enzyme': enz,
                'Rep': rep,
                'Sample': sample,
                'ExpressionLevel': level,
                'Pos': positions,
                'Value': ave_values
            })
            phase_level_pd.append(tmp_phase_level_pd)
            del tmp_array

    phase_pd = pd.concat(phase_pd, ignore_index=True)
    phase_level_pd = pd.concat(phase_level_pd, ignore_index=True)

    logger.info(f'Phasing analysis of methylation rate is completed.')
    return phase_pd, phase_level_pd

def sine_wave_analyis(phase_pd: pd.DataFrame,
                      group: Literal['Nuclei', "Live", "Live Quintile"],
                      left=0, right=700) -> pd.DataFrame:
    """
    Sine wave analysis for phasing data.
    """
    logger = logging.getLogger("analyze_spombe")
    if group == "Live":
        group_cols = ['Experiment', 'Enzyme', 'Rep', 'Sample']
    elif group == "Live Quintile":
        group_cols = ['Experiment', 'Enzyme', 'Rep', 'Sample', 'ExpressionLevel']
    elif group == "Nuclei":
        group_cols = ['Experiment', 'Enzyme', 'Rep', 'Sample', 'Dam']
    else:
        msg = f"Unsupported group: {group}"
        logging.error(msg)
        raise ValueError(msg)
    sinewave_pd = []
    for group_vals, tmp_pd in phase_pd.groupby(group_cols, sort=False):
        tmp_pd = tmp_pd[(tmp_pd['Pos'] >= left) & (tmp_pd['Pos'] < right)]
        positions = tmp_pd['Pos'].values
        values = tmp_pd['Value'].values
        result_dict = calc_sine_fit(values, positions)
        adj_r2 = result_dict['Adj.R2']
        spacing = result_dict['Spacing']
        err_spacing = result_dict['Error_Spacing']
        adj_mean = result_dict['Adj.Mean']
        amp = result_dict['Amplitude']
        err_amp = result_dict['Error_Amp']
        slope = result_dict['Slope']
        err_slope = result_dict['Error_Slope']
        decay = result_dict['Decay']
        b0 = result_dict['b0']
        theta0 = result_dict['theta0']
        
        sinewave_pd.append(list(group_vals) + [
            adj_r2, spacing, adj_mean, amp, slope, decay, b0, theta0,
            err_spacing, err_amp, err_slope
        ])
    sinewave_cols = group_cols + [
        'Adj.R2', 'Spacing', 'Adj.Mean', 'Amp', 'Slope', 'Decay', 'b0', 'theta0',
        'Error_Spacing', 'Error_Amp', 'Error_Slope'
    ]
    sinewave_pd = pd.DataFrame(sinewave_pd, columns=sinewave_cols)
    logger.info(f'Sine wave analysis of {group} is completed.')
    return sinewave_pd


if __name__ == "__main__":
    setup_logging()
    app()