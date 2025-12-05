"""
Utility functions.
"""

import logging
import sys
import os
import tomllib
from typing import Literal
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def setup_logging():
    logger = logging.getLogger("analyze_spombe")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    
    # Console handler with simple format
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("[%(asctime)s] [%(levelname)s]:%(message)s")
    console_handler.setFormatter(console_formatter)
    console_handler.setLevel(logging.INFO)
    
    # File handler with detailed format
    file_handler = logging.FileHandler('analysis.log', 'a')
    file_formatter = logging.Formatter(
        "[%(asctime)s] [%(name)s] %(levelname)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S"
    )
    file_handler.setFormatter(file_formatter)
    file_handler.setLevel(logging.INFO)
    
    logger.addHandler(console_handler)
    logger.addHandler(file_handler)


def load_config_file(config_fn: Path) -> dict:
    """
    Load and parse a TOML configuration file.
    
    Parameters
    ----------
    config_fn : Path
        Path to the TOML configuration file
        
    Returns
    -------
    dict
        Parsed configuration dictionary
        
    Raises
    ------
    RuntimeError
        If file is not found, permission denied, or invalid TOML format
    """
    logger = logging.getLogger("analyze_spombe")
    try:
        with open(config_fn, "rb") as filep:
            logger.info(f"Loading config file: {config_fn}")
            config = tomllib.load(filep)
            logger.info(f"Successfully loaded config from {config_fn}")
            return config
    except FileNotFoundError as e:
        msg = f'Config file not found: {config_fn}'
        logger.error(msg)
        raise RuntimeError(msg) from e
    except PermissionError as e:
        msg = f'Permission denied reading config file: {config_fn}'
        logger.error(msg)
        raise RuntimeError(msg) from e
    except tomllib.TOMLDecodeError as e:
        msg = f'Invalid TOML format in {config_fn}'
        logger.error(msg)
        raise RuntimeError(msg) from e



def load_sample_sheet(sample_fn: Path, group: Literal["Live", "Nuclei"]="Live") -> pd.DataFrame:
    """
    Load and validate a sample sheet containing experiment metadata.
    
    Parameters
    ----------
    sample_fn : Path
        Path to the sample sheet CSV file
    group : Literal["Live", "Nuclei"], optional
        Type of sample sheet, either "Live" or "Nuclei" (default is "Live")
    Returns
    -------
    pd.DataFrame
        Validated sample sheet with required columns:
        - Experiment: Experiment identifier
        - Rep: Replicate number
        - Time: Time point / -Dam: Dam concentraion (nM)
        - Assembly: Genome assembly
        - Filename: Associated data file
        
    Raises
    ------
    IOError
        If sample sheet file doesn't exist
    RuntimeError
        If CSV format is invalid or required data is missing
    ValueError
        If required columns are missing
    """
    logger = logging.getLogger("analyze_spombe")    
    if not sample_fn.exists():
        msg = f'Sample spreadsheet {sample_fn} is not found!'
        logger.error(msg)
        raise IOError(msg)
    try:
        sample_pd = pd.read_csv(sample_fn, index_col=False)
    except Exception as e:
        msg = f"Failed to read CSV file: {str(e)}"
        logger.error(msg)
        raise RuntimeError(msg)

    # Check required columns
    required_columns = ['Experiment', 'Rep', 'Assembly', 'Filename']
    if group == "Live":
        required_columns.append('Time')
    elif group == "Nuclei":
        required_columns.append('Dam')
    else:
        msg = f"Invalid sample group: {group}. Must be 'Live' or 'Nuclei'."
        logger.error(msg)
        raise ValueError(msg)
    missing_cols = [col for col in required_columns if col not in sample_pd.columns]
    if missing_cols:
        msg = f"Missing required columns: {missing_cols}"
        logger.error(msg)
        raise ValueError(msg)
    
    # Check for missing values
    missing_vals = sample_pd[required_columns].isnull().any()
    if missing_vals.any():
        missing_cols = missing_vals[missing_vals].index.tolist()
        msg = f"Missing values found in columns: {missing_cols}"
        logger.error(msg)
        raise RuntimeError(msg)

    # Check for files existance
    for fn in sample_pd['Filename']:
        if not os.path.isfile(fn):
            msg = f'Missing file in the sample sheet: {fn}'
            logger.error(msg)
            raise IOError(msg)

    logger.info('Successfully loaded BigWig Sample sheet: %s', sample_fn)

    return sample_pd


def load_genome_feature(config_dict: dict):
    logger = logging.getLogger("analyze_spombe")
    gene_table = Path(config_dict['resource']['pombase_gene_table'])
    other_table = Path(config_dict['resource']['pombase_other_table'])
    sp10l_table = Path(config_dict['resource']['sp10L_table'])
    if not gene_table.exists():
        msg = f'Gene table file {gene_table} is not found!'
        logger.error(msg)
        raise IOError(msg)
    gene_pd = pd.read_csv(gene_table)
    gene_pd["Start"] -=1

    promoter_pd = gene_pd.loc[gene_pd['Feature']=='Promoter'][['Chrom', 'Feature', 'Start', 'End', 'Strand', 'ID', 'ExpressionLevel']].copy()
    gene_pd = gene_pd.loc[gene_pd['Feature']=='Genebody'].copy()

    other_pd = pd.read_csv(other_table)
    other_pd['Start'] -= 1

    other_pd = pd.concat([promoter_pd, other_pd], ignore_index=True)

    sp10l_pd = pd.read_csv(sp10l_table)
    sp10l_pd['Start'] -= 1
    logger.info('Features are loaded.')
    
    return gene_pd, other_pd, sp10l_pd

def setup_plot_parameters():
    """
    Configure matplotlib with package-specific plotting parameters.
    
    Sets consistent styling for figures including DPI, fonts, sizes,
    and line widths suitable for publication-quality plots.
    """    
    plot_params = {
        'figure.dpi': 600,
        'savefig.transparent': False,
        'figure.facecolor': 'white',
        'font.family': 'Arial',
        'xtick.labelsize': 8,
        'ytick.labelsize': 8,
        'legend.fontsize': 7,
        'legend.title_fontsize': 7,
        'axes.labelsize': 11,
        'figure.titlesize': 11,      
        'axes.linewidth': 0.5,
        'xtick.major.width': 0.5,  # Width of x-axis tick marks    
        'ytick.major.width': 0.5,  # Width of y-axis tick marks
        'lines.linewidth': 0.8,  # Default width for all plotted lines  
        'legend.edgecolor': 'grey',  # Set legend frame color
        'legend.markerscale': 2.0,
        'legend.frameon': False,
        'axes.titlesize': 11,
    }

    plt.rcParams.update(plot_params)


def calc_kinetic_rate(data_row, time_points) -> tuple[np.float64, np.float64, np.float64]:
    """
    Calculate kinetic rate constant using linear regression.
    
    Parameters
    ----------
    data_row : numpy.ndarray
        1D array containing methylation data points
    time_points : numpy.ndarray
        1D array containing corresponding time points
        
    Returns
    -------
    tuple[np.float64, np.float64, np.float64]
        Tuple containing:
        - Negative slope (rate constant)
        - Y-intercept
        - R-squared value of the fit
        
    Notes
    -----
    Returns (nan, nan, nan) if insufficient valid data points or NaN values present.
    """
    valid_pos = ~np.isnan(data_row)
    time_points = time_points[valid_pos]
    if time_points.shape[0] < 2:
        return np.nan, np.nan, np.nan
    data_row = data_row[valid_pos]
    X = time_points
    y = data_row.reshape(-1, 1)

    X = sm.add_constant(X)
    result = sm.OLS(y, X).fit()
    r2 = result.rsquared

    c, k = result.params
    return -k, c, r2


def fit_function(x, A, l, w_0, x_0, b, s):
    """
    Damped sine wave function with linear trend.
    
    Parameters
    ----------
    x : numpy.ndarray
        Input time points
    A : float
        Amplitude
    l : float
        Decay constant
    w_0 : float
        Angular frequency
    x_0 : float
        Phase offset
    b : float
        Vertical offset
    s : float
        Linear slope
        
    Returns
    -------
    numpy.ndarray
        Function values at input points
    """
    return A * np.exp(-l * x) * np.sin(w_0  * x + x_0) + b + s*x

def upper_function(x, A, l, b, s):
    return A * np.exp(-l *x) + b + s*x

def lower_function(x, A, l, b, s):
    return -A * np.exp(-l *x) + b + s*x

def calc_sine_fit(y: np.ndarray, xpos: np.ndarray) -> dict:
    """
    Fit a damped sine wave with linear trend to experimental data.
    
    This function fits data to the model:
    y(x) = A * exp(-λx) * sin(ω₀x + θ₀) + b₀ + sx
    where:
    - A: amplitude
    - λ: decay rate
    - ω₀: angular frequency
    - θ₀: phase offset
    - b₀: baseline offset
    - s: linear slope
    
    Parameters
    ----------
    y : numpy.ndarray
        Input measurements (dependent variable).
        Should be a 1D array of float values.
    
    xpos : numpy.ndarray
        Position or time points (independent variable).
        Should be a 1D array of the same length as y.
        
    Returns
    -------
    dict
        A dictionary containing fit results and statistics:
        - Adj.R2 : float
            Adjusted R-squared value of the fit
        - Spacing : float
            Period of oscillation (2π/ω₀)
        - Error_Spacing : float
            Standard error of the spacing
        - Adj.Mean : float
            Mean of fitted values
        - Amplitude : float
            Fitted amplitude (A)
        - Error_Amp : float
            Standard error of amplitude
        - Slope : float
            Linear slope in per kb (s * 1000)
        - Error_Slope : float
            Standard error of slope
        - Decay : float
            Decay factor per period (exp(-λ * spacing))
        - b0 : float
            Baseline offset
        - theta0 : float
            Phase offset in radians
        - fit_params : array
            All fitted parameters [A, λ, ω₀, θ₀, b₀, s]
        - fit_errors : array
            Standard errors for all parameters
        
    Notes
    -----
    Initial parameter guesses:
    - Amplitude (A): 110% of maximum y value
    - Period (2π/ω₀): 160 units
    - Phase offset (θ₀): -π/2
    - Baseline (b₀): Mean of y values
    - Decay rate (λ): Default 1/160
    - Slope (s): 0
    
    The function uses scipy.optimize.curve_fit for parameter optimization
    and calculates standard errors from the covariance matrix.
    
    Statistical measures:
    - R² is calculated as 1 - SSR/SST
    - Adjusted R² accounts for the number of parameters
    - Standard errors are derived from the diagonal of the covariance matrix
    """
    max_a = np.max(y) * 1.1
    guess_w_0 = 2*np.pi / 160
    guess_x_0 = -np.pi/2
    guess_b = np.mean(y)
    initial_guess = [max_a, 1/160, guess_w_0, guess_x_0, guess_b, 0]   
    try:
        popt, pcov = curve_fit(fit_function, xpos, y, p0=initial_guess)
    except (RuntimeError, ValueError) as e:
        print(f"Fitting error: {type(e).__name__}: {str(e)}")
        result_dict = {
            'Adj.R2': np.nan,
            'Spacing': np.nan,
            'Error_Spacing': np.nan,
            'Adj.Mean': np.nan,
            'Amplitude': np.nan,
            'Error_Amp': np.nan,
            'Slope': np.nan,
            'Error_Slope': np.nan,
            'Decay': np.nan,
            'b0': np.nan,
            'theta0': np.nan,
            'fit_params': np.array([np.nan] * 6),
            'fit_errors': np.array([np.nan] * 6)
        }        
        return result_dict
    y_fit = fit_function(xpos, *popt)    
    # Extract parameters
    _, l_fit, w_0_fit, theta0_fit, _, _ = popt
    
    # Calculate statistics
    spacing = 2*np.pi / w_0_fit
    sst = np.sum((y-np.mean(y))**2)
    ssr = np.sum((y-y_fit)**2)
    r2 = 1 - ssr/sst
    adj_r2 = 1 - (1-r2)*(len(y)-1)/(len(y)-len(initial_guess)-1)
    decay = np.exp(-l_fit * spacing)
    
    # Calculate errors
    perr = np.sqrt(np.diag(pcov))
    s_fit = popt[-1] * 1000
    A_fit = popt[0]
    b_fit = popt[-2]
    adj_mean = np.mean(y_fit)
    err_A = perr[0]
    err_s = perr[-1]*1000
    err_w0 = perr[2]
    err_spacing = 2*np.pi / (w_0_fit**2)*err_w0
    
    # Compile results
    result_dict = {
        'Adj.R2': adj_r2,
        'Spacing': spacing,
        'Error_Spacing': err_spacing,
        'Adj.Mean': adj_mean,
        'Amplitude': A_fit,
        'Error_Amp': err_A,
        'Slope': s_fit,
        'Error_Slope': err_s,
        'Decay': decay,
        'b0': b_fit,
        'theta0': theta0_fit,
        'fit_params': popt,
        'fit_errors': perr
    }
    return result_dict


def calculate_adj_gene_level(y: np.ndarray, xpos: np.ndarray, fit_params: np.ndarray) -> tuple[float, float]:
    """
    Calculate the adjusted gene level and goodness of fit using a fitted function.
    
    This function computes the difference between observed values and a fitted curve,
    returning both the mean adjusted rate and the R-squared value that indicates
    how well the fit explains the data. The adjustment accounts for systematic
    trends in the data as described by the fitted function.
    
    Parameters
    ----------
    y : numpy.ndarray
        Observed values for the gene methylation rates / methylated fractions
    xpos : numpy.ndarray
        Position values corresponding to the observations
    fit_params : numpy.ndarray
        Parameters for the fitted function, used to generate the expected values
        
    Returns
    -------
    adj_rate : float
        Mean adjusted rate, calculated as the average difference between observed
        values and the fitted curve
    r2 : float
        R-squared value (coefficient of determination) indicating goodness of fit,
        ranges from 0 to 1 where 1 indicates perfect fit
        
    Notes
    -----
    The R-squared value is calculated using the formula:
    R² = 1 - SSR/SST
    where:
    - SSR is the sum of squared residuals after adjustment
    - SST is the total sum of squares
    
    The adjusted rate represents the average deviation of the observed values
    from the fitted trend, which can be interpreted as the baseline level
    after removing systematic variations.
    """
    popt = fit_params
    def fit_f(x):
        return fit_function(x, *popt)
    y_fit = fit_f(xpos)
    if not np.any(~np.isnan(y-y_fit)):
        return np.nan, np.nan
    adj_rate = np.nanmean(y - y_fit)
    sst = np.sum((y - np.mean(y))**2)
    ssr = np.sum((y-y_fit-adj_rate)**2)
    if np.abs(sst) < np.finfo(float).eps:
        r2 = np.nan
    else:
        r2 = 1 - ssr/sst
    return adj_rate, r2


