'''CLI for Spombe analysis.'''
import logging
from pathlib import Path
from typing import Annotated
import typer
from .utility import setup_logging

from .analyze_methylation_rate import analyze_genome_methylation
from .analyze_feature import analyze_feature

setup_logging()
logger = logging.getLogger("analyze_spombe")

app = typer.Typer(
    help='''Analysis for research of genome accessibility in
S. pombe cell.\n
Example Usage: spombeanalysis full [CONFIG.TOML]''',
    name="Analysis of S. pombe data"
)

@app.callback()
def callback():
    '''Analysis for research of genome accessibility in S. pombe cell.'''
    pass

@app.command(help="Full analysis pipeline")
def full(
    config_file: Annotated[Path, typer.Argument(
        help="Path to configuration file in TOML format",
        exists=True,
        file_okay=True,
        dir_okay=False,
        resolve_path=True)]    
) -> None:
    if not config_file.is_file():
        raise typer.BadParameter(f'{config_file} does not exist!')
    analyze_genome_methylation(config_file)
    logger.info('Time course analysis is done!')
    analyze_feature(config_file)
    logger.info('Feature analysis is done!')

@app.command(help='Analyze methylation rates.')
def methrate(
    config_file: Annotated[Path, typer.Argument(
        help="Path to configuration file in TOML format",
        exists=True,
        file_okay=True,
        dir_okay=False,
        resolve_path=True)]    
) -> None:
    if not config_file.is_file():
        raise typer.BadParameter(f'{config_file} does not exist!')
    analyze_genome_methylation(config_file)
    logger.info('Time course analysis is done!')

@app.command(help='Analyze features in S. pombe genome')
def feature(
    config_file: Annotated[Path, typer.Argument(
        help="Path to configuration file in TOML format",
        exists=True,
        file_okay=True,
        dir_okay=False,
        resolve_path=True)]    
) -> None:
    if not config_file.is_file():
        raise typer.BadParameter(f'{config_file} does not exist!')
    analyze_feature(config_file)
    logger.info('Feature analysis is done!')

if __name__ == "__main__":
    setup_logging()
    app()