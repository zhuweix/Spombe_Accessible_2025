'''Filter reads with zero mCpG sites'''

import sys
from datetime import datetime
import logging
import gc
import re
from dataclasses import dataclass
from typing import Annotated, List, Optional, Dict, Generator
from pathlib import Path
import typer
import pysam
import numpy as np
from Bio import SeqIO
from utility import Read_mCpG
from utility import setup_logging


app = typer.Typer(
    help='''Filter the reads with zero mCpG methylation.''',
    name="Filter reads with zero mCpG methylation"
)

logger = logging.getLogger(__name__)


        

@app.command()
def cli(
    input: Annotated[
        Path,
        typer.Option(
            '-i',
            '--input',
            exists=True,
            dir_okay=False,
            help='Input Bam file'
        )
    ],
    reference: Annotated[
        Path,
        typer.Option(
        '-r',
        '--ref',
        exists=True,
        dir_okay=False,
        help="Reference FASTA file")     
    ],
    output: Annotated[
        Path,
        typer.Option(
            '-o',
            '--output',
            help="Output Bam file"
        ),
    ],
    thred: Annotated[
        float,
        typer.Option(
            '-t',
            '--thred',
            help='Thredshold of mCpG'
        )
    ]=.9
) -> None:
    """
        Filter read with zero CpG methylation.
        We extracted the mCpG sites aligned to the genome. The 5hmCpG is ignored, only
    probability of 5mCpG is used to filter 5mCpG and unmethylated CpG sites. 5mCpG sites
    are sites with probability > threshold. The reads with non-zero fraction of 5mCpG sites are retained.
    """
    setup_logging()
    ref_cpg_dict = make_ref_cpg_dict(reference)

    filter_methylated_reads(bam_fn=str(input), 
                            output_fn=str(output),
                            ref_cpg_dict=ref_cpg_dict, 
                            strand_shift=-1, 
                            threshold=thred)



def make_ref_cpg_dict(reference_fn: Path) -> dict:
    ref_dict = SeqIO.to_dict(SeqIO.parse(reference_fn, 'fasta'))
    ref_cpg_dict = {}
    motif = 'CG'
    for ref, seq in ref_dict.items():
        seq = str(seq.seq.upper())
        pos = [m.start(0) for m in re.finditer(motif, seq)]
        tmp = np.zeros(len(seq), dtype=np.bool)
        tmp[pos] = True
        ref_cpg_dict[ref] = tmp
        del seq, pos
    return ref_cpg_dict


def filter_methylated_reads(bam_fn, 
                            output_fn,
                            ref_cpg_dict, 
                            strand_shift=-1, 
                            threshold=0.9):
    """
    Filter reads that have non-zero methylated fraction.
    
    Args:
        bam_fn: Path to BAM file
        ref_cpg_dict: Dictionary mapping reference names to CpG position arrays
        strand_shift: Shift value for CpG motif in reverse strand reads, debug only
        threshold: Methylation score threshold for fraction calculation (default: 0.9)
    
    """
    reads_written = 0
    total_reads = 0
    
    with pysam.AlignmentFile(bam_fn, 'rb') as inbam:
        header = inbam.header
        with pysam.AlignmentFile(output_fn, 'wb', header=header) as outbam:
            for read_mcpg, read in Read_mCpG.process_bam(bam_fn, ref_cpg_dict, strand_shift):
                total_reads += 1
                
                meth_fraction = read_mcpg.methylation_fraction(threshold=threshold)
                # Filter for non-zero methylated fraction (excluding NaN)
                if not np.isnan(meth_fraction) and meth_fraction > 0:
                    outbam.write(read)
                    reads_written += 1
    
    logger.info(f"Filtered {reads_written}/{total_reads} reads with non-zero methylation")


if __name__ == '__main__':
    app()