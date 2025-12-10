'''Module for class to parse reads with mCpG'''

import sys
from datetime import datetime
from dataclasses import dataclass
from typing import Optional, Dict, Generator, Tuple
import logging
import numpy as np
import pysam

logger = logging.getLogger(__name__)
logger.addHandler(logging.NullHandler())


@dataclass(slots=True, frozen=True)
class Read_mCpG:
    """
    A dataclass to process BAM files and extract methylation data from reads.
    
    Attributes:
        qname (str): Query name of the read
        ref (str): Reference sequence name
        rstart (int): Reference start position
        rend (int): Reference end position
        rstrand (str): Read strand ('+' or '-')
        ref_motif_pos (np.ndarray): Positions of CpG motifs in reference genome
        value (np.ndarray): Methylation probabilities at CpG positions (0-1)
        qs (Optional[int]): Query sequence quality score tag
    """
    qname: str
    ref: str
    rstart: int
    rend: int
    rstrand: str
    ref_motif_pos: np.ndarray
    value: np.ndarray
    qs: Optional[int] = None


    @classmethod
    def from_read(cls, read: pysam.AlignedSegment, ref_cpg_dict: Dict[str, np.ndarray], 
                  strand_shift: int = -1) -> Optional['Read_mCpG']:
        """
        Create a read_mcpg object from a pysam AlignedSegment.
        
        Args:
            read: pysam AlignedSegment object
            ref_cpg_dict: Dictionary mapping reference names to CpG position arrays
            strand_shift: Shift value for CpG sites for reverse strand reads (default: -1)
        
        Returns:
            read_mCpG object or None if read doesn't meet criteria
        """
        # Skip unmapped, secondary, or supplementary reads
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            return None
        
        ref = read.reference_name
        if ref not in ref_cpg_dict:
            return None
        
        rstart = read.reference_start
        rend = read.reference_end
        ref_motif_pos = np.where(ref_cpg_dict[ref][rstart:rend])[0].astype(np.int32)
        
        if len(ref_motif_pos) == 0:
            return None
        
        qname = read.query_name
        rstrand = '+' if read.is_forward else '-'
        
        mod_dict = read.modified_bases
        if not mod_dict:
            msg = f'No 5mC read modification for {qname}'
            logger.warning(msg)            
            return None
        
        try:
            qs = read.get_tag('qs')
        except KeyError:
            logger.warning(f"Read {qname} missing 'qs' tag")
            qs = None
        
        ref_pos = read.get_reference_positions(full_length=True)
        
        # Get modification positions based on strand
        if read.is_forward:
            mod_pos = mod_dict.get(('C', 0, 'm'), None)
        else:
            mod_pos = mod_dict.get(('C', 1, 'm'), None)
        
        if mod_pos is None:
            msg = f'No 5mC read modification for {qname}'
            logger.warning(msg)
            return None
        
        # Initialize methylation array
        tmp = np.full(rend - rstart, np.nan, dtype=np.float32)
        tmp[ref_motif_pos] = 0
        
        # Fill in methylation scores
        for p, score in mod_pos:
            p_ref = ref_pos[p]
            if p_ref is None:
                continue
            p_read = p_ref - rstart
            if not read.is_forward:
                p_read += strand_shift
            if 0 <= p_read < len(tmp) and tmp[p_read] == 0:
                tmp[p_read] = np.float32(score / 256)
        
        value = tmp[ref_motif_pos]
        
        return cls(
            qname=qname,
            ref=ref,
            rstart=rstart,
            rend=rend,
            rstrand=rstrand,
            ref_motif_pos=(ref_motif_pos + rstart).astype(np.int32),
            value=value,
            qs=qs
        )
    

    @classmethod
    def process_bam(cls, bam_fn: str, ref_cpg_dict: Dict[str, np.ndarray], 
                    strand_shift: int = -1) -> Generator[Tuple['Read_mCpG', 
                                                        pysam.AlignedSegment], None, None]:
        """
        Process a BAM file and yield read_mCpG objects.
        
        Args:
            bam_fn: Path to BAM file
            ref_cpg_dict: Dictionary mapping reference names to CpG position arrays
            strand_shift: Shift value for CpG motif in reverse strand reads (default: -1)
        
        Yields:
            read_mCpG objects for reads that meet criteria
        """
        with pysam.AlignmentFile(bam_fn, 'rb') as inbam:
            for read in inbam:
                read_mcpg = cls.from_read(read, ref_cpg_dict, strand_shift)
                if read_mcpg is not None:
                    yield read_mcpg, read


    def methylation_fraction(self, threshold: float = 0.9) -> float:
        """
        Calculate overall methylated fraction for this read.
        
        Args:
            threshold: Methylation score threshold (default: 0.9)
        
        Returns:
            float: Methylated fraction as percentage (0-100)
        """
        num_mcpg = np.nansum(self.value >= threshold)
        num_cpg = np.nansum(self.value <= (1 - threshold))
        num_valid = num_mcpg + num_cpg
        if num_valid == 0:
            return np.nan
        else:
            return num_mcpg / num_valid * 100
        

def setup_logging():
    logger = logging.getLogger()
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    
    # Console handler with simple format
    console_handler = logging.StreamHandler(sys.stdout)
    console_formatter = logging.Formatter("[%(asctime)s][%(levelname)s]: %(message)s")
    console_handler.setFormatter(console_formatter)
    console_handler.setLevel(logging.INFO)
    
    # File handler with detailed format
    date_str = datetime.now().strftime('%Y%m%d')
    file_handler = logging.FileHandler(f'{date_str}_filter_bam.log', 'a')
    file_formatter = logging.Formatter(
        "[%(asctime)s][%(name)s]%(levelname)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S"
    )
    file_handler.setFormatter(file_formatter)
    file_handler.setLevel(logging.INFO)
    
    logger.addHandler(console_handler)
    logger.addHandler(file_handler)