"""
Sequence fetching module for extracting genomic sequences around breakpoints
"""
import requests
from typing import Dict, Optional
import logging
from tqdm import tqdm

from src.logger_config import setup_logger

logger = setup_logger(__name__)


class SequenceFetcher:
    """Fetcher for genomic sequences from Ensembl REST API"""
    
    def __init__(self, genome: str = "hg38"):
        """
        Initialize Sequence Fetcher
        
        Args:
            genome: Reference genome (hg38, hg19, etc.)
        """
        self.genome = genome
        # Map genome names to Ensembl species
        self.ensembl_species = "homo_sapiens"  # Human
        self.base_url = "https://rest.ensembl.org"
        logger.info(f"Initialized SequenceFetcher for genome: {genome}")
    
    def fetch_sequence(self, chromosome: str, start: int, end: int) -> Optional[str]:
        """
        Fetch genomic sequence from Ensembl REST API
        
        Args:
            chromosome: Chromosome (e.g., '22', 'chr22')
            start: Start position (1-based)
            end: End position (1-based)
        
        Returns:
            DNA sequence string or None if error
        """
        # Ensure chromosome format is correct (remove 'chr' prefix for Ensembl)
        chrom = str(chromosome).replace('chr', '').replace('Chr', '')
        
        endpoint = f"{self.base_url}/sequence/region/{self.ensembl_species}/{chrom}:{start}..{end}"
        headers = {
            'Content-Type': 'application/json'
        }
        
        try:
            response = requests.get(endpoint, headers=headers, timeout=15)
            response.raise_for_status()
            data = response.json()
            
            # Ensembl returns sequence in 'seq' field
            sequence = data.get('seq', '').upper()
            if not sequence:
                # Try alternative field names
                sequence = data.get('sequence', '').upper()
            
            return sequence if sequence else None
            
        except Exception as e:
            logger.warning(f"Error fetching sequence from Ensembl for {chrom}:{start}-{end}: {e}")
            # Fallback to UCSC
            return self._fetch_ucsc_sequence(chromosome, start, end)
    
    def _fetch_ucsc_sequence(self, chromosome: str, start: int, end: int) -> Optional[str]:
        """Fallback to UCSC API if Ensembl fails"""
        if not chromosome.startswith('chr'):
            chromosome = f'chr{chromosome}'
        
        endpoint = "https://api.genome.ucsc.edu/getData/sequence"
        params = {
            'genome': self.genome,
            'chrom': chromosome,
            'start': start,
            'end': end
        }
        
        try:
            response = requests.get(endpoint, params=params, timeout=10)
            response.raise_for_status()
            data = response.json()
            sequence = data.get('dna', '').upper()
            return sequence if sequence else None
        except Exception as e:
            logger.warning(f"UCSC fallback also failed: {e}")
            return None
    
    def fetch_breakpoint_sequence(self, chromosome: str, position: int, 
                                 window: int = 500) -> Dict:
        """
        Fetch 500bp sequence around a breakpoint (250bp upstream + 250bp downstream)
        
        Args:
            chromosome: Chromosome
            position: Breakpoint position
            window: Total window size (default 500bp, 250bp each side)
        
        Returns:
            Dictionary with sequence information
        """
        half_window = window // 2
        start = max(1, position - half_window)  # Ensure start >= 1
        end = position + half_window
        
        upstream_seq = self.fetch_sequence(chromosome, start, position - 1)
        downstream_seq = self.fetch_sequence(chromosome, position, end)
        
        full_sequence = None
        if upstream_seq and downstream_seq:
            full_sequence = upstream_seq + downstream_seq
        elif upstream_seq:
            full_sequence = upstream_seq
        elif downstream_seq:
            full_sequence = downstream_seq
        
        return {
            'chromosome': chromosome,
            'breakpoint_position': position,
            'sequence_start': start,
            'sequence_end': end,
            'upstream_sequence': upstream_seq,
            'downstream_sequence': downstream_seq,
            'full_sequence': full_sequence,
            'sequence_length': len(full_sequence) if full_sequence else 0,
            'breakpoint_in_sequence': half_window if full_sequence else None
        }
    
    def fetch_sequences_batch(self, breakpoints: list, window: int = 500) -> list:
        """
        Fetch sequences for multiple breakpoints
        
        Args:
            breakpoints: List of dicts with 'chromosome' and 'position'
            window: Window size for sequence extraction
        
        Returns:
            List of sequence dictionaries
        """
        logger.info(f"Fetching sequences for {len(breakpoints)} breakpoints")
        sequences = []
        
        for bp in tqdm(breakpoints, desc="Fetching sequences"):
            seq_data = self.fetch_breakpoint_sequence(
                bp['chromosome'],
                bp['position'],
                window=window
            )
            sequences.append(seq_data)
        
        successful = sum(1 for s in sequences if s['full_sequence'])
        logger.info(f"Successfully fetched {successful}/{len(breakpoints)} sequences")
        
        return sequences


class MockSequenceFetcher:
    """Mock sequence fetcher for testing/demo when API is unavailable"""
    
    def __init__(self, genome: str = "hg38"):
        self.genome = genome
        logger.info(f"Initialized MockSequenceFetcher for genome: {genome}")
    
    def fetch_breakpoint_sequence(self, chromosome: str, position: int, 
                                 window: int = 500) -> Dict:
        """Generate mock sequence for demonstration"""
        import random
        import string
        
        half_window = window // 2
        start = max(1, position - half_window)
        end = position + half_window
        
        # Generate random DNA sequence
        bases = 'ATCG'
        upstream_seq = ''.join(random.choices(bases, k=half_window))
        downstream_seq = ''.join(random.choices(bases, k=half_window))
        full_sequence = upstream_seq + downstream_seq
        
        return {
            'chromosome': chromosome,
            'breakpoint_position': position,
            'sequence_start': start,
            'sequence_end': end,
            'upstream_sequence': upstream_seq,
            'downstream_sequence': downstream_seq,
            'full_sequence': full_sequence,
            'sequence_length': len(full_sequence),
            'breakpoint_in_sequence': half_window,
            'is_mock': True
        }
    
    def fetch_sequences_batch(self, breakpoints: list, window: int = 500) -> list:
        """Fetch mock sequences for multiple breakpoints"""
        logger.info(f"Generating mock sequences for {len(breakpoints)} breakpoints")
        sequences = []
        
        for bp in tqdm(breakpoints, desc="Generating sequences"):
            seq_data = self.fetch_breakpoint_sequence(
                bp['chromosome'],
                bp['position'],
                window=window
            )
            sequences.append(seq_data)
        
        return sequences

