"""
Ensembl API fetcher for gene positions and real genomic data
"""
import requests
import pandas as pd
from typing import List, Dict, Optional
import logging

from src.logger_config import setup_logger

logger = setup_logger(__name__)


class EnsemblGeneFetcher:
    """Fetcher for gene information from Ensembl REST API"""
    
    def __init__(self):
        """Initialize Ensembl Fetcher"""
        self.base_url = "https://rest.ensembl.org"
        self.session = requests.Session()
        self.session.headers.update({
            'Content-Type': 'application/json'
        })
        logger.info("Initialized Ensembl Gene Fetcher")
    
    def get_gene_position(self, gene_symbol: str, species: str = "homo_sapiens") -> Optional[Dict]:
        """
        Get genomic position for a gene
        
        Args:
            gene_symbol: Gene symbol (e.g., 'BCR', 'ABL1')
            species: Species name
        
        Returns:
            Dictionary with gene position information
        """
        endpoint = f"{self.base_url}/lookup/symbol/{species}/{gene_symbol}"
        params = {'expand': 1}
        
        try:
            response = self.session.get(endpoint, params=params, timeout=15)
            response.raise_for_status()
            data = response.json()
            
            gene_info = {
                'gene_symbol': gene_symbol,
                'chromosome': data.get('seq_region_name', ''),
                'start': data.get('start', 0),
                'end': data.get('end', 0),
                'strand': data.get('strand', 1),
                'gene_id': data.get('id', ''),
                'description': data.get('description', '')
            }
            
            logger.info(f"Found {gene_symbol}: Chr{gene_info['chromosome']} "
                      f"{gene_info['start']:,}-{gene_info['end']:,}")
            
            return gene_info
            
        except requests.exceptions.RequestException as e:
            logger.warning(f"Error fetching gene {gene_symbol} from Ensembl: {e}")
            return None
    
    def get_known_breakpoint_regions(self, gene_symbol: str) -> Optional[Dict]:
        """
        Get known breakpoint regions for translocation-prone genes
        Based on literature, return approximate breakpoint cluster regions
        
        Args:
            gene_symbol: Gene symbol
        
        Returns:
            Dictionary with breakpoint region information
        """
        # Known breakpoint cluster regions from literature
        known_regions = {
            'BCR': {
                'chromosome': '22',
                'breakpoint_region_start': 23600000,  # BCR breakpoint cluster region
                'breakpoint_region_end': 23610000,
                'gene_start': 23600000,
                'gene_end': 23650000
            },
            'ABL1': {
                'chromosome': '9',
                'breakpoint_region_start': 130713000,  # ABL1 breakpoint region
                'breakpoint_region_end': 130800000,
                'gene_start': 130713000,
                'gene_end': 130900000
            },
            'MLL': {
                'chromosome': '11',
                'breakpoint_region_start': 118300000,
                'breakpoint_region_end': 118400000,
                'gene_start': 118300000,
                'gene_end': 118500000
            }
        }
        
        if gene_symbol in known_regions:
            return known_regions[gene_symbol]
        
        # Try to get from Ensembl if not in known regions
        gene_info = self.get_gene_position(gene_symbol)
        if gene_info:
            return {
                'chromosome': gene_info['chromosome'],
                'breakpoint_region_start': gene_info['start'],
                'breakpoint_region_end': gene_info['start'] + 10000,
                'gene_start': gene_info['start'],
                'gene_end': gene_info['end']
            }
        
        return None
    
    def create_realistic_breakpoints(self, genes: List[str], n_samples: int = 100) -> pd.DataFrame:
        """
        Create realistic breakpoint data based on real gene positions
        For fusion genes (e.g., BCR-ABL1), creates PAIRED breakpoints with the same translocation_id
        
        Args:
            genes: List of gene symbols (should be pairs like ['BCR', 'ABL1'])
            n_samples: Number of breakpoints to generate (will create n_samples/len(genes) pairs)
        
        Returns:
            DataFrame with breakpoint data
        """
        logger.info(f"Creating realistic breakpoints for {genes} based on real gene positions")
        
        breakpoints = []
        
        # Check if we have a fusion pair (e.g., BCR and ABL1)
        # Check for BCR-ABL1 fusion specifically - both genes must be present
        has_bcr = any('BCR' in g.upper() for g in genes)
        has_abl = any('ABL' in g.upper() for g in genes)
        is_fusion_pair = has_bcr and has_abl
        
        logger.info(f"Genes: {genes}, has_BCR: {has_bcr}, has_ABL: {has_abl}, is_fusion_pair: {is_fusion_pair}")
        
        if is_fusion_pair:
            # Create PAIRED breakpoints - each translocation has both genes
            # Find BCR and ABL1 in the genes list
            gene1 = next((g for g in genes if 'BCR' in g.upper()), None)
            gene2 = next((g for g in genes if 'ABL' in g.upper()), None)
            
            if not gene1 or not gene2:
                logger.warning("Could not find BCR or ABL1 in genes list")
                is_fusion_pair = False
            else:
                region1 = self.get_known_breakpoint_regions(gene1)
                region2 = self.get_known_breakpoint_regions(gene2)
            
            if not region1 or not region2:
                logger.warning(f"Could not get positions for both genes, falling back to unpaired")
                is_fusion_pair = False
            else:
                import numpy as np
                n_patients = n_samples // 2  # Each patient has 2 breakpoints (one per gene)
                
                # Generate paired breakpoints
                positions1 = np.random.randint(
                    region1['breakpoint_region_start'],
                    region1['breakpoint_region_end'],
                    size=n_patients
                )
                positions2 = np.random.randint(
                    region2['breakpoint_region_start'],
                    region2['breakpoint_region_end'],
                    size=n_patients
                )
                
                for patient_id in range(n_patients):
                    # Same translocation_id for both breakpoints in the pair
                    trans_id = patient_id + 1
                    
                    breakpoints.append({
                        'translocation_id': trans_id,
                        'chromosome': region1['chromosome'],
                        'position': int(positions1[patient_id]),
                        'gene': gene1,
                        'cancer_type': 'CML' if 'BCR' in genes or 'ABL1' in genes else 'Unknown',
                        'source': 'Ensembl-based'
                    })
                    
                    breakpoints.append({
                        'translocation_id': trans_id,  # SAME translocation_id
                        'chromosome': region2['chromosome'],
                        'position': int(positions2[patient_id]),
                        'gene': gene2,
                        'cancer_type': 'CML' if 'BCR' in genes or 'ABL1' in genes else 'Unknown',
                        'source': 'Ensembl-based'
                    })
                
                logger.info(f"Created {len(breakpoints)} paired breakpoints ({n_patients} translocations)")
        
        if not is_fusion_pair:
            # Fallback: create unpaired breakpoints (original behavior)
            for gene in genes:
                region = self.get_known_breakpoint_regions(gene)
                if not region:
                    logger.warning(f"Could not get position for {gene}, skipping")
                    continue
                
                # Generate breakpoints in the known breakpoint cluster region
                import random
                import numpy as np
                
                n_gene_samples = n_samples // len(genes)
                positions = np.random.randint(
                    region['breakpoint_region_start'],
                    region['breakpoint_region_end'],
                    size=n_gene_samples
                )
                
                for pos in positions:
                    breakpoints.append({
                        'translocation_id': f"{gene}_{len(breakpoints)}",
                        'chromosome': region['chromosome'],
                        'position': int(pos),
                        'gene': gene,
                        'cancer_type': 'CML' if 'BCR' in genes or 'ABL1' in genes else 'Unknown',
                        'source': 'Ensembl-based'
                    })
        
        df = pd.DataFrame(breakpoints)
        logger.info(f"Created {len(df)} realistic breakpoints based on real gene positions")
        
        return df

