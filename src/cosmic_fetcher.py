"""
COSMIC Structural Genomic Rearrangements API fetcher
"""
import requests
import pandas as pd
from typing import List, Dict, Optional
from tqdm import tqdm
import logging

from src.logger_config import setup_logger

logger = setup_logger(__name__)


class COSMICFetcher:
    """Fetcher for COSMIC Structural Genomic Rearrangements API"""
    
    def __init__(self):
        """Initialize COSMIC Fetcher"""
        self.base_url = "https://clinicaltables.nlm.nih.gov/api/cosmic_struct/v3"
        self.session = requests.Session()
        logger.info("Initialized COSMIC Fetcher")
    
    def search_translocations(self, genes: List[str] = None, 
                            genome_build: str = "GRCh38",
                            limit: int = 1000) -> pd.DataFrame:
        """
        Search for translocations in COSMIC database
        
        Args:
            genes: List of genes to filter (e.g., ['BCR', 'ABL1'])
            genome_build: Genome build (GRCh37 or GRCh38)
            limit: Maximum number of results
        
        Returns:
            DataFrame with translocation data
        """
        logger.info(f"Searching COSMIC for translocations (genome: {genome_build})")
        
        # COSMIC API endpoint
        endpoint = f"{self.base_url}/search"
        
        # Build query parameters
        params = {
            'terms': '',
            'df': 'gene_name,chromosome,start,end,genome_build,sv_type',
            'maxList': limit
        }
        
        # Add gene filter if provided
        if genes:
            # COSMIC API uses terms parameter for search
            gene_terms = ' OR '.join(genes)
            params['terms'] = gene_terms
        
        try:
            response = self.session.get(endpoint, params=params, timeout=60)
            response.raise_for_status()
            
            # COSMIC API returns data in a specific format
            data = response.json()
            
            # Parse response - COSMIC Clinical Tables API format
            # Response is typically: [total_count, [headers], [row1], [row2], ...]
            if isinstance(data, list) and len(data) > 1:
                # First element is count, second is headers, rest is data
                if len(data) >= 2:
                    headers = data[1] if isinstance(data[1], list) else []
                    records = data[2:] if len(data) > 2 else []
                    
                    if records and headers:
                        df = pd.DataFrame(records, columns=headers)
                        logger.info(f"Found {len(df)} records from COSMIC")
                        return df
                    elif records:
                        # No headers provided, use generic column names
                        df = pd.DataFrame(records)
                        logger.info(f"Found {len(df)} records from COSMIC (no headers)")
                        return df
            elif isinstance(data, dict):
                # Handle dict response
                records = data.get('data', [])
                if records:
                    df = pd.DataFrame(records)
                    logger.info(f"Found {len(df)} records from COSMIC")
                    return df
            
            logger.warning(f"No data returned from COSMIC API. Response: {type(data)}")
            return pd.DataFrame()
            
        except requests.exceptions.RequestException as e:
            logger.error(f"Error fetching from COSMIC: {e}")
            # Try alternative approach - direct download
            return self._fetch_cosmic_alternative(genes, genome_build)
    
    def _fetch_cosmic_alternative(self, genes: List[str] = None, 
                                  genome_build: str = "GRCh38") -> pd.DataFrame:
        """
        Alternative method to fetch COSMIC data
        This is a fallback if the API doesn't work as expected
        """
        logger.info("Attempting alternative COSMIC data fetch method")
        
        # COSMIC provides downloadable files - we'll note this in logs
        logger.warning("COSMIC API may require direct file download. "
                     "See: https://cancer.sanger.ac.uk/cosmic/download")
        logger.info("For now, returning empty DataFrame - consider manual download")
        
        return pd.DataFrame()
    
    def parse_translocation_data(self, cosmic_df: pd.DataFrame) -> pd.DataFrame:
        """
        Parse COSMIC data into standardized format
        
        Args:
            cosmic_df: DataFrame from COSMIC API
        
        Returns:
            Standardized DataFrame with breakpoint data
        """
        if cosmic_df.empty:
            return pd.DataFrame()
        
        logger.info("Parsing COSMIC translocation data")
        
        breakpoints = []
        
        for idx, row in tqdm(cosmic_df.iterrows(), total=len(cosmic_df), 
                           desc="Parsing COSMIC data"):
            try:
                # Extract breakpoint information
                # Adjust field names based on actual COSMIC response structure
                bp_data = {
                    'translocation_id': f"cosmic_{idx}",
                    'chromosome': None,
                    'position': None,
                    'gene': None,
                    'cancer_type': 'Unknown',
                    'source': 'COSMIC'
                }
                
                # Try to extract chromosome and position
                if 'chromosome' in row:
                    bp_data['chromosome'] = str(row['chromosome']).replace('chr', '').replace('Chr', '')
                
                if 'start' in row:
                    bp_data['position'] = int(row['start'])
                elif 'end' in row:
                    bp_data['position'] = int(row['end'])
                
                if 'gene_name' in row:
                    bp_data['gene'] = str(row['gene_name'])
                elif 'gene' in row:
                    bp_data['gene'] = str(row['gene'])
                
                if bp_data['chromosome'] and bp_data['position']:
                    breakpoints.append(bp_data)
                    
            except Exception as e:
                logger.warning(f"Error parsing COSMIC row {idx}: {e}")
                continue
        
        result_df = pd.DataFrame(breakpoints)
        logger.info(f"Parsed {len(result_df)} breakpoints from COSMIC data")
        
        return result_df

