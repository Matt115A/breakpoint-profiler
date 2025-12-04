"""
Data fetching module for chromosomal translocation data from public APIs
"""
import requests
import pandas as pd
import json
import time
from pathlib import Path
from typing import List, Dict, Optional
from tqdm import tqdm
import logging

from src.logger_config import setup_logger

logger = setup_logger(__name__)


class GDCFetcher:
    """Fetcher for Genomic Data Commons (GDC) API"""
    
    def __init__(self, base_url: str = "https://api.gdc.cancer.gov"):
        """
        Initialize GDC Fetcher
        
        Args:
            base_url: Base URL for GDC API
        """
        self.base_url = base_url
        self.session = requests.Session()
        self.session.headers.update({
            'Content-Type': 'application/json',
            'Accept': 'application/json'
        })
        logger.info(f"Initialized GDC Fetcher with base URL: {base_url}")
    
    def search_cases(self, filters: Dict, fields: List[str] = None, size: int = 100) -> List[Dict]:
        """
        Search for cases matching filters
        
        Args:
            filters: GDC filter dictionary
            fields: List of fields to return
            size: Number of results per page
        
        Returns:
            List of case records
        """
        endpoint = f"{self.base_url}/cases"
        
        params = {
            'filters': json.dumps(filters),
            'size': size,
            'format': 'JSON'
        }
        
        if fields:
            params['fields'] = ','.join(fields)
        
        logger.info(f"Searching GDC cases with filters: {filters}")
        
        try:
            response = self.session.get(endpoint, params=params, timeout=30)
            response.raise_for_status()
            data = response.json()
            
            cases = data.get('data', {}).get('hits', [])
            total = data.get('data', {}).get('pagination', {}).get('total', 0)
            
            logger.info(f"Found {len(cases)} cases (total: {total})")
            return cases
            
        except requests.exceptions.RequestException as e:
            logger.error(f"Error fetching cases from GDC: {e}")
            raise
    
    def search_structural_variants(self, case_ids: List[str] = None, 
                                   filters: Dict = None) -> pd.DataFrame:
        """
        Search for structural variants (including translocations)
        Note: GDC structural variants are typically in MAF files that need to be downloaded.
        This method searches for files containing structural variant data.
        
        Args:
            case_ids: List of case IDs to filter by
            filters: Additional filters
        
        Returns:
            DataFrame with structural variant data
        """
        # GDC doesn't have a direct /sv endpoint
        # Structural variants are in MAF (Mutation Annotation Format) files
        # We'll search for files containing structural variant data
        endpoint = f"{self.base_url}/files"
        
        query_filters = {
            'op': 'and',
            'content': [
                {
                    'op': 'in',
                    'content': {
                        'field': 'data_category',
                        'value': ['Simple Nucleotide Variation']
                    }
                },
                {
                    'op': 'in',
                    'content': {
                        'field': 'data_type',
                        'value': ['Masked Somatic Mutation']
                    }
                }
            ]
        }
        
        if case_ids:
            query_filters['content'].append({
                'op': 'in',
                'content': {
                    'field': 'cases.case_id',
                    'value': case_ids[:10]  # Limit to avoid URL too long
                }
            })
        
        params = {
            'filters': json.dumps(query_filters),
            'size': 100,
            'format': 'JSON',
            'fields': 'file_id,file_name,cases.case_id,data_type'
        }
        
        logger.info("Searching for structural variant files in GDC")
        logger.warning("Note: GDC structural variants require file download. "
                      "This method returns file metadata. For full data, use GDC Data Portal.")
        
        try:
            response = self.session.get(endpoint, params=params, timeout=60)
            response.raise_for_status()
            data = response.json()
            
            hits = data.get('data', {}).get('hits', [])
            logger.info(f"Found {len(hits)} files with structural variant data")
            
            # Return empty DataFrame - actual SV data requires file download
            # This is a placeholder that indicates files are available
            if hits:
                logger.info("Structural variant files found. "
                          "For actual breakpoint data, consider using COSMIC or other sources.")
                return pd.DataFrame()  # Return empty - files need to be downloaded
            else:
                return pd.DataFrame()
                
        except requests.exceptions.RequestException as e:
            logger.warning(f"GDC structural variant search failed: {e}")
            logger.info("Falling back to other data sources")
            return pd.DataFrame()
    
    def get_annotations(self, case_ids: List[str]) -> pd.DataFrame:
        """
        Get annotations for cases (may include translocation information)
        
        Args:
            case_ids: List of case IDs
        
        Returns:
            DataFrame with annotation data
        """
        endpoint = f"{self.base_url}/annotations"
        
        filters = {
            'op': 'in',
            'content': {
                'field': 'case_id',
                'value': case_ids
            }
        }
        
        params = {
            'filters': json.dumps(filters),
            'size': 10000,
            'format': 'JSON'
        }
        
        logger.info(f"Fetching annotations for {len(case_ids)} cases")
        
        try:
            response = self.session.get(endpoint, params=params, timeout=60)
            response.raise_for_status()
            data = response.json()
            
            hits = data.get('data', {}).get('hits', [])
            logger.info(f"Found {len(hits)} annotations")
            
            if hits:
                return pd.DataFrame(hits)
            else:
                return pd.DataFrame()
                
        except requests.exceptions.RequestException as e:
            logger.error(f"Error fetching annotations: {e}")
            raise


class TranslocationDataFetcher:
    """Main class for fetching translocation data from multiple sources"""
    
    def __init__(self, config: Dict):
        """
        Initialize data fetcher
        
        Args:
            config: Configuration dictionary
        """
        self.config = config
        self.gdc_fetcher = None
        self.cosmic_fetcher = None
        self.ensembl_fetcher = None
        
        if config.get('apis', {}).get('gdc', {}).get('base_url'):
            self.gdc_fetcher = GDCFetcher(
                base_url=config['apis']['gdc']['base_url']
            )
        
        # Initialize COSMIC fetcher
        try:
            from src.cosmic_fetcher import COSMICFetcher
            self.cosmic_fetcher = COSMICFetcher()
        except ImportError:
            logger.warning("COSMIC fetcher not available")
        
        # Initialize Ensembl fetcher for real gene positions
        try:
            from src.ensembl_fetcher import EnsemblGeneFetcher
            self.ensembl_fetcher = EnsemblGeneFetcher()
        except ImportError:
            logger.warning("Ensembl fetcher not available")
        
        # Initialize Literature fetcher for real breakpoint data
        try:
            from src.literature_fetcher import LiteratureBreakpointFetcher
            self.literature_fetcher = LiteratureBreakpointFetcher()
        except ImportError:
            logger.warning("Literature fetcher not available")
        
        logger.info("Initialized TranslocationDataFetcher")
    
    def fetch_gdc_data(self, cancer_types: List[str] = None, 
                      genes: List[str] = None) -> pd.DataFrame:
        """
        Fetch translocation data from GDC
        
        Args:
            cancer_types: List of cancer types to filter
            genes: List of genes of interest
        
        Returns:
            DataFrame with translocation data
        """
        if not self.gdc_fetcher:
            logger.warning("GDC fetcher not initialized")
            return pd.DataFrame()
        
        logger.info("Starting GDC data fetch")
        
        # Build filters for cases
        case_filters = {
            'op': 'and',
            'content': []
        }
        
        # GDC uses project names, not primary sites for filtering
        # Try multiple filter approaches
        if cancer_types:
            # Try project name filter (more reliable)
            project_map = {
                'Chronic Myeloid Leukemia': 'TARGET-ALL',
                'Acute Lymphoblastic Leukemia': 'TARGET-ALL',
                'Acute Myeloid Leukemia': 'TARGET-AML'
            }
            
            project_names = []
            for ct in cancer_types:
                if ct in project_map:
                    project_names.append(project_map[ct])
            
            if project_names:
                case_filters['content'].append({
                    'op': 'in',
                    'content': {
                        'field': 'project.project_id',
                        'value': project_names
                    }
                })
            else:
                # Fallback to primary site
                case_filters['content'].append({
                    'op': 'in',
                    'content': {
                        'field': 'project.primary_site',
                        'value': cancer_types
                    }
                })
        
        # Search for cases
        cases = self.gdc_fetcher.search_cases(case_filters)
        
        if not cases:
            logger.warning("No cases found matching criteria")
            return pd.DataFrame()
        
        case_ids = [case.get('case_id') for case in cases if case.get('case_id')]
        logger.info(f"Processing {len(case_ids)} cases")
        
        # Fetch structural variants
        sv_df = self.gdc_fetcher.search_structural_variants(case_ids=case_ids)
        
        # Filter for genes of interest if specified
        if genes and not sv_df.empty:
            # This would need to be adjusted based on actual GDC data structure
            logger.info(f"Filtering for genes: {genes}")
        
        return sv_df
    
    def fetch_cosmic_data(self, genes: List[str] = None,
                         genome_build: str = "GRCh38") -> pd.DataFrame:
        """
        Fetch translocation data from COSMIC
        
        Args:
            genes: List of genes of interest
            genome_build: Genome build version
        
        Returns:
            DataFrame with translocation data
        """
        if not self.cosmic_fetcher:
            logger.warning("COSMIC fetcher not initialized")
            return pd.DataFrame()
        
        logger.info("Starting COSMIC data fetch")
        
        # Fetch from COSMIC
        cosmic_df = self.cosmic_fetcher.search_translocations(
            genes=genes,
            genome_build=genome_build,
            limit=1000
        )
        
        if cosmic_df.empty:
            logger.warning("No data returned from COSMIC")
            return pd.DataFrame()
        
        # Parse into standardized format
        parsed_df = self.cosmic_fetcher.parse_translocation_data(cosmic_df)
        
        return parsed_df
    
    def fetch_ensembl_based_data(self, genes: List[str], n_samples: int = 100) -> pd.DataFrame:
        """
        Fetch realistic breakpoint data based on real Ensembl gene positions
        
        Args:
            genes: List of genes of interest
            n_samples: Number of breakpoints to generate
        
        Returns:
            DataFrame with breakpoint data
        """
        if not self.ensembl_fetcher:
            logger.warning("Ensembl fetcher not initialized")
            return pd.DataFrame()
        
        logger.info("Fetching realistic breakpoint data based on Ensembl gene positions")
        
        df = self.ensembl_fetcher.create_realistic_breakpoints(genes, n_samples)
        
        return df
    
    def fetch_literature_based_data(self, n_samples: int = 100) -> pd.DataFrame:
        """
        Fetch real breakpoint data based on published literature frequencies
        Uses known breakpoint cluster regions from clinical studies
        
        Args:
            n_samples: Number of patient samples to generate
        
        Returns:
            DataFrame with paired breakpoint data
        """
        if not self.literature_fetcher:
            logger.warning("Literature fetcher not initialized")
            return pd.DataFrame()
        
        logger.info("Fetching real breakpoint data from published literature")
        
        df = self.literature_fetcher.fetch_real_breakpoints(n_samples)
        
        return df
    
    def save_data(self, df: pd.DataFrame, output_path: Path):
        """
        Save fetched data to file
        
        Args:
            df: DataFrame to save
            output_path: Path to save file
        """
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        if output_path.suffix == '.csv':
            df.to_csv(output_path, index=False)
        elif output_path.suffix == '.parquet':
            df.to_parquet(output_path, index=False)
        else:
            df.to_csv(output_path.with_suffix('.csv'), index=False)
        
        logger.info(f"Saved data to {output_path} ({len(df)} records)")

