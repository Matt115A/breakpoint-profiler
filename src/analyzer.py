"""
Analysis module for chromosomal translocation breakpoints
"""
import pandas as pd
import numpy as np
from pathlib import Path
from typing import Dict, List, Tuple, Optional
from collections import Counter
from scipy import stats
from scipy.spatial.distance import pdist, squareform
from tqdm import tqdm
import logging

from src.logger_config import setup_logger
from src.sequence_fetcher import SequenceFetcher, MockSequenceFetcher

logger = setup_logger(__name__)


class TranslocationAnalyzer:
    """Analyzer for chromosomal translocation breakpoints"""
    
    def __init__(self, reference_genome: str = "GRCh38", window_size: int = 1000, 
                 use_mock_sequences: bool = False):
        """
        Initialize analyzer
        
        Args:
            reference_genome: Reference genome version
            window_size: Window size in base pairs for clustering breakpoints
            use_mock_sequences: Use mock sequences if True (for testing)
        """
        self.reference_genome = reference_genome
        self.window_size = window_size
        
        # Initialize sequence fetcher
        genome_map = {"GRCh38": "hg38", "GRCh37": "hg19", "hg38": "hg38", "hg19": "hg19"}
        ucsc_genome = genome_map.get(reference_genome, "hg38")
        
        if use_mock_sequences:
            self.sequence_fetcher = MockSequenceFetcher(genome=ucsc_genome)
            logger.info("Using mock sequence fetcher")
        else:
            self.sequence_fetcher = SequenceFetcher(genome=ucsc_genome)
        
        logger.info(f"Initialized TranslocationAnalyzer (genome: {reference_genome}, window: {window_size}bp)")
    
    def extract_breakpoints(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Extract breakpoint coordinates from translocation data
        
        Args:
            df: DataFrame with translocation data
        
        Returns:
            DataFrame with breakpoint coordinates
        """
        logger.info("Extracting breakpoint coordinates")
        
        breakpoints = []
        
        for idx, row in tqdm(df.iterrows(), total=len(df), desc="Extracting breakpoints"):
            try:
                # This will need to be adjusted based on actual data structure
                # Assuming data has chromosome, start, end, or similar fields
                
                bp_data = {
                    'translocation_id': row.get('translocation_id', idx),  # Preserve original translocation_id if present
                    'chromosome': None,
                    'position': None,
                    'gene': None,
                    'cancer_type': None
                }
                
                # Try to extract chromosome and position
                # Adjust field names based on actual data structure
                if 'chromosome' in row:
                    bp_data['chromosome'] = row['chromosome']
                if 'start' in row:
                    bp_data['position'] = row['start']
                elif 'position' in row:
                    bp_data['position'] = row['position']
                
                if 'gene' in row:
                    bp_data['gene'] = row['gene']
                if 'cancer_type' in row:
                    bp_data['cancer_type'] = row['cancer_type']
                
                if bp_data['chromosome'] and bp_data['position']:
                    breakpoints.append(bp_data)
                    
            except Exception as e:
                logger.warning(f"Error extracting breakpoint from row {idx}: {e}")
                continue
        
        bp_df = pd.DataFrame(breakpoints)
        logger.info(f"Extracted {len(bp_df)} breakpoints")
        
        return bp_df
    
    def identify_hotspots(self, breakpoints_df: pd.DataFrame, 
                         min_breakpoints: int = 3) -> pd.DataFrame:
        """
        Identify translocation hotspots (clusters of breakpoints)
        
        Args:
            breakpoints_df: DataFrame with breakpoint coordinates
            min_breakpoints: Minimum number of breakpoints to consider a hotspot
        
        Returns:
            DataFrame with hotspot information
        """
        logger.info(f"Identifying hotspots (min breakpoints: {min_breakpoints})")
        
        if breakpoints_df.empty:
            logger.warning("No breakpoints to analyze")
            return pd.DataFrame()
        
        hotspots = []
        
        # Group by chromosome
        for chrom, group in tqdm(breakpoints_df.groupby('chromosome'), 
                                desc="Processing chromosomes"):
            if group.empty:
                continue
            
            positions = group['position'].values
            positions = np.sort(positions)
            
            # Cluster breakpoints within window_size
            clusters = []
            current_cluster = [positions[0]]
            
            for pos in positions[1:]:
                if pos - current_cluster[-1] <= self.window_size:
                    current_cluster.append(pos)
                else:
                    if len(current_cluster) >= min_breakpoints:
                        clusters.append(current_cluster)
                    current_cluster = [pos]
            
            # Don't forget the last cluster
            if len(current_cluster) >= min_breakpoints:
                clusters.append(current_cluster)
            
            # Create hotspot records
            for i, cluster in enumerate(clusters):
                hotspot = {
                    'chromosome': chrom,
                    'hotspot_id': f"{chrom}_hotspot_{i+1}",
                    'start': int(np.min(cluster)),
                    'end': int(np.max(cluster)),
                    'center': int(np.median(cluster)),
                    'breakpoint_count': len(cluster),
                    'genes': group[group['position'].isin(cluster)]['gene'].unique().tolist()
                }
                hotspots.append(hotspot)
        
        hotspots_df = pd.DataFrame(hotspots)
        logger.info(f"Identified {len(hotspots_df)} hotspots")
        
        return hotspots_df
    
    def calculate_diversity(self, breakpoints_df: pd.DataFrame, 
                           metric: str = "shannon") -> Dict:
        """
        Calculate diversity metrics for translocation breakpoints
        
        Args:
            breakpoints_df: DataFrame with breakpoint coordinates
            metric: Diversity metric ('shannon', 'simpson', 'entropy')
        
        Returns:
            Dictionary with diversity metrics
        """
        logger.info(f"Calculating diversity metrics ({metric})")
        
        if breakpoints_df.empty:
            logger.warning("No breakpoints for diversity calculation")
            return {}
        
        diversity_results = {}
        
        # Overall diversity
        positions = breakpoints_df['position'].values
        
        if metric == "shannon":
            # Shannon diversity index
            # Bin positions to calculate frequency distribution
            bins = np.linspace(positions.min(), positions.max(), 100)
            hist, _ = np.histogram(positions, bins=bins)
            hist = hist[hist > 0]  # Remove empty bins
            proportions = hist / hist.sum()
            shannon = -np.sum(proportions * np.log2(proportions))
            diversity_results['shannon_diversity'] = shannon
        
        elif metric == "simpson":
            # Simpson diversity index
            bins = np.linspace(positions.min(), positions.max(), 100)
            hist, _ = np.histogram(positions, bins=bins)
            hist = hist[hist > 0]
            proportions = hist / hist.sum()
            simpson = 1 - np.sum(proportions ** 2)
            diversity_results['simpson_diversity'] = simpson
        
        # Positional diversity (standard deviation of breakpoint positions)
        diversity_results['positional_std'] = float(np.std(positions))
        diversity_results['positional_range'] = float(positions.max() - positions.min())
        diversity_results['total_breakpoints'] = len(positions)
        diversity_results['unique_positions'] = len(np.unique(positions))
        
        # Diversity by chromosome
        chrom_diversity = {}
        for chrom, group in breakpoints_df.groupby('chromosome'):
            chrom_positions = group['position'].values
            chrom_diversity[chrom] = {
                'count': len(chrom_positions),
                'std': float(np.std(chrom_positions)),
                'range': float(chrom_positions.max() - chrom_positions.min())
            }
        diversity_results['by_chromosome'] = chrom_diversity
        
        logger.info(f"Diversity calculation complete: {diversity_results.get('shannon_diversity', diversity_results.get('simpson_diversity', 'N/A'))}")
        
        return diversity_results
    
    def analyze_dominant_positions(self, breakpoints_df: pd.DataFrame) -> pd.DataFrame:
        """
        Identify dominant positions where translocations occur most frequently
        
        Args:
            breakpoints_df: DataFrame with breakpoint coordinates
        
        Returns:
            DataFrame with dominant positions
        """
        logger.info("Analyzing dominant positions")
        
        if breakpoints_df.empty:
            logger.warning("No breakpoints to analyze")
            return pd.DataFrame()
        
        # Group positions within window_size
        dominant_positions = []
        
        for chrom, group in tqdm(breakpoints_df.groupby('chromosome'),
                                desc="Finding dominant positions"):
            positions = group['position'].values
            
            # Count occurrences in windows
            position_counts = Counter()
            for pos in positions:
                # Round to nearest window
                window_start = (pos // self.window_size) * self.window_size
                position_counts[window_start] += 1
            
            # Get top positions
            for window_start, count in position_counts.most_common(10):
                window_positions = [p for p in positions 
                                  if (p // self.window_size) * self.window_size == window_start]
                
                dominant_positions.append({
                    'chromosome': chrom,
                    'window_start': int(window_start),
                    'window_end': int(window_start + self.window_size),
                    'breakpoint_count': count,
                    'mean_position': float(np.mean(window_positions)),
                    'median_position': float(np.median(window_positions)),
                    'genes': group[group['position'].isin(window_positions)]['gene'].unique().tolist()
                })
        
        dominant_df = pd.DataFrame(dominant_positions)
        dominant_df = dominant_df.sort_values('breakpoint_count', ascending=False)
        
        logger.info(f"Identified {len(dominant_df)} dominant positions")
        
        return dominant_df
    
    def generate_summary_statistics(self, breakpoints_df: pd.DataFrame) -> Dict:
        """
        Generate summary statistics for translocation breakpoints
        
        Args:
            breakpoints_df: DataFrame with breakpoint coordinates
        
        Returns:
            Dictionary with summary statistics
        """
        logger.info("Generating summary statistics")
        
        if breakpoints_df.empty:
            return {}
        
        stats_dict = {
            'total_breakpoints': len(breakpoints_df),
            'unique_chromosomes': breakpoints_df['chromosome'].nunique() if 'chromosome' in breakpoints_df else 0,
            'unique_genes': breakpoints_df['gene'].nunique() if 'gene' in breakpoints_df else 0,
            'position_stats': {
                'mean': float(breakpoints_df['position'].mean()) if 'position' in breakpoints_df else None,
                'median': float(breakpoints_df['position'].median()) if 'position' in breakpoints_df else None,
                'std': float(breakpoints_df['position'].std()) if 'position' in breakpoints_df else None,
                'min': float(breakpoints_df['position'].min()) if 'position' in breakpoints_df else None,
                'max': float(breakpoints_df['position'].max()) if 'position' in breakpoints_df else None
            }
        }
        
        if 'cancer_type' in breakpoints_df:
            stats_dict['cancer_type_distribution'] = breakpoints_df['cancer_type'].value_counts().to_dict()
        
        if 'gene' in breakpoints_df:
            stats_dict['gene_distribution'] = breakpoints_df['gene'].value_counts().to_dict()
        
        logger.info(f"Summary: {stats_dict['total_breakpoints']} breakpoints across {stats_dict['unique_chromosomes']} chromosomes")
        
        return stats_dict
    
    def extract_breakpoint_sequences(self, breakpoints_df: pd.DataFrame, 
                                    sequence_window: int = 500) -> pd.DataFrame:
        """
        Extract 500bp sequences around each breakpoint
        
        Args:
            breakpoints_df: DataFrame with breakpoint coordinates
            sequence_window: Window size for sequence extraction (default 500bp)
        
        Returns:
            DataFrame with breakpoint data including sequences
        """
        logger.info(f"Extracting {sequence_window}bp sequences around breakpoints")
        
        if breakpoints_df.empty:
            logger.warning("No breakpoints to extract sequences for")
            return pd.DataFrame()
        
        # Prepare breakpoint list for batch fetching
        bp_list = []
        for _, row in breakpoints_df.iterrows():
            bp_list.append({
                'chromosome': str(row['chromosome']),
                'position': int(row['position'])
            })
        
        # Fetch sequences
        sequences = self.sequence_fetcher.fetch_sequences_batch(bp_list, window=sequence_window)
        
        # Merge sequences with breakpoint data
        result_df = breakpoints_df.copy()
        
        # Add sequence data
        result_df['sequence'] = [s.get('full_sequence', '') for s in sequences]
        result_df['sequence_start'] = [s.get('sequence_start', 0) for s in sequences]
        result_df['sequence_end'] = [s.get('sequence_end', 0) for s in sequences]
        result_df['upstream_sequence'] = [s.get('upstream_sequence', '') for s in sequences]
        result_df['downstream_sequence'] = [s.get('downstream_sequence', '') for s in sequences]
        result_df['breakpoint_in_sequence'] = [s.get('breakpoint_in_sequence', 0) for s in sequences]
        result_df['sequence_length'] = [s.get('sequence_length', 0) for s in sequences]
        
        successful = sum(1 for s in sequences if s.get('full_sequence'))
        logger.info(f"Successfully extracted sequences for {successful}/{len(breakpoints_df)} breakpoints")
        
        return result_df
    
    def analyze_breakpoint_sites(self, breakpoints_df: pd.DataFrame) -> pd.DataFrame:
        """
        Analyze exact breakpoint sites with sequence context
        
        Args:
            breakpoints_df: DataFrame with breakpoint data (should include sequences)
        
        Returns:
            DataFrame with breakpoint site analysis
        """
        logger.info("Analyzing breakpoint sites")
        
        if breakpoints_df.empty or 'sequence' not in breakpoints_df.columns:
            logger.warning("No sequence data available for breakpoint site analysis")
            return pd.DataFrame()
        
        site_analysis = []
        
        for chrom, group in tqdm(breakpoints_df.groupby('chromosome'), 
                                desc="Analyzing sites"):
            for gene, gene_group in group.groupby('gene'):
                positions = gene_group['position'].values
                
                # Group by exact position or very close positions
                position_groups = {}
                for pos in positions:
                    # Round to nearest 10bp for grouping
                    rounded_pos = (pos // 10) * 10
                    if rounded_pos not in position_groups:
                        position_groups[rounded_pos] = []
                    position_groups[rounded_pos].append(pos)
                
                for rounded_pos, pos_list in position_groups.items():
                    # Get representative sequence (first one with sequence data)
                    representative = gene_group[gene_group['position'].isin(pos_list)].iloc[0]
                    
                    site_analysis.append({
                        'chromosome': chrom,
                        'gene': gene,
                        'breakpoint_position': int(np.mean(pos_list)),
                        'breakpoint_count': len(pos_list),
                        'position_range': f"{int(min(pos_list))}-{int(max(pos_list))}",
                        'sequence': representative.get('sequence', ''),
                        'sequence_length': representative.get('sequence_length', 0),
                        'breakpoint_in_sequence': representative.get('breakpoint_in_sequence', 0),
                        'unique_positions': len(set(pos_list))
                    })
        
        site_df = pd.DataFrame(site_analysis)
        site_df = site_df.sort_values('breakpoint_count', ascending=False)
        
        logger.info(f"Analyzed {len(site_df)} unique breakpoint sites")
        
        return site_df

