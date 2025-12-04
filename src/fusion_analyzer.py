"""
Fusion sequence analyzer for BCR-ABL and other translocations
"""
import pandas as pd
import numpy as np
from typing import Dict, List, Tuple, Optional
from collections import Counter
from tqdm import tqdm
import logging

from src.logger_config import setup_logger
from src.sequence_fetcher import SequenceFetcher

logger = setup_logger(__name__)


class FusionAnalyzer:
    """Analyzer for fusion junction sequences"""
    
    def __init__(self, sequence_fetcher: SequenceFetcher):
        """
        Initialize Fusion Analyzer
        
        Args:
            sequence_fetcher: Sequence fetcher instance
        """
        self.sequence_fetcher = sequence_fetcher
        logger.info("Initialized FusionAnalyzer")
    
    def create_fusion_sequences(self, breakpoints_df: pd.DataFrame,
                               gene1: str = "BCR", gene2: str = "ABL1",
                               window: int = 500) -> pd.DataFrame:
        """
        Create fusion junction sequences from breakpoint pairs
        
        Args:
            breakpoints_df: DataFrame with breakpoint data
            gene1: First gene in fusion (e.g., BCR)
            gene2: Second gene in fusion (e.g., ABL1)
            window: Window size around breakpoint (default 500bp)
        
        Returns:
            DataFrame with fusion sequences
        """
        logger.info(f"Creating fusion sequences for {gene1}-{gene2}")
        
        # Filter for the two genes
        gene1_bps = breakpoints_df[breakpoints_df['gene'] == gene1].copy()
        gene2_bps = breakpoints_df[breakpoints_df['gene'] == gene2].copy()
        
        if gene1_bps.empty or gene2_bps.empty:
            logger.warning(f"Insufficient breakpoints for {gene1}-{gene2} fusion")
            return pd.DataFrame()
        
        logger.info(f"Found {len(gene1_bps)} {gene1} breakpoints and {len(gene2_bps)} {gene2} breakpoints")
        
        # Check if we have translocation_id for pairing
        has_translocation_id = 'translocation_id' in breakpoints_df.columns
        
        if has_translocation_id:
            # Pair breakpoints by translocation_id (correct approach)
            logger.info("Pairing breakpoints by translocation_id")
            
            # Group by translocation_id
            gene1_by_id = gene1_bps.set_index('translocation_id') if 'translocation_id' in gene1_bps.columns else None
            gene2_by_id = gene2_bps.set_index('translocation_id') if 'translocation_id' in gene2_bps.columns else None
            
            if gene1_by_id is not None and gene2_by_id is not None:
                # Find translocation_ids that have both genes
                common_ids = set(gene1_by_id.index) & set(gene2_by_id.index)
                logger.info(f"Found {len(common_ids)} translocations with both {gene1} and {gene2} breakpoints")
                
                if not common_ids:
                    logger.warning(f"No paired breakpoints found. Check if translocation_id is correctly assigned.")
                    # Fall back to sequential pairing if translocation_ids don't match
                    has_translocation_id = False
                else:
                    fusions = []
                    for trans_id in tqdm(sorted(common_ids), desc=f"Creating {gene1}-{gene2} fusions"):
                        bp1_row = gene1_by_id.loc[trans_id]
                        bp2_row = gene2_by_id.loc[trans_id]
                        
                        # Handle case where there might be multiple breakpoints per translocation_id
                        # If it's a DataFrame (multiple rows), take the first; if Series, use it directly
                        if isinstance(bp1_row, pd.DataFrame):
                            bp1 = bp1_row.iloc[0]
                        else:
                            bp1 = bp1_row
                            
                        if isinstance(bp2_row, pd.DataFrame):
                            bp2 = bp2_row.iloc[0]
                        else:
                            bp2 = bp2_row
                        
                        try:
                            # Get sequences around each breakpoint
                            seq1_data = self.sequence_fetcher.fetch_breakpoint_sequence(
                                str(bp1['chromosome']),
                                int(bp1['position']),
                                window=window
                            )
                            
                            seq2_data = self.sequence_fetcher.fetch_breakpoint_sequence(
                                str(bp2['chromosome']),
                                int(bp2['position']),
                                window=window
                            )
                            
                            if not seq1_data.get('full_sequence') or not seq2_data.get('full_sequence'):
                                continue
                            
                            seq1 = seq1_data['full_sequence']
                            seq2 = seq2_data['full_sequence']
                            bp1_pos_in_seq = seq1_data.get('breakpoint_in_sequence', len(seq1) // 2)
                            bp2_pos_in_seq = seq2_data.get('breakpoint_in_sequence', len(seq2) // 2)
                            
                            # Create fusion sequence: upstream of gene1 breakpoint + downstream of gene2 breakpoint
                            # For BCR-ABL: BCR upstream (5') + ABL1 downstream (3')
                            fusion_upstream = seq1[:bp1_pos_in_seq]  # BCR upstream
                            fusion_downstream = seq2[bp2_pos_in_seq:]  # ABL1 downstream
                            fusion_sequence = fusion_upstream + fusion_downstream
                            
                            fusion = {
                                'fusion_id': f"{gene1}_{gene2}_{trans_id}",
                                'translocation_id': trans_id,
                                'gene1': gene1,
                                'gene2': gene2,
                                'gene1_chromosome': bp1['chromosome'],
                                'gene2_chromosome': bp2['chromosome'],
                                'gene1_position': int(bp1['position']),
                                'gene2_position': int(bp2['position']),
                                'gene1_sequence': seq1,
                                'gene2_sequence': seq2,
                                'fusion_sequence': fusion_sequence,
                                'fusion_length': len(fusion_sequence),
                                'breakpoint_in_fusion': len(fusion_upstream),  # Where the breakpoint is
                                'gene1_breakpoint_in_seq': bp1_pos_in_seq,
                                'gene2_breakpoint_in_seq': bp2_pos_in_seq,
                                'upstream_length': len(fusion_upstream),
                                'downstream_length': len(fusion_downstream)
                            }
                            
                            fusions.append(fusion)
                            
                        except Exception as e:
                            logger.warning(f"Error creating fusion for translocation {trans_id}: {e}")
                            continue
                    
                    fusion_df = pd.DataFrame(fusions)
                    logger.info(f"Created {len(fusion_df)} fusion sequences (one per translocation)")
                    return fusion_df
        
        # Fallback: If no translocation_id or pairing failed, create sequential pairs
        # This is less ideal but handles cases where pairing info is missing
        if not has_translocation_id:
            logger.warning("No translocation_id found. Creating sequential pairs (may not reflect actual relationships)")
            fusions = []
            
            # Pair breakpoints sequentially (first BCR with first ABL1, etc.)
            min_count = min(len(gene1_bps), len(gene2_bps))
            for i in tqdm(range(min_count), desc=f"Creating {gene1}-{gene2} fusions (sequential)"):
                bp1 = gene1_bps.iloc[i]
                bp2 = gene2_bps.iloc[i]
                
                try:
                    # Get sequences around each breakpoint
                    seq1_data = self.sequence_fetcher.fetch_breakpoint_sequence(
                        str(bp1['chromosome']),
                        int(bp1['position']),
                        window=window
                    )
                    
                    seq2_data = self.sequence_fetcher.fetch_breakpoint_sequence(
                        str(bp2['chromosome']),
                        int(bp2['position']),
                        window=window
                    )
                    
                    if not seq1_data.get('full_sequence') or not seq2_data.get('full_sequence'):
                        continue
                    
                    seq1 = seq1_data['full_sequence']
                    seq2 = seq2_data['full_sequence']
                    bp1_pos_in_seq = seq1_data.get('breakpoint_in_sequence', len(seq1) // 2)
                    bp2_pos_in_seq = seq2_data.get('breakpoint_in_sequence', len(seq2) // 2)
                    
                    # Create fusion sequence: upstream of gene1 breakpoint + downstream of gene2 breakpoint
                    # For BCR-ABL: BCR upstream (5') + ABL1 downstream (3')
                    fusion_upstream = seq1[:bp1_pos_in_seq]  # BCR upstream
                    fusion_downstream = seq2[bp2_pos_in_seq:]  # ABL1 downstream
                    fusion_sequence = fusion_upstream + fusion_downstream
                    
                    fusion = {
                        'fusion_id': f"{gene1}_{gene2}_{i}",
                        'gene1': gene1,
                        'gene2': gene2,
                        'gene1_chromosome': bp1['chromosome'],
                        'gene2_chromosome': bp2['chromosome'],
                        'gene1_position': int(bp1['position']),
                        'gene2_position': int(bp2['position']),
                        'gene1_sequence': seq1,
                        'gene2_sequence': seq2,
                        'fusion_sequence': fusion_sequence,
                        'fusion_length': len(fusion_sequence),
                        'breakpoint_in_fusion': len(fusion_upstream),  # Where the breakpoint is
                        'gene1_breakpoint_in_seq': bp1_pos_in_seq,
                        'gene2_breakpoint_in_seq': bp2_pos_in_seq,
                        'upstream_length': len(fusion_upstream),
                        'downstream_length': len(fusion_downstream)
                    }
                    
                    fusions.append(fusion)
                    
                except Exception as e:
                    logger.warning(f"Error creating fusion {i}: {e}")
                    continue
            
            fusion_df = pd.DataFrame(fusions)
            logger.info(f"Created {len(fusion_df)} fusion sequences (sequential pairing)")
            return fusion_df
        
        # Should not reach here, but return empty if we do
        logger.error("Failed to create fusions")
        return pd.DataFrame()
        
        fusion_df = pd.DataFrame(fusions)
        logger.info(f"Created {len(fusion_df)} fusion sequences")
        
        return fusion_df
    
    def find_dominant_breakpoint_sites(self, breakpoints_df: pd.DataFrame,
                                      window: int = 50) -> pd.DataFrame:
        """
        Find dominant breakpoint sites by clustering nearby breakpoints
        
        Args:
            breakpoints_df: DataFrame with breakpoint data
            window: Window size for clustering (bp)
        
        Returns:
            DataFrame with dominant breakpoint sites
        """
        logger.info(f"Finding dominant breakpoint sites (window: {window}bp)")
        
        dominant_sites = []
        
        for gene, group in breakpoints_df.groupby('gene'):
            positions = sorted(group['position'].values)
            
            # Cluster positions within window
            clusters = []
            current_cluster = [positions[0]]
            
            for pos in positions[1:]:
                if pos - current_cluster[-1] <= window:
                    current_cluster.append(pos)
                else:
                    if len(current_cluster) >= 1:
                        clusters.append(current_cluster)
                    current_cluster = [pos]
            
            if len(current_cluster) >= 1:
                clusters.append(current_cluster)
            
            # Create dominant site records
            for cluster in clusters:
                dominant_sites.append({
                    'gene': gene,
                    'chromosome': group.iloc[0]['chromosome'],
                    'breakpoint_site': int(np.median(cluster)),
                    'breakpoint_count': len(cluster),
                    'position_range': f"{min(cluster)}-{max(cluster)}",
                    'unique_positions': len(set(cluster)),
                    'mean_position': float(np.mean(cluster)),
                    'std_position': float(np.std(cluster)) if len(cluster) > 1 else 0.0
                })
        
        sites_df = pd.DataFrame(dominant_sites)
        sites_df = sites_df.sort_values('breakpoint_count', ascending=False)
        
        logger.info(f"Identified {len(sites_df)} dominant breakpoint sites")
        
        return sites_df
    
    def analyze_fusion_spectrum(self, fusion_df: pd.DataFrame,
                               sequence_similarity_threshold: int = 10) -> Dict:
        """
        Analyze the spectrum of fusion sequences to determine if there's a dominant one
        
        Args:
            fusion_df: DataFrame with fusion sequences
            sequence_similarity_threshold: Threshold for considering sequences similar (bp)
        
        Returns:
            Dictionary with spectrum analysis
        """
        logger.info("Analyzing fusion sequence spectrum")
        
        if fusion_df.empty:
            return {}
        
        # Group fusions by breakpoint positions (within threshold)
        fusion_groups = []
        
        for _, fusion in fusion_df.iterrows():
            bp1_pos = fusion['gene1_position']
            bp2_pos = fusion['gene2_position']
            
            # Find if this fusion matches an existing group
            matched = False
            for group in fusion_groups:
                # Check if breakpoints are within threshold
                if (abs(group['gene1_position'] - bp1_pos) <= sequence_similarity_threshold and
                    abs(group['gene2_position'] - bp2_pos) <= sequence_similarity_threshold):
                    group['count'] += 1
                    group['fusions'].append(fusion.to_dict())
                    matched = True
                    break
            
            if not matched:
                fusion_groups.append({
                    'gene1_position': bp1_pos,
                    'gene2_position': bp2_pos,
                    'count': 1,
                    'fusions': [fusion.to_dict()],
                    'representative_fusion': fusion.to_dict()
                })
        
        # Sort by count
        fusion_groups.sort(key=lambda x: x['count'], reverse=True)
        
        # Analyze spectrum
        total_fusions = len(fusion_df)
        dominant_fusion = fusion_groups[0] if fusion_groups else None
        
        spectrum_analysis = {
            'total_fusions': total_fusions,
            'unique_fusion_sites': len(fusion_groups),
            'dominant_fusion': {
                'gene1_position': dominant_fusion['gene1_position'] if dominant_fusion else None,
                'gene2_position': dominant_fusion['gene2_position'] if dominant_fusion else None,
                'count': dominant_fusion['count'] if dominant_fusion else 0,
                'percentage': (dominant_fusion['count'] / total_fusions * 100) if dominant_fusion else 0,
                'representative_sequence': dominant_fusion['representative_fusion'].get('fusion_sequence') if dominant_fusion else None,
                'breakpoint_in_sequence': dominant_fusion['representative_fusion'].get('breakpoint_in_fusion') if dominant_fusion else None
            } if dominant_fusion else {},
            'fusion_distribution': [
                {
                    'rank': i + 1,
                    'gene1_position': group['gene1_position'],
                    'gene2_position': group['gene2_position'],
                    'count': group['count'],
                    'percentage': group['count'] / total_fusions * 100
                }
                for i, group in enumerate(fusion_groups[:10])  # Top 10
            ],
            'is_dominant': dominant_fusion['count'] / total_fusions > 0.5 if dominant_fusion and total_fusions > 0 else False,
            'spectrum_diversity': len(fusion_groups) / total_fusions if total_fusions > 0 else 0
        }
        
        logger.info(f"Spectrum analysis: {len(fusion_groups)} unique sites, "
                   f"dominant has {spectrum_analysis['dominant_fusion'].get('count', 0)}/{total_fusions} "
                   f"({spectrum_analysis['dominant_fusion'].get('percentage', 0):.1f}%)")
        
        return spectrum_analysis

