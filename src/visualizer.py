"""
Visualization module for chromosomal translocation data
"""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from typing import Dict, Optional
import logging

from src.logger_config import setup_logger

logger = setup_logger(__name__)

# Set style
sns.set_style("whitegrid")
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300


class TranslocationVisualizer:
    """Visualizer for chromosomal translocation data"""
    
    def __init__(self, output_dir: Path):
        """
        Initialize visualizer
        
        Args:
            output_dir: Directory to save figures
        """
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        logger.info(f"Initialized TranslocationVisualizer (output: {output_dir})")
    
    def plot_breakpoint_distribution(self, breakpoints_df: pd.DataFrame, 
                                    title: str = "Breakpoint Distribution",
                                    save_name: str = "breakpoint_distribution.png"):
        """
        Plot distribution of breakpoint positions
        
        Args:
            breakpoints_df: DataFrame with breakpoint coordinates
            title: Plot title
            save_name: Filename to save figure
        """
        logger.info("Creating breakpoint distribution plot")
        
        if breakpoints_df.empty:
            logger.warning("No breakpoints to plot")
            return
        
        fig, axes = plt.subplots(2, 1, figsize=(14, 10))
        
        # Plot 1: Histogram of all breakpoints
        ax1 = axes[0]
        if 'position' in breakpoints_df:
            ax1.hist(breakpoints_df['position'], bins=50, edgecolor='black', alpha=0.7)
            ax1.set_xlabel('Genomic Position (bp)', fontsize=12)
            ax1.set_ylabel('Frequency', fontsize=12)
            ax1.set_title(f'{title} - All Chromosomes', fontsize=14, fontweight='bold')
            ax1.grid(True, alpha=0.3)
        
        # Plot 2: Distribution by chromosome
        ax2 = axes[1]
        if 'chromosome' in breakpoints_df and 'position' in breakpoints_df:
            for chrom in breakpoints_df['chromosome'].unique():
                chrom_data = breakpoints_df[breakpoints_df['chromosome'] == chrom]
                ax2.hist(chrom_data['position'], bins=30, alpha=0.6, 
                        label=f'Chr {chrom}', edgecolor='black')
            ax2.set_xlabel('Genomic Position (bp)', fontsize=12)
            ax2.set_ylabel('Frequency', fontsize=12)
            ax2.set_title(f'{title} - By Chromosome', fontsize=14, fontweight='bold')
            ax2.legend()
            ax2.grid(True, alpha=0.3)
        
        plt.tight_layout()
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved breakpoint distribution plot to {save_path}")
    
    def plot_hotspots(self, hotspots_df: pd.DataFrame,
                     title: str = "Translocation Hotspots",
                     save_name: str = "hotspots.png"):
        """
        Plot translocation hotspots
        
        Args:
            hotspots_df: DataFrame with hotspot information
            title: Plot title
            save_name: Filename to save figure
        """
        logger.info("Creating hotspots plot")
        
        if hotspots_df.empty:
            logger.warning("No hotspots to plot")
            return
        
        fig, ax = plt.subplots(figsize=(14, 8))
        
        # Create a bar plot of hotspots by chromosome
        if 'chromosome' in hotspots_df and 'breakpoint_count' in hotspots_df:
            hotspot_summary = hotspots_df.groupby('chromosome')['breakpoint_count'].sum().sort_values(ascending=False)
            
            bars = ax.bar(range(len(hotspot_summary)), hotspot_summary.values, 
                         color='steelblue', edgecolor='black', alpha=0.7)
            ax.set_xticks(range(len(hotspot_summary)))
            ax.set_xticklabels([f'Chr {c}' for c in hotspot_summary.index], rotation=45, ha='right')
            ax.set_xlabel('Chromosome', fontsize=12)
            ax.set_ylabel('Total Breakpoints in Hotspots', fontsize=12)
            ax.set_title(title, fontsize=14, fontweight='bold')
            ax.grid(True, alpha=0.3, axis='y')
            
            # Add value labels on bars
            for bar in bars:
                height = bar.get_height()
                ax.text(bar.get_x() + bar.get_width()/2., height,
                       f'{int(height)}', ha='center', va='bottom')
        
        plt.tight_layout()
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved hotspots plot to {save_path}")
    
    def plot_dominant_positions(self, dominant_df: pd.DataFrame,
                               title: str = "Dominant Translocation Positions",
                               save_name: str = "dominant_positions.png",
                               top_n: int = 20):
        """
        Plot dominant translocation positions
        
        Args:
            dominant_df: DataFrame with dominant positions
            title: Plot title
            save_name: Filename to save figure
            top_n: Number of top positions to display
        """
        logger.info(f"Creating dominant positions plot (top {top_n})")
        
        if dominant_df.empty:
            logger.warning("No dominant positions to plot")
            return
        
        # Get top N positions
        top_positions = dominant_df.head(top_n)
        
        fig, ax = plt.subplots(figsize=(14, 10))
        
        # Create horizontal bar plot
        y_pos = np.arange(len(top_positions))
        bars = ax.barh(y_pos, top_positions['breakpoint_count'], 
                      color='crimson', edgecolor='black', alpha=0.7)
        
        # Create labels
        labels = [f"Chr {row['chromosome']}: {row['window_start']:,}-{row['window_end']:,}" 
                 for _, row in top_positions.iterrows()]
        
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels, fontsize=10)
        ax.set_xlabel('Number of Breakpoints', fontsize=12)
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3, axis='x')
        
        # Add value labels
        for i, bar in enumerate(bars):
            width = bar.get_width()
            ax.text(width, bar.get_y() + bar.get_height()/2.,
                   f'{int(width)}', ha='left', va='center', fontweight='bold')
        
        plt.tight_layout()
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved dominant positions plot to {save_path}")
    
    def plot_diversity_metrics(self, diversity_results: Dict,
                              title: str = "Diversity Metrics",
                              save_name: str = "diversity_metrics.png"):
        """
        Plot diversity metrics
        
        Args:
            diversity_results: Dictionary with diversity metrics
            title: Plot title
            save_name: Filename to save figure
        """
        logger.info("Creating diversity metrics plot")
        
        if not diversity_results:
            logger.warning("No diversity metrics to plot")
            return
        
        fig, axes = plt.subplots(1, 2, figsize=(14, 6))
        
        # Plot 1: Overall diversity metrics
        ax1 = axes[0]
        metrics = {}
        if 'shannon_diversity' in diversity_results:
            metrics['Shannon Diversity'] = diversity_results['shannon_diversity']
        if 'simpson_diversity' in diversity_results:
            metrics['Simpson Diversity'] = diversity_results['simpson_diversity']
        if 'positional_std' in diversity_results:
            metrics['Positional Std Dev'] = diversity_results['positional_std']
        
        if metrics:
            bars = ax1.bar(range(len(metrics)), list(metrics.values()), 
                          color='teal', edgecolor='black', alpha=0.7)
            ax1.set_xticks(range(len(metrics)))
            ax1.set_xticklabels(list(metrics.keys()), rotation=45, ha='right')
            ax1.set_ylabel('Value', fontsize=12)
            ax1.set_title('Overall Diversity Metrics', fontsize=12, fontweight='bold')
            ax1.grid(True, alpha=0.3, axis='y')
            
            for bar in bars:
                height = bar.get_height()
                ax1.text(bar.get_x() + bar.get_width()/2., height,
                        f'{height:.3f}', ha='center', va='bottom')
        
        # Plot 2: Diversity by chromosome
        ax2 = axes[1]
        if 'by_chromosome' in diversity_results:
            chrom_data = diversity_results['by_chromosome']
            chromosomes = list(chrom_data.keys())
            counts = [chrom_data[c]['count'] for c in chromosomes]
            
            bars = ax2.bar(range(len(chromosomes)), counts, 
                          color='orange', edgecolor='black', alpha=0.7)
            ax2.set_xticks(range(len(chromosomes)))
            ax2.set_xticklabels([f'Chr {c}' for c in chromosomes], rotation=45, ha='right')
            ax2.set_ylabel('Breakpoint Count', fontsize=12)
            ax2.set_title('Breakpoints by Chromosome', fontsize=12, fontweight='bold')
            ax2.grid(True, alpha=0.3, axis='y')
            
            for bar in bars:
                height = bar.get_height()
                ax2.text(bar.get_x() + bar.get_width()/2., height,
                        f'{int(height)}', ha='center', va='bottom')
        
        plt.tight_layout()
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved diversity metrics plot to {save_path}")
    
    def plot_gene_distribution(self, breakpoints_df: pd.DataFrame,
                              title: str = "Gene Distribution",
                              save_name: str = "gene_distribution.png",
                              top_n: int = 15):
        """
        Plot distribution of breakpoints by gene
        
        Args:
            breakpoints_df: DataFrame with breakpoint data
            title: Plot title
            save_name: Filename to save figure
            top_n: Number of top genes to display
        """
        logger.info(f"Creating gene distribution plot (top {top_n})")
        
        if breakpoints_df.empty or 'gene' not in breakpoints_df:
            logger.warning("No gene data to plot")
            return
        
        gene_counts = breakpoints_df['gene'].value_counts().head(top_n)
        
        fig, ax = plt.subplots(figsize=(12, 8))
        
        bars = ax.barh(range(len(gene_counts)), gene_counts.values,
                      color='purple', edgecolor='black', alpha=0.7)
        
        ax.set_yticks(range(len(gene_counts)))
        ax.set_yticklabels(gene_counts.index, fontsize=10)
        ax.set_xlabel('Number of Breakpoints', fontsize=12)
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3, axis='x')
        
        for i, bar in enumerate(bars):
            width = bar.get_width()
            ax.text(width, bar.get_y() + bar.get_height()/2.,
                   f'{int(width)}', ha='left', va='center', fontweight='bold')
        
        plt.tight_layout()
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved gene distribution plot to {save_path}")
    
    def plot_breakpoint_sites(self, site_analysis_df: pd.DataFrame,
                              title: str = "Breakpoint Sites with Sequence Context",
                              save_name: str = "breakpoint_sites.png",
                              top_n: int = 10):
        """
        Plot breakpoint sites showing exact positions and data point contributions
        
        Args:
            site_analysis_df: DataFrame with breakpoint site analysis
            title: Plot title
            save_name: Filename to save figure
            top_n: Number of top sites to display
        """
        logger.info(f"Creating breakpoint sites plot (top {top_n})")
        
        if site_analysis_df.empty:
            logger.warning("No breakpoint sites to plot")
            return
        
        top_sites = site_analysis_df.head(top_n)
        
        fig, axes = plt.subplots(2, 1, figsize=(16, 12))
        
        # Plot 1: Breakpoint positions with counts
        ax1 = axes[0]
        y_pos = np.arange(len(top_sites))
        
        # Create labels with chromosome, gene, position, and count
        labels = []
        for _, row in top_sites.iterrows():
            label = f"Chr{row['chromosome']} {row['gene']}\n{row['breakpoint_position']:,}\n({row['breakpoint_count']} breakpoints)"
            labels.append(label)
        
        bars = ax1.barh(y_pos, top_sites['breakpoint_count'], 
                       color='steelblue', edgecolor='black', alpha=0.7)
        
        ax1.set_yticks(y_pos)
        ax1.set_yticklabels(labels, fontsize=9)
        ax1.set_xlabel('Number of Breakpoints (Data Points)', fontsize=12, fontweight='bold')
        ax1.set_title(f'{title} - Top {top_n} Sites', fontsize=14, fontweight='bold')
        ax1.grid(True, alpha=0.3, axis='x')
        
        # Add value labels on bars
        for i, bar in enumerate(bars):
            width = bar.get_width()
            ax1.text(width, bar.get_y() + bar.get_height()/2.,
                    f'{int(width)}', ha='left', va='center', 
                    fontweight='bold', fontsize=10)
        
        # Plot 2: Position distribution with sequence context indicator
        ax2 = axes[1]
        
        # Create scatter plot showing position and count
        for idx, (_, row) in enumerate(top_sites.iterrows()):
            x = row['breakpoint_position']
            y = row['breakpoint_count']
            size = row['breakpoint_count'] * 20  # Size proportional to count
            
            ax2.scatter(x, y, s=size, alpha=0.6, 
                       label=f"Chr{row['chromosome']} {row['gene']}" if idx < 5 else "",
                       edgecolors='black', linewidth=1)
            
            # Add annotation with count
            ax2.annotate(f"{int(y)}", (x, y), 
                        textcoords="offset points", xytext=(0,10), 
                        ha='center', fontsize=8, fontweight='bold')
        
        ax2.set_xlabel('Genomic Position (bp)', fontsize=12, fontweight='bold')
        ax2.set_ylabel('Number of Data Points', fontsize=12, fontweight='bold')
        ax2.set_title('Breakpoint Position Distribution', fontsize=12, fontweight='bold')
        ax2.grid(True, alpha=0.3)
        if len(top_sites) <= 5:
            ax2.legend()
        
        plt.tight_layout()
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved breakpoint sites plot to {save_path}")
    
    def plot_sequence_context(self, breakpoints_df: pd.DataFrame,
                              title: str = "Sequence Context Around Breakpoints",
                              save_name: str = "sequence_context.png",
                              top_n: int = 5):
        """
        Plot sequence context around breakpoint sites
        
        Args:
            breakpoints_df: DataFrame with breakpoint and sequence data
            title: Plot title
            save_name: Filename to save figure
            top_n: Number of top breakpoints to show sequences for
        """
        logger.info(f"Creating sequence context plot (top {top_n})")
        
        if breakpoints_df.empty or 'sequence' not in breakpoints_df.columns:
            logger.warning("No sequence data available for plotting")
            return
        
        # Get top breakpoints by count (if available) or just top N
        if 'breakpoint_count' in breakpoints_df.columns:
            top_bps = breakpoints_df.nlargest(top_n, 'breakpoint_count')
        else:
            top_bps = breakpoints_df.head(top_n)
        
        n_plots = len(top_bps)
        if n_plots == 0:
            logger.warning("No breakpoints to plot")
            return
        
        fig, axes = plt.subplots(n_plots, 1, figsize=(16, 3 * n_plots))
        if n_plots == 1:
            axes = [axes]
        
        for idx, (_, row) in enumerate(top_bps.iterrows()):
            ax = axes[idx]
            
            sequence = row.get('sequence', '')
            bp_in_seq = row.get('breakpoint_in_sequence', len(sequence) // 2)
            
            if not sequence:
                ax.text(0.5, 0.5, 'No sequence data', 
                       ha='center', va='center', transform=ax.transAxes)
                continue
            
            # Create sequence visualization
            seq_len = len(sequence)
            x_positions = np.arange(seq_len)
            
            # Color code bases
            colors = {'A': 'red', 'T': 'blue', 'C': 'green', 'G': 'orange'}
            base_colors = [colors.get(base, 'gray') for base in sequence]
            
            # Plot sequence as colored bars
            for i, (pos, base, color) in enumerate(zip(x_positions, sequence, base_colors)):
                ax.bar(pos, 1, color=color, alpha=0.7, width=0.8)
            
            # Mark breakpoint position
            ax.axvline(x=bp_in_seq, color='black', linewidth=3, linestyle='--', 
                      label='Breakpoint', zorder=10)
            
            # Add labels
            chrom = row.get('chromosome', '?')
            gene = row.get('gene', '?')
            pos = row.get('position', row.get('breakpoint_position', '?'))
            count = row.get('breakpoint_count', 1)
            
            ax.set_title(f'Chr{chrom} {gene} - Position {pos:,} ({count} data points)', 
                        fontsize=11, fontweight='bold')
            ax.set_xlabel('Sequence Position (bp)', fontsize=10)
            ax.set_ylabel('Base', fontsize=10)
            ax.set_ylim(0, 1.2)
            ax.set_xlim(-10, seq_len + 10)
            
            # Add base labels every 50bp
            tick_positions = list(range(0, seq_len, 50))
            tick_labels = [str(i) for i in tick_positions]
            ax.set_xticks(tick_positions)
            ax.set_xticklabels(tick_labels, rotation=0, fontsize=8)
            
            # Add legend for bases
            if idx == 0:
                from matplotlib.patches import Patch
                legend_elements = [
                    Patch(facecolor='red', label='A'),
                    Patch(facecolor='blue', label='T'),
                    Patch(facecolor='green', label='C'),
                    Patch(facecolor='orange', label='G'),
                    plt.Line2D([0], [0], color='black', linestyle='--', linewidth=2, label='Breakpoint')
                ]
                ax.legend(handles=legend_elements, loc='upper right', fontsize=8)
        
        plt.suptitle(title, fontsize=14, fontweight='bold', y=0.995)
        plt.tight_layout(rect=[0, 0, 1, 0.99])
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved sequence context plot to {save_path}")
    
    def plot_data_point_contributions(self, breakpoints_df: pd.DataFrame,
                                     title: str = "Data Point Contributions by Site",
                                     save_name: str = "data_point_contributions.png"):
        """
        Create comprehensive visualization showing data point contributions
        
        Args:
            breakpoints_df: DataFrame with breakpoint data
            title: Plot title
            save_name: Filename to save figure
        """
        logger.info("Creating data point contributions visualization")
        
        if breakpoints_df.empty:
            logger.warning("No breakpoint data to plot")
            return
        
        fig, axes = plt.subplots(2, 2, figsize=(16, 12))
        
        # Plot 1: Total data points by chromosome
        ax1 = axes[0, 0]
        if 'chromosome' in breakpoints_df.columns:
            chrom_counts = breakpoints_df['chromosome'].value_counts().sort_index()
            bars = ax1.bar(range(len(chrom_counts)), chrom_counts.values,
                          color='steelblue', edgecolor='black', alpha=0.7)
            ax1.set_xticks(range(len(chrom_counts)))
            ax1.set_xticklabels([f'Chr{c}' for c in chrom_counts.index], rotation=45)
            ax1.set_ylabel('Number of Data Points', fontsize=11, fontweight='bold')
            ax1.set_title('Total Data Points by Chromosome', fontsize=12, fontweight='bold')
            ax1.grid(True, alpha=0.3, axis='y')
            for bar in bars:
                height = bar.get_height()
                ax1.text(bar.get_x() + bar.get_width()/2., height,
                        f'{int(height)}', ha='center', va='bottom', fontweight='bold')
        
        # Plot 2: Data points by gene
        ax2 = axes[0, 1]
        if 'gene' in breakpoints_df.columns:
            gene_counts = breakpoints_df['gene'].value_counts().head(10)
            bars = ax2.barh(range(len(gene_counts)), gene_counts.values,
                           color='crimson', edgecolor='black', alpha=0.7)
            ax2.set_yticks(range(len(gene_counts)))
            ax2.set_yticklabels(gene_counts.index, fontsize=9)
            ax2.set_xlabel('Number of Data Points', fontsize=11, fontweight='bold')
            ax2.set_title('Data Points by Gene (Top 10)', fontsize=12, fontweight='bold')
            ax2.grid(True, alpha=0.3, axis='x')
            for i, bar in enumerate(bars):
                width = bar.get_width()
                ax2.text(width, bar.get_y() + bar.get_height()/2.,
                        f'{int(width)}', ha='left', va='center', fontweight='bold')
        
        # Plot 3: Position distribution with density
        ax3 = axes[1, 0]
        if 'position' in breakpoints_df.columns:
            positions = breakpoints_df['position'].values
            ax3.hist(positions, bins=50, edgecolor='black', alpha=0.7, color='teal')
            ax3.set_xlabel('Genomic Position (bp)', fontsize=11, fontweight='bold')
            ax3.set_ylabel('Number of Data Points', fontsize=11, fontweight='bold')
            ax3.set_title(f'Position Distribution (Total: {len(breakpoints_df)} data points)', 
                         fontsize=12, fontweight='bold')
            ax3.grid(True, alpha=0.3, axis='y')
        
        # Plot 4: Summary statistics
        ax4 = axes[1, 1]
        ax4.axis('off')
        
        total_points = len(breakpoints_df)
        unique_chroms = breakpoints_df['chromosome'].nunique() if 'chromosome' in breakpoints_df else 0
        unique_genes = breakpoints_df['gene'].nunique() if 'gene' in breakpoints_df else 0
        unique_positions = breakpoints_df['position'].nunique() if 'position' in breakpoints_df else 0
        
        stats_text = f"""
        DATA POINT SUMMARY
        
        Total Data Points: {total_points:,}
        Unique Chromosomes: {unique_chroms}
        Unique Genes: {unique_genes}
        Unique Positions: {unique_positions:,}
        
        Average Points per Position: {total_points/unique_positions:.1f}
        """
        
        if 'cancer_type' in breakpoints_df:
            cancer_counts = breakpoints_df['cancer_type'].value_counts()
            stats_text += f"\n\nBy Cancer Type:\n"
            for ct, count in cancer_counts.items():
                stats_text += f"  {ct}: {count}\n"
        
        ax4.text(0.1, 0.5, stats_text, fontsize=11, family='monospace',
                verticalalignment='center', fontweight='bold')
        
        plt.suptitle(title, fontsize=14, fontweight='bold')
        plt.tight_layout(rect=[0, 0, 1, 0.97])
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved data point contributions plot to {save_path}")
    
    def plot_fusion_spectrum(self, spectrum_analysis: Dict,
                            title: str = "BCR-ABL Fusion Breakpoint Spectrum",
                            save_name: str = "bcr_abl_fusion_spectrum.png"):
        """
        Plot the spectrum of BCR-ABL fusion breakpoints
        
        Args:
            spectrum_analysis: Dictionary with spectrum analysis results
            title: Plot title
            save_name: Filename to save figure
        """
        logger.info("Creating fusion spectrum visualization")
        
        if not spectrum_analysis:
            logger.warning("No spectrum analysis data available")
            return
        
        fig, axes = plt.subplots(2, 2, figsize=(16, 12))
        
        # Plot 1: Frequency distribution of fusion sites
        ax1 = axes[0, 0]
        fusion_dist = spectrum_analysis.get('fusion_distribution', [])
        if fusion_dist:
            ranks = [s['rank'] for s in fusion_dist[:20]]  # Top 20
            counts = [s['count'] for s in fusion_dist[:20]]
            percentages = [s['percentage'] for s in fusion_dist[:20]]
            
            bars = ax1.bar(ranks, counts, color='steelblue', edgecolor='black', alpha=0.7)
            ax1.set_xlabel('Fusion Site Rank', fontsize=12, fontweight='bold')
            ax1.set_ylabel('Number of Fusions', fontsize=12, fontweight='bold')
            ax1.set_title('Frequency Distribution of Fusion Sites (Top 20)', 
                         fontsize=12, fontweight='bold')
            ax1.grid(True, alpha=0.3, axis='y')
            
            # Add percentage labels
            for i, (bar, pct) in enumerate(zip(bars, percentages)):
                height = bar.get_height()
                ax1.text(bar.get_x() + bar.get_width()/2., height,
                        f'{int(height)}\n({pct:.1f}%)', 
                        ha='center', va='bottom', fontsize=8)
        
        # Plot 2: Cumulative distribution showing spectrum
        ax2 = axes[0, 1]
        if fusion_dist:
            cumulative = []
            total = spectrum_analysis.get('total_fusions', 1)
            cumsum = 0
            for site in fusion_dist:
                cumsum += site['count']
                cumulative.append(cumsum / total * 100)
            
            ax2.plot(range(1, len(cumulative) + 1), cumulative, 
                    marker='o', linewidth=2, markersize=4, color='crimson')
            ax2.axhline(y=50, color='gray', linestyle='--', linewidth=1, label='50% threshold')
            ax2.set_xlabel('Number of Unique Sites', fontsize=12, fontweight='bold')
            ax2.set_ylabel('Cumulative Percentage (%)', fontsize=12, fontweight='bold')
            ax2.set_title('Cumulative Distribution (Shows Spectrum Diversity)', 
                         fontsize=12, fontweight='bold')
            ax2.grid(True, alpha=0.3)
            ax2.legend()
            
            # Add annotation
            n_sites_50pct = next((i for i, pct in enumerate(cumulative) if pct >= 50), len(cumulative))
            ax2.annotate(f'{n_sites_50pct} sites needed\nfor 50% coverage',
                        xy=(n_sites_50pct, 50), xytext=(n_sites_50pct + 20, 60),
                        arrowprops=dict(arrowstyle='->', color='black'),
                        fontsize=10, fontweight='bold')
        
        # Plot 3: Breakpoint position distribution
        ax3 = axes[1, 0]
        if fusion_dist:
            bcr_positions = [s['gene1_position'] for s in fusion_dist]
            abl1_positions = [s['gene2_position'] for s in fusion_dist]
            
            ax3.scatter(bcr_positions, abl1_positions, 
                       s=50, alpha=0.6, c=range(len(bcr_positions)), 
                       cmap='viridis', edgecolors='black', linewidth=0.5)
            ax3.set_xlabel('BCR Breakpoint Position (Chr22)', fontsize=12, fontweight='bold')
            ax3.set_ylabel('ABL1 Breakpoint Position (Chr9)', fontsize=12, fontweight='bold')
            ax3.set_title('Breakpoint Position Distribution', fontsize=12, fontweight='bold')
            ax3.grid(True, alpha=0.3)
            
            # Highlight dominant
            if spectrum_analysis.get('dominant_fusion'):
                dom = spectrum_analysis['dominant_fusion']
                ax3.scatter([dom['gene1_position']], [dom['gene2_position']],
                           s=200, marker='*', color='red', edgecolors='black',
                           linewidth=2, label='Dominant Fusion', zorder=10)
                ax3.legend()
        
        # Plot 4: Summary statistics
        ax4 = axes[1, 1]
        ax4.axis('off')
        
        total = spectrum_analysis.get('total_fusions', 0)
        unique = spectrum_analysis.get('unique_fusion_sites', 0)
        is_dom = spectrum_analysis.get('is_dominant', False)
        diversity = spectrum_analysis.get('spectrum_diversity', 0)
        
        if spectrum_analysis.get('dominant_fusion'):
            dom = spectrum_analysis['dominant_fusion']
            dom_count = dom.get('count', 0)
            dom_pct = dom.get('percentage', 0)
        else:
            dom_count = 0
            dom_pct = 0
        
        summary_text = f"""
        BCR-ABL FUSION SPECTRUM ANALYSIS
        
        Total Fusions Analyzed: {total:,}
        Unique Fusion Sites: {unique:,}
        
        Diversity Metrics:
        • Spectrum Diversity: {diversity:.3f}
        • Single Dominant: {'YES' if is_dom else 'NO (SPECTRUM)'}
        
        Dominant Fusion:
        • Frequency: {dom_count} fusions ({dom_pct:.2f}%)
        • BCR Position: {spectrum_analysis.get('dominant_fusion', {}).get('gene1_position', 'N/A'):,}
        • ABL1 Position: {spectrum_analysis.get('dominant_fusion', {}).get('gene2_position', 'N/A'):,}
        
        Conclusion:
        {'Single dominant breakpoint' if is_dom else 'SPECTRUM of breakpoints'}
        """
        
        ax4.text(0.1, 0.5, summary_text, fontsize=11, family='monospace',
                verticalalignment='center', fontweight='bold',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
        
        plt.suptitle(title, fontsize=14, fontweight='bold')
        plt.tight_layout(rect=[0, 0, 1, 0.97])
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved fusion spectrum plot to {save_path}")
    
    def plot_breakpoint_distribution_comparison(self, breakpoints_df: pd.DataFrame,
                                               title: str = "BCR vs ABL1 Breakpoint Distribution",
                                               save_name: str = "breakpoint_distribution_comparison.png"):
        """
        Compare BCR and ABL1 breakpoint distributions
        
        Args:
            breakpoints_df: DataFrame with breakpoint data
            title: Plot title
            save_name: Filename to save figure
        """
        logger.info("Creating breakpoint distribution comparison")
        
        if breakpoints_df.empty:
            logger.warning("No breakpoint data to plot")
            return
        
        # Filter for BCR and ABL1
        bcr_bps = breakpoints_df[breakpoints_df['gene'] == 'BCR']
        abl1_bps = breakpoints_df[breakpoints_df['gene'] == 'ABL1']
        
        if bcr_bps.empty or abl1_bps.empty:
            logger.warning("Insufficient BCR or ABL1 breakpoints")
            return
        
        fig, axes = plt.subplots(2, 2, figsize=(16, 10))
        
        # Plot 1: Position histograms
        ax1 = axes[0, 0]
        ax1.hist(bcr_bps['position'], bins=30, alpha=0.6, label='BCR (Chr22)', 
                color='steelblue', edgecolor='black')
        ax1.set_xlabel('Genomic Position (bp)', fontsize=11, fontweight='bold')
        ax1.set_ylabel('Frequency', fontsize=11, fontweight='bold')
        ax1.set_title('BCR Breakpoint Distribution (Chr22)', fontsize=12, fontweight='bold')
        ax1.legend()
        ax1.grid(True, alpha=0.3, axis='y')
        
        ax2 = axes[0, 1]
        ax2.hist(abl1_bps['position'], bins=30, alpha=0.6, label='ABL1 (Chr9)', 
                color='crimson', edgecolor='black')
        ax2.set_xlabel('Genomic Position (bp)', fontsize=11, fontweight='bold')
        ax2.set_ylabel('Frequency', fontsize=11, fontweight='bold')
        ax2.set_title('ABL1 Breakpoint Distribution (Chr9)', fontsize=12, fontweight='bold')
        ax2.legend()
        ax2.grid(True, alpha=0.3, axis='y')
        
        # Plot 2: Box plots showing spread
        ax3 = axes[1, 0]
        data_to_plot = [bcr_bps['position'].values, abl1_bps['position'].values]
        bp = ax3.boxplot(data_to_plot, labels=['BCR (Chr22)', 'ABL1 (Chr9)'],
                         patch_artist=True, widths=0.6)
        bp['boxes'][0].set_facecolor('steelblue')
        bp['boxes'][1].set_facecolor('crimson')
        ax3.set_ylabel('Genomic Position (bp)', fontsize=11, fontweight='bold')
        ax3.set_title('Breakpoint Position Spread Comparison', fontsize=12, fontweight='bold')
        ax3.grid(True, alpha=0.3, axis='y')
        
        # Plot 3: Statistics comparison
        ax4 = axes[1, 1]
        ax4.axis('off')
        
        bcr_std = bcr_bps['position'].std()
        abl1_std = abl1_bps['position'].std()
        bcr_range = bcr_bps['position'].max() - bcr_bps['position'].min()
        abl1_range = abl1_bps['position'].max() - abl1_bps['position'].min()
        
        stats_text = f"""
        BREAKPOINT DISTRIBUTION STATISTICS
        
        BCR (Chr22):
        • Count: {len(bcr_bps)}
        • Mean: {bcr_bps['position'].mean():,.0f}
        • Std Dev: {bcr_std:,.0f}
        • Range: {bcr_range:,.0f} bp
        
        ABL1 (Chr9):
        • Count: {len(abl1_bps)}
        • Mean: {abl1_bps['position'].mean():,.0f}
        • Std Dev: {abl1_std:,.0f}
        • Range: {abl1_range:,.0f} bp
        
        Comparison:
        • BCR is {'more' if bcr_std < abl1_std else 'less'} clustered
        • ABL1 shows {'more' if abl1_range > bcr_range else 'less'} variation
        """
        
        ax4.text(0.1, 0.5, stats_text, fontsize=10, family='monospace',
                verticalalignment='center', fontweight='bold',
                bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.5))
        
        plt.suptitle(title, fontsize=14, fontweight='bold')
        plt.tight_layout(rect=[0, 0, 1, 0.97])
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved breakpoint distribution comparison to {save_path}")
    
    def plot_dominant_fusion_sequence(self, dominant_fusion: Dict,
                                      title: str = "Dominant BCR-ABL Fusion Sequence",
                                      save_name: str = "dominant_fusion_sequence.png"):
        """
        Visualize the dominant fusion sequence with breakpoint marked
        
        Args:
            dominant_fusion: Dictionary with dominant fusion data
            title: Plot title
            save_name: Filename to save figure
        """
        logger.info("Creating dominant fusion sequence visualization")
        
        if not dominant_fusion or not dominant_fusion.get('representative_sequence'):
            logger.warning("No dominant fusion sequence available")
            return
        
        seq = dominant_fusion['representative_sequence']
        bp_pos = dominant_fusion.get('breakpoint_in_sequence', len(seq) // 2)
        
        fig, ax = plt.subplots(figsize=(16, 8))
        
        # Create sequence visualization
        seq_len = len(seq)
        x_positions = np.arange(seq_len)
        
        # Color code bases
        colors = {'A': 'red', 'T': 'blue', 'C': 'green', 'G': 'orange'}
        base_colors = [colors.get(base, 'gray') for base in seq]
        
        # Plot sequence as colored bars
        for i, (pos, base, color) in enumerate(zip(x_positions, seq, base_colors)):
            height = 1 if i != bp_pos else 1.5  # Make breakpoint taller
            ax.bar(pos, height, color=color, alpha=0.7, width=0.8, edgecolor='black' if i == bp_pos else 'none')
        
        # Mark breakpoint position with vertical line
        ax.axvline(x=bp_pos, color='black', linewidth=4, linestyle='--', 
                  label=f'Breakpoint (Position {bp_pos})', zorder=10)
        
        # Add labels
        bcr_pos = dominant_fusion.get('gene1_position', '?')
        abl1_pos = dominant_fusion.get('gene2_position', '?')
        count = dominant_fusion.get('count', 0)
        pct = dominant_fusion.get('percentage', 0)
        
        ax.set_title(f'{title}\nBCR: {bcr_pos:,} + ABL1: {abl1_pos:,} '
                    f'({count} fusions, {pct:.2f}%)', 
                    fontsize=14, fontweight='bold')
        ax.set_xlabel('Sequence Position (bp)', fontsize=12, fontweight='bold')
        ax.set_ylabel('Base', fontsize=12, fontweight='bold')
        ax.set_ylim(0, 2)
        ax.set_xlim(-10, seq_len + 10)
        
        # Add base labels every 50bp
        tick_positions = list(range(0, seq_len, 50))
        tick_labels = [str(i) for i in tick_positions]
        ax.set_xticks(tick_positions)
        ax.set_xticklabels(tick_labels, rotation=0, fontsize=9)
        
        # Add legend for bases
        from matplotlib.patches import Patch
        legend_elements = [
            Patch(facecolor='red', label='A'),
            Patch(facecolor='blue', label='T'),
            Patch(facecolor='green', label='C'),
            Patch(facecolor='orange', label='G'),
            plt.Line2D([0], [0], color='black', linestyle='--', linewidth=3, label='Breakpoint')
        ]
        ax.legend(handles=legend_elements, loc='upper right', fontsize=10)
        
        # Add text annotation showing breakpoint region
        ax.text(bp_pos, 1.8, f'Breakpoint\nPosition {bp_pos}', 
               ha='center', va='bottom', fontsize=10, fontweight='bold',
               bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.7))
        
        plt.tight_layout()
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved dominant fusion sequence plot to {save_path}")
    
    def plot_gene_fusion_schematic(self, fusion_df: pd.DataFrame,
                                  gene1_structure: Dict, gene2_structure: Dict,
                                  title: str = "BCR-ABL Fusion Schematic",
                                  save_name: str = "bcr_abl_fusion_schematic.png"):
        """
        Create schematic showing BCR and ABL1 genes with fusion connections
        
        Args:
            fusion_df: DataFrame with fusion data
            gene1_structure: BCR gene structure (exons/introns)
            gene2_structure: ABL1 gene structure (exons/introns)
            title: Plot title
            save_name: Filename to save figure
        """
        logger.info("Creating gene fusion schematic")
        
        if fusion_df.empty or not gene1_structure or not gene2_structure:
            logger.warning("Insufficient data for schematic")
            return
        
        fig, ax = plt.subplots(figsize=(18, 10))
        
        # Gene positions on plot
        gene1_y = 0.3  # BCR at bottom
        gene2_y = 0.7  # ABL1 at top
        gene_height = 0.15
        
        # Get actual breakpoint positions from fusion data
        # Handle different column name formats
        if 'gene1_position' in fusion_df.columns:
            bcr_positions = fusion_df['gene1_position'].values
            abl1_positions = fusion_df['gene2_position'].values
        elif 'bcr_position' in fusion_df.columns:
            bcr_positions = fusion_df['bcr_position'].values
            abl1_positions = fusion_df['abl1_position'].values
        else:
            logger.error("Cannot find breakpoint position columns in fusion data")
            return
        
        # Zoom in on only the regions with breakpoints
        # Calculate the actual range of breakpoints (not the full gene)
        gene1_breakpoint_min = bcr_positions.min()
        gene1_breakpoint_max = bcr_positions.max()
        gene1_breakpoint_range = gene1_breakpoint_max - gene1_breakpoint_min
        gene1_margin = max(gene1_breakpoint_range * 0.15, 5000)  # At least 5kb margin
        gene1_plot_start = gene1_breakpoint_min - gene1_margin
        gene1_plot_end = gene1_breakpoint_max + gene1_margin
        gene1_plot_range = gene1_plot_end - gene1_plot_start
        
        gene2_breakpoint_min = abl1_positions.min()
        gene2_breakpoint_max = abl1_positions.max()
        gene2_breakpoint_range = gene2_breakpoint_max - gene2_breakpoint_min
        gene2_margin = max(gene2_breakpoint_range * 0.15, 5000)  # At least 5kb margin
        gene2_plot_start = gene2_breakpoint_min - gene2_margin
        gene2_plot_end = gene2_breakpoint_max + gene2_margin
        gene2_plot_range = gene2_plot_end - gene2_plot_start
        
        # Store for labels
        gene1_start = gene1_plot_start
        gene1_end = gene1_plot_end
        gene2_start = gene2_plot_start
        gene2_end = gene2_plot_end
        
        # Use separate normalization for each gene so both are visible
        # Both will map to 0-1 on the x-axis, but represent different genomic positions
        def normalize_pos1(pos):
            """Normalize BCR position to 0-1 using BCR-specific scale"""
            normalized = (pos - gene1_plot_start) / gene1_plot_range
            # Clamp to visible range
            return max(0.0, min(1.0, normalized))
        
        def normalize_pos2(pos):
            """Normalize ABL1 position to 0-1 using ABL1-specific scale"""
            normalized = (pos - gene2_plot_start) / gene2_plot_range
            # Clamp to visible range
            return max(0.0, min(1.0, normalized))
        
        # Draw BCR gene (bottom)
        gene1_name = gene1_structure['gene_symbol']
        gene1_chr = gene1_structure['chromosome']
        
        # Draw gene backbone
        ax.plot([0, 1], [gene1_y, gene1_y], 'k-', linewidth=3, label=f'{gene1_name} (Chr{gene1_chr})')
        
        # Draw exons (only those in the visible region)
        for exon in gene1_structure['exons']:
            # Only draw if exon overlaps with visible region
            if exon['end'] >= gene1_plot_start and exon['start'] <= gene1_plot_end:
                x_start = normalize_pos1(max(exon['start'], gene1_plot_start))
                x_end = normalize_pos1(min(exon['end'], gene1_plot_end))
                if x_end > x_start:  # Only draw if visible
                    rect = plt.Rectangle((x_start, gene1_y - gene_height/2), 
                                       x_end - x_start, gene_height,
                                       facecolor='steelblue', edgecolor='black', linewidth=1)
                    ax.add_patch(rect)
        
        # Draw introns (thin lines, only in visible region)
        for intron in gene1_structure['introns']:
            # Only draw if intron overlaps with visible region
            if intron['end'] >= gene1_plot_start and intron['start'] <= gene1_plot_end:
                x_start = normalize_pos1(max(intron['start'], gene1_plot_start))
                x_end = normalize_pos1(min(intron['end'], gene1_plot_end))
                if x_end > x_start:  # Only draw if visible
                    ax.plot([x_start, x_end], [gene1_y, gene1_y], 'k-', linewidth=1, alpha=0.3)
        
        # Draw ABL1 gene (top)
        gene2_name = gene2_structure['gene_symbol']
        gene2_chr = gene2_structure['chromosome']
        
        # Draw gene backbone
        ax.plot([0, 1], [gene2_y, gene2_y], 'k-', linewidth=3, label=f'{gene2_name} (Chr{gene2_chr})')
        
        # Draw exons (only those in the visible region)
        for exon in gene2_structure['exons']:
            # Only draw if exon overlaps with visible region
            if exon['end'] >= gene2_plot_start and exon['start'] <= gene2_plot_end:
                x_start = normalize_pos2(max(exon['start'], gene2_plot_start))
                x_end = normalize_pos2(min(exon['end'], gene2_plot_end))
                if x_end > x_start:  # Only draw if visible
                    rect = plt.Rectangle((x_start, gene2_y - gene_height/2), 
                                       x_end - x_start, gene_height,
                                       facecolor='crimson', edgecolor='black', linewidth=1)
                    ax.add_patch(rect)
        
        # Draw introns (thin lines, only in visible region)
        for intron in gene2_structure['introns']:
            # Only draw if intron overlaps with visible region
            if intron['end'] >= gene2_plot_start and intron['start'] <= gene2_plot_end:
                x_start = normalize_pos2(max(intron['start'], gene2_plot_start))
                x_end = normalize_pos2(min(intron['end'], gene2_plot_end))
                if x_end > x_start:  # Only draw if visible
                    ax.plot([x_start, x_end], [gene2_y, gene2_y], 'k-', linewidth=1, alpha=0.3)
        
        # Draw fusion connections (curves)
        import numpy as np
        from matplotlib.patches import FancyBboxPatch
        
        # Get unique fusion pairs (handle different column names)
        if 'gene1_position' in fusion_df.columns:
            pos_cols = ['gene1_position', 'gene2_position']
        elif 'bcr_position' in fusion_df.columns:
            pos_cols = ['bcr_position', 'abl1_position']
        else:
            logger.error("Cannot find position columns for fusion pairs")
            return
        
        fusion_pairs = fusion_df[pos_cols].drop_duplicates()
        
        # Color map for different fusions
        colors = plt.cm.viridis(np.linspace(0, 1, len(fusion_pairs)))
        
        for idx, (_, row) in enumerate(fusion_pairs.iterrows()):
            if 'gene1_position' in row.index:
                bp1_pos = row['gene1_position']
                bp2_pos = row['gene2_position']
            else:
                bp1_pos = row['bcr_position']
                bp2_pos = row['abl1_position']
            
            x1 = normalize_pos1(bp1_pos)
            y1 = gene1_y
            x2 = normalize_pos2(bp2_pos)
            y2 = gene2_y
            
            # Draw curved line (bezier curve)
            # Control points for smooth curve
            mid_x = (x1 + x2) / 2
            mid_y = (y1 + y2) / 2
            
            # Create smooth curve using bezier
            t = np.linspace(0, 1, 100)
            curve_x = (1-t)**2 * x1 + 2*(1-t)*t * mid_x + t**2 * x2
            curve_y = (1-t)**2 * y1 + 2*(1-t)*t * mid_y + t**2 * y2
            
            # Use different alpha for visibility
            alpha = 0.3 if len(fusion_pairs) > 50 else 0.6
            ax.plot(curve_x, curve_y, color=colors[idx], linewidth=1.5, alpha=alpha)
            
            # Mark breakpoints
            ax.plot(x1, y1, 'o', color=colors[idx], markersize=6, 
                   markeredgecolor='black', markeredgewidth=1, zorder=10)
            ax.plot(x2, y2, 'o', color=colors[idx], markersize=6,
                   markeredgecolor='black', markeredgewidth=1, zorder=10)
        
        # Add labels showing breakpoint region
        ax.text(0.5, gene1_y - 0.25, 
               f'{gene1_name} Breakpoint Region\n(Chr{gene1_chr}: {gene1_breakpoint_min:,}-{gene1_breakpoint_max:,})\n'
               f'Zoomed view: {gene1_plot_start:,}-{gene1_plot_end:,}',
               ha='center', va='top', fontsize=10, fontweight='bold',
               bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.7))
        
        ax.text(0.5, gene2_y + 0.25, 
               f'{gene2_name} Breakpoint Region\n(Chr{gene2_chr}: {gene2_breakpoint_min:,}-{gene2_breakpoint_max:,})\n'
               f'Zoomed view: {gene2_plot_start:,}-{gene2_plot_end:,}',
               ha='center', va='bottom', fontsize=10, fontweight='bold',
               bbox=dict(boxstyle='round', facecolor='lightcoral', alpha=0.7))
        
        # Add legend
        from matplotlib.patches import Patch
        legend_elements = [
            Patch(facecolor='steelblue', label=f'{gene1_name} Exons'),
            Patch(facecolor='crimson', label=f'{gene2_name} Exons'),
            plt.Line2D([0], [0], color='gray', linewidth=2, label='Gene Backbone'),
            plt.Line2D([0], [0], color='green', linewidth=1.5, alpha=0.6, 
                      label=f'Fusion Connections ({len(fusion_pairs)} unique)')
        ]
        ax.legend(handles=legend_elements, loc='upper right', fontsize=10)
        
        # Set axis properties - ensure both genes are fully visible
        ax.set_xlim(-0.02, 1.02)  # Small margin to ensure all points visible
        ax.set_ylim(0.1, 0.9)  # Ensure both gene lines are visible
        ax.set_xlabel('Normalized Gene Position', fontsize=12, fontweight='bold')
        ax.set_ylabel('', fontsize=12)
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.set_yticks([])
        ax.grid(True, alpha=0.2, axis='x')
        
        # Add position scales (separate for each gene)
        # Bottom scale for BCR
        ax2 = ax.twiny()
        ax2.set_xlim(0, 1)
        ax2.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax2.set_xticklabels([
            f'{gene1_plot_start:,}',
            f'{gene1_plot_start + gene1_plot_range*0.25:.0f}',
            f'{gene1_plot_start + gene1_plot_range*0.5:.0f}',
            f'{gene1_plot_start + gene1_plot_range*0.75:.0f}',
            f'{gene1_plot_end:,}'
        ], fontsize=8)
        ax2.set_xlabel(f'{gene1_name} Position (Chr{gene1_chr}, bp)', 
                      fontsize=10, color='steelblue', fontweight='bold')
        ax2.tick_params(axis='x', labelcolor='steelblue', labelsize=8)
        
        # Top scale for ABL1
        ax3 = ax.twiny()
        ax3.spines['top'].set_position(('outward', 40))
        ax3.set_xlim(0, 1)
        ax3.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax3.set_xticklabels([
            f'{gene2_plot_start:,}',
            f'{gene2_plot_start + gene2_plot_range*0.25:.0f}',
            f'{gene2_plot_start + gene2_plot_range*0.5:.0f}',
            f'{gene2_plot_start + gene2_plot_range*0.75:.0f}',
            f'{gene2_plot_end:,}'
        ], fontsize=8)
        ax3.set_xlabel(f'{gene2_name} Position (Chr{gene2_chr}, bp)', 
                      fontsize=10, color='crimson', fontweight='bold')
        ax3.tick_params(axis='x', labelcolor='crimson', labelsize=8)
        
        # Add position annotations for each gene
        ax.text(0.02, gene1_y, f'Chr{gene1_chr}: {gene1_start:,}-{gene1_end:,}',
               fontsize=9, color='steelblue', fontweight='bold',
               bbox=dict(boxstyle='round,pad=0.3', facecolor='lightblue', alpha=0.8))
        ax.text(0.02, gene2_y, f'Chr{gene2_chr}: {gene2_start:,}-{gene2_end:,}',
               fontsize=9, color='crimson', fontweight='bold',
               bbox=dict(boxstyle='round,pad=0.3', facecolor='lightcoral', alpha=0.8))
        
        plt.tight_layout()
        save_path = self.output_dir / save_name
        plt.savefig(save_path, bbox_inches='tight', dpi=300)
        plt.close()
        
        logger.info(f"Saved gene fusion schematic to {save_path}")
        
        # Save CSV for easy replotting
        from pathlib import Path
        csv_path = Path("data/processed/fusion_schematic_data.csv")
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        
        # Prepare data for CSV
        schematic_data = []
        for _, row in fusion_df.iterrows():
            schematic_data.append({
                'fusion_id': row.get('fusion_id', ''),
                'bcr_chromosome': row.get('gene1_chromosome', ''),
                'bcr_position': int(row.get('gene1_position', 0)),
                'abl1_chromosome': row.get('gene2_chromosome', ''),
                'abl1_position': int(row.get('gene2_position', 0)),
                'bcr_normalized': normalize_pos1(row.get('gene1_position', 0)),
                'abl1_normalized': normalize_pos2(row.get('gene2_position', 0))
            })
        
        # Add gene structure info
        schematic_data.append({
            'fusion_id': 'GENE_STRUCTURE_BCR',
            'bcr_chromosome': gene1_chr,
            'bcr_position': int(gene1_start),
            'abl1_chromosome': '',
            'abl1_position': 0,
            'bcr_normalized': normalize_pos1(gene1_start),
            'abl1_normalized': 0.0,
            'note': f'BCR gene range: {gene1_start:,}-{gene1_end:,} (Chr{gene1_chr})'
        })
        schematic_data.append({
            'fusion_id': 'GENE_STRUCTURE_ABL1',
            'bcr_chromosome': '',
            'bcr_position': 0,
            'abl1_chromosome': gene2_chr,
            'abl1_position': int(gene2_start),
            'bcr_normalized': 0.0,
            'abl1_normalized': normalize_pos2(gene2_start),
            'note': f'ABL1 gene range: {gene2_start:,}-{gene2_end:,} (Chr{gene2_chr})'
        })
        schematic_data.append({
            'fusion_id': 'PLOT_SCALE_BCR',
            'bcr_chromosome': gene1_chr,
            'bcr_position': int(gene1_plot_start),
            'abl1_chromosome': '',
            'abl1_position': 0,
            'bcr_normalized': 0.0,
            'abl1_normalized': 0.0,
            'note': f'BCR plot scale: {gene1_plot_start:,}-{gene1_plot_end:,} (range: {gene1_plot_range:,.0f}bp)'
        })
        schematic_data.append({
            'fusion_id': 'PLOT_SCALE_ABL1',
            'bcr_chromosome': '',
            'bcr_position': 0,
            'abl1_chromosome': gene2_chr,
            'abl1_position': int(gene2_plot_start),
            'bcr_normalized': 0.0,
            'abl1_normalized': 0.0,
            'note': f'ABL1 plot scale: {gene2_plot_start:,}-{gene2_plot_end:,} (range: {gene2_plot_range:,.0f}bp)'
        })
        
        import pandas as pd
        schematic_df = pd.DataFrame(schematic_data)
        schematic_df.to_csv(csv_path, index=False)
        logger.info(f"Saved fusion schematic data to {csv_path} for easy replotting")

