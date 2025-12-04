"""
Example usage script demonstrating how to use the translocation analysis modules
"""
import sys
from pathlib import Path

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pandas as pd
from src.logger_config import setup_logger
from src.analyzer import TranslocationAnalyzer
from src.visualizer import TranslocationVisualizer

logger = setup_logger("example", "logs/example.log", "INFO")


def example_analysis():
    """Example of how to use the analysis modules"""
    
    logger.info("Running example analysis")
    
    # Create sample breakpoint data
    sample_data = {
        'translocation_id': range(1, 51),
        'chromosome': ['9', '22'] * 25,
        'position': list(range(130713000, 130713500, 20)) + 
                   list(range(23600000, 23600500, 20)),
        'gene': ['BCR', 'ABL1'] * 25,
        'cancer_type': ['CML'] * 50
    }
    breakpoints_df = pd.DataFrame(sample_data)
    
    logger.info(f"Created sample dataset with {len(breakpoints_df)} breakpoints")
    
    # Initialize analyzer
    analyzer = TranslocationAnalyzer(reference_genome="GRCh38", window_size=1000)
    
    # Extract breakpoints (already in correct format for this example)
    processed_bp = analyzer.extract_breakpoints(breakpoints_df)
    
    # Identify hotspots
    hotspots = analyzer.identify_hotspots(processed_bp, min_breakpoints=3)
    logger.info(f"Found {len(hotspots)} hotspots")
    
    # Analyze dominant positions
    dominant = analyzer.analyze_dominant_positions(processed_bp)
    logger.info(f"Found {len(dominant)} dominant positions")
    
    # Calculate diversity
    diversity = analyzer.calculate_diversity(processed_bp, metric="shannon")
    logger.info(f"Diversity metrics: {diversity}")
    
    # Create visualizations
    visualizer = TranslocationVisualizer(Path("outputs/figures"))
    visualizer.plot_breakpoint_distribution(processed_bp, 
                                           save_name="example_breakpoints.png")
    
    if not hotspots.empty:
        visualizer.plot_hotspots(hotspots, save_name="example_hotspots.png")
    
    if not dominant.empty:
        visualizer.plot_dominant_positions(dominant, save_name="example_dominant.png")
    
    logger.info("Example analysis complete!")


if __name__ == "__main__":
    example_analysis()

