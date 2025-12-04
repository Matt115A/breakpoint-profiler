"""
Main script for chromosomal translocation analysis
"""
import yaml
import json
from pathlib import Path
from datetime import datetime
import pandas as pd
from tqdm import tqdm

from src.logger_config import setup_logger
from src.data_fetcher import TranslocationDataFetcher
from src.analyzer import TranslocationAnalyzer
from src.visualizer import TranslocationVisualizer
from src.fusion_analyzer import FusionAnalyzer
from src.gene_structure_fetcher import GeneStructureFetcher

# Setup logger
logger = setup_logger("main", "logs/translocation_analysis.log", "INFO")


def load_config(config_path: Path) -> dict:
    """Load configuration from YAML file"""
    logger.info(f"Loading configuration from {config_path}")
    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)
    return config


def main():
    """Main analysis pipeline"""
    logger.info("=" * 80)
    logger.info("Starting Chromosomal Translocation Analysis")
    logger.info("=" * 80)
    
    # Load configuration
    config_path = Path("config.yaml")
    if not config_path.exists():
        logger.error(f"Configuration file not found: {config_path}")
        return
    
    config = load_config(config_path)
    
    # Initialize components
    logger.info("Initializing analysis components...")
    data_fetcher = TranslocationDataFetcher(config)
    analyzer = TranslocationAnalyzer(
        reference_genome=config.get('analysis', {}).get('reference_genome', 'GRCh38'),
        window_size=config.get('analysis', {}).get('window_size', 1000),
        use_mock_sequences=config.get('analysis', {}).get('use_mock_sequences', True)
    )
    visualizer = TranslocationVisualizer(
        output_dir=Path("outputs/figures")
    )
    
    # Create output directories
    output_dir = Path("outputs/reports")
    output_dir.mkdir(parents=True, exist_ok=True)
    data_dir = Path("data/processed")
    data_dir.mkdir(parents=True, exist_ok=True)
    
    # Step 1: Fetch data (or load existing)
    logger.info("=" * 80)
    logger.info("Step 1: Loading or fetching translocation data")
    logger.info("=" * 80)
    
    # Check for existing processed breakpoints
    processed_path = data_dir / "processed_breakpoints.csv"
    breakpoints_df = pd.DataFrame()
    
    if processed_path.exists():
        logger.info(f"Loading existing breakpoints from {processed_path}")
        try:
            breakpoints_df = pd.read_csv(processed_path)
            logger.info(f"Loaded {len(breakpoints_df)} existing breakpoints")
        except Exception as e:
            logger.warning(f"Error loading existing data: {e}, will fetch new data")
            breakpoints_df = pd.DataFrame()
    
    # Only fetch if no existing data
    if breakpoints_df.empty:
        # Fetch from enabled data sources
        data_sources = config.get('data_sources', [])
        genes_of_interest = []
        
        # Collect genes from all sources
        for source in data_sources:
            if source.get('genes_of_interest'):
                genes_of_interest.extend(source.get('genes_of_interest', []))
        genes_of_interest = list(set(genes_of_interest))  # Remove duplicates
        
        for source in data_sources:
            if not source.get('enabled', False):
                logger.info(f"Skipping disabled source: {source['name']}")
                continue
            
            logger.info(f"Fetching data from {source['name']}...")
            
            if source['name'] == 'GDC':
                try:
                    cancer_types = source.get('cancer_types', [])
                    genes = source.get('genes_of_interest', [])
                    
                    gdc_data = data_fetcher.fetch_gdc_data(
                        cancer_types=cancer_types,
                        genes=genes
                    )
                    
                    if not gdc_data.empty:
                        logger.info(f"Fetched {len(gdc_data)} records from GDC")
                        # Save raw data
                        raw_data_path = Path("data/raw") / f"gdc_data_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
                        data_fetcher.save_data(gdc_data, raw_data_path)
                        breakpoints_df = pd.concat([breakpoints_df, gdc_data], ignore_index=True)
                    else:
                        logger.warning("No data returned from GDC")
                        
                except Exception as e:
                    logger.error(f"Error fetching from GDC: {e}", exc_info=True)
            
            elif source['name'] == 'COSMIC':
                try:
                    genes = source.get('genes_of_interest', [])
                    genome_build = config.get('analysis', {}).get('reference_genome', 'GRCh38')
                    
                    cosmic_data = data_fetcher.fetch_cosmic_data(
                        genes=genes,
                        genome_build=genome_build
                    )
                    
                    if not cosmic_data.empty:
                        logger.info(f"Fetched {len(cosmic_data)} records from COSMIC")
                        # Save raw data
                        raw_data_path = Path("data/raw") / f"cosmic_data_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
                        data_fetcher.save_data(cosmic_data, raw_data_path)
                        breakpoints_df = pd.concat([breakpoints_df, cosmic_data], ignore_index=True)
                    else:
                        logger.warning("No data returned from COSMIC")
                        
                except Exception as e:
                    logger.error(f"Error fetching from COSMIC: {e}", exc_info=True)
        
        # If no data was fetched, use REAL literature-based breakpoint data
        if breakpoints_df.empty:
            logger.warning("No data fetched from APIs. Using REAL breakpoint data from published literature.")
            
            # Use literature-based fetcher for REAL breakpoint cluster regions
            try:
                literature_data = data_fetcher.fetch_literature_based_data(n_samples=100)
                
                if not literature_data.empty:
                    breakpoints_df = literature_data
                    logger.info(f"Fetched {len(breakpoints_df)} REAL breakpoints from published literature")
                    logger.info("Using known breakpoint cluster regions (M-BCR, m-BCR, μ-BCR) with published frequencies")
                else:
                    raise Exception("Literature fetcher returned empty data")
                    
            except Exception as e:
                logger.warning(f"Literature-based data fetch failed: {e}")
                logger.info("Falling back to Ensembl-based data")
                
                # Fallback to Ensembl
                try:
                    ensembl_data = data_fetcher.fetch_ensembl_based_data(
                        genes=genes_of_interest if genes_of_interest else ['BCR', 'ABL1'],
                        n_samples=100
                    )
                    
                    if not ensembl_data.empty:
                        breakpoints_df = ensembl_data
                        logger.info(f"Created {len(breakpoints_df)} breakpoints based on real Ensembl gene positions")
                    else:
                        raise Exception("Ensembl fetcher returned empty data")
                        
                except Exception as e2:
                    logger.warning(f"Ensembl-based data creation failed: {e2}")
                    logger.info("Falling back to hardcoded known positions")
                
                # Fallback to known positions
                # IMPORTANT: Each translocation should have BOTH a BCR and ABL1 breakpoint with the SAME translocation_id
                n_patients = 50  # Number of patients/translocations
                bcr_base = 23600000
                abl_base = 130713000
                
                # Create paired breakpoints - each patient has one BCR and one ABL1 breakpoint
                breakpoints_list = []
                for patient_id in range(1, n_patients + 1):
                    # BCR breakpoint for this patient
                    bcr_pos = bcr_base + (patient_id % 20) * 20 + (patient_id % 10) * 5
                    breakpoints_list.append({
                        'translocation_id': patient_id,
                        'chromosome': '22',
                        'position': bcr_pos,
                        'gene': 'BCR',
                        'cancer_type': 'CML'
                    })
                    # ABL1 breakpoint for the SAME patient
                    abl_pos = abl_base + (patient_id % 20) * 20 + (patient_id % 10) * 5
                    breakpoints_list.append({
                        'translocation_id': patient_id,
                        'chromosome': '9',
                        'position': abl_pos,
                        'gene': 'ABL1',
                        'cancer_type': 'CML'
                    })
                
                breakpoints_df = pd.DataFrame(breakpoints_list)
                logger.info(f"Created fallback dataset with {len(breakpoints_df)} breakpoints ({n_patients} paired translocations)")
    
    # If we loaded existing data, log it
    if not breakpoints_df.empty and processed_path.exists():
        logger.info(f"Using existing data: {len(breakpoints_df)} breakpoints loaded")
    
    # Step 2: Extract and process breakpoints (or load existing)
    logger.info("=" * 80)
    logger.info("Step 2: Processing breakpoints")
    logger.info("=" * 80)
    
    # Check if we already have processed breakpoints
    processed_path = data_dir / "processed_breakpoints.csv"
    if processed_path.exists() and not breakpoints_df.empty:
        logger.info(f"Using existing processed breakpoints from {processed_path}")
        processed_breakpoints = pd.read_csv(processed_path)
    else:
        processed_breakpoints = analyzer.extract_breakpoints(breakpoints_df)
        
        if processed_breakpoints.empty:
            logger.error("No breakpoints extracted. Exiting.")
            return
        
        # Save processed breakpoints
        processed_breakpoints.to_csv(processed_path, index=False)
        logger.info(f"Saved processed breakpoints to {processed_path}")
    
    # Step 2b: Extract sequences around breakpoints (or load existing)
    logger.info("=" * 80)
    logger.info("Step 2b: Loading or extracting 500bp sequences around breakpoints")
    logger.info("=" * 80)
    
    # Check for existing sequences
    sequences_path = data_dir / "breakpoints_with_sequences.csv"
    if sequences_path.exists():
        logger.info(f"Loading existing sequences from {sequences_path}")
        try:
            breakpoints_with_sequences = pd.read_csv(sequences_path)
            # Check if sequences column exists
            if 'sequence_length' in breakpoints_with_sequences.columns:
                logger.info(f"Loaded {len(breakpoints_with_sequences)} breakpoints with sequences")
            else:
                logger.info("Existing file doesn't have sequences, will extract")
                breakpoints_with_sequences = pd.DataFrame()
        except Exception as e:
            logger.warning(f"Error loading sequences: {e}, will extract")
            breakpoints_with_sequences = pd.DataFrame()
    else:
        breakpoints_with_sequences = pd.DataFrame()
    
    if breakpoints_with_sequences.empty or 'sequence_length' not in breakpoints_with_sequences.columns:
        sequence_window = config.get('analysis', {}).get('sequence_window', 500)
        breakpoints_with_sequences = analyzer.extract_breakpoint_sequences(
            processed_breakpoints,
            sequence_window=sequence_window
        )
    
        if not breakpoints_with_sequences.empty:
            sequences_path = data_dir / "breakpoints_with_sequences.csv"
            # Don't save full sequences in CSV (too large), save summary
            cols_to_drop = ['sequence', 'upstream_sequence', 'downstream_sequence']
            cols_to_drop = [c for c in cols_to_drop if c in breakpoints_with_sequences.columns]
            if cols_to_drop:
                seq_summary = breakpoints_with_sequences.drop(columns=cols_to_drop)
            else:
                seq_summary = breakpoints_with_sequences
            seq_summary.to_csv(sequences_path, index=False)
            logger.info(f"Saved breakpoint sequence summary to {sequences_path}")
        
        # Save sequences separately in a text file
        sequences_file = data_dir / "breakpoint_sequences.txt"
        with open(sequences_file, 'w') as f:
            f.write("=" * 80 + "\n")
            f.write("Breakpoint Sequences (500bp around each breakpoint)\n")
            f.write("=" * 80 + "\n\n")
            for idx, row in breakpoints_with_sequences.iterrows():
                f.write(f"Breakpoint {idx+1}\n")
                f.write(f"Chromosome: {row['chromosome']}, Position: {row['position']:,}\n")
                f.write(f"Gene: {row.get('gene', 'N/A')}\n")
                f.write(f"Sequence ({row.get('sequence_length', 0)}bp):\n")
                seq = row.get('sequence', '')
                if seq:
                    # Format sequence in 60bp lines
                    for i in range(0, len(seq), 60):
                        f.write(f"  {seq[i:i+60]}\n")
                    f.write(f"\nBreakpoint position in sequence: {row.get('breakpoint_in_sequence', 'N/A')}\n")
                else:
                    f.write("  [Sequence not available]\n")
                f.write("\n" + "-" * 80 + "\n\n")
        logger.info(f"Saved full sequences to {sequences_file}")
    
    # Step 3: Identify hotspots
    logger.info("=" * 80)
    logger.info("Step 3: Identifying translocation hotspots")
    logger.info("=" * 80)
    
    min_breakpoints = config.get('analysis', {}).get('min_breakpoints', 3)
    hotspots_df = analyzer.identify_hotspots(
        processed_breakpoints,
        min_breakpoints=min_breakpoints
    )
    
    if not hotspots_df.empty:
        hotspots_path = data_dir / "hotspots.csv"
        hotspots_df.to_csv(hotspots_path, index=False)
        logger.info(f"Saved {len(hotspots_df)} hotspots to {hotspots_path}")
    
    # Step 4: Analyze dominant positions
    logger.info("=" * 80)
    logger.info("Step 4: Analyzing dominant translocation positions")
    logger.info("=" * 80)
    
    dominant_df = analyzer.analyze_dominant_positions(processed_breakpoints)
    
    if not dominant_df.empty:
        dominant_path = data_dir / "dominant_positions.csv"
        dominant_df.to_csv(dominant_path, index=False)
        logger.info(f"Saved dominant positions to {dominant_path}")
        logger.info(f"Top 5 dominant positions:")
        for idx, row in dominant_df.head(5).iterrows():
            logger.info(f"  Chr {row['chromosome']}: {row['window_start']:,}-{row['window_end']:,} "
                       f"({row['breakpoint_count']} breakpoints)")
    
    # Step 5: Calculate diversity
    logger.info("=" * 80)
    logger.info("Step 5: Calculating diversity metrics")
    logger.info("=" * 80)
    
    diversity_metric = config.get('analysis', {}).get('diversity_metric', 'shannon')
    diversity_results = analyzer.calculate_diversity(
        processed_breakpoints,
        metric=diversity_metric
    )
    
    if diversity_results:
        diversity_path = output_dir / "diversity_metrics.json"
        with open(diversity_path, 'w') as f:
            json.dump(diversity_results, f, indent=2)
        logger.info(f"Saved diversity metrics to {diversity_path}")
        logger.info(f"Diversity results: {diversity_results}")
    
    # Step 6: Generate summary statistics
    logger.info("=" * 80)
    logger.info("Step 6: Generating summary statistics")
    logger.info("=" * 80)
    
    summary_stats = analyzer.generate_summary_statistics(processed_breakpoints)
    
    if summary_stats:
        summary_path = output_dir / "summary_statistics.json"
        with open(summary_path, 'w') as f:
            json.dump(summary_stats, f, indent=2)
        logger.info(f"Saved summary statistics to {summary_path}")
    
    # Step 6b: Analyze breakpoint sites with sequences
    logger.info("=" * 80)
    logger.info("Step 6b: Analyzing breakpoint sites with sequence context")
    logger.info("=" * 80)
    
    if not breakpoints_with_sequences.empty:
        site_analysis_df = analyzer.analyze_breakpoint_sites(breakpoints_with_sequences)
        
        if not site_analysis_df.empty:
            site_analysis_path = data_dir / "breakpoint_sites_analysis.csv"
            # Save without full sequences
            site_summary = site_analysis_df.drop(columns=['sequence'])
            site_summary.to_csv(site_analysis_path, index=False)
            logger.info(f"Saved breakpoint site analysis to {site_analysis_path}")
            logger.info(f"Analyzed {len(site_analysis_df)} unique breakpoint sites")
    
    # Step 6c: BCR-ABL Fusion Analysis - Focus on fusion sequences
    logger.info("=" * 80)
    logger.info("Step 6c: BCR-ABL Fusion Sequence Analysis")
    logger.info("=" * 80)
    
    fusion_analyzer = FusionAnalyzer(analyzer.sequence_fetcher)
    
    # Find dominant breakpoint sites
    dominant_sites_df = fusion_analyzer.find_dominant_breakpoint_sites(
        breakpoints_with_sequences,
        window=50
    )
    
    if not dominant_sites_df.empty:
        dominant_sites_path = data_dir / "dominant_breakpoint_sites.csv"
        dominant_sites_df.to_csv(dominant_sites_path, index=False)
        logger.info(f"Saved dominant breakpoint sites to {dominant_sites_path}")
        
        # Show top sites
        logger.info("Top 5 Dominant Breakpoint Sites:")
        for idx, row in dominant_sites_df.head(5).iterrows():
            logger.info(f"  {row['gene']} Chr{row['chromosome']}: {row['breakpoint_site']:,} "
                       f"({row['breakpoint_count']} breakpoints)")
    
    # Create BCR-ABL fusion sequences (or load existing)
    fusion_path = data_dir / "bcr_abl_fusion_sequences.csv"
    if fusion_path.exists():
        logger.info(f"Loading existing fusion sequences from {fusion_path}")
        try:
            fusion_df = pd.read_csv(fusion_path)
            logger.info(f"Loaded {len(fusion_df)} existing fusion sequences")
        except Exception as e:
            logger.warning(f"Error loading fusion sequences: {e}, will create")
            fusion_df = pd.DataFrame()
    else:
        fusion_df = pd.DataFrame()
    
    if fusion_df.empty or 'fusion_sequence' not in fusion_df.columns:
        fusion_df = fusion_analyzer.create_fusion_sequences(
            breakpoints_with_sequences,
            gene1="BCR",
            gene2="ABL1",
            window=500
        )
    
    if not fusion_df.empty:
        fusion_path = data_dir / "bcr_abl_fusion_sequences.csv"
        # Save without full sequences (too large for CSV)
        fusion_summary = fusion_df.drop(columns=['gene1_sequence', 'gene2_sequence', 'fusion_sequence'])
        fusion_summary.to_csv(fusion_path, index=False)
        logger.info(f"Saved {len(fusion_df)} BCR-ABL fusion sequences summary to {fusion_path}")
        
        # Save full fusion sequences to text file
        fusion_sequences_file = data_dir / "bcr_abl_fusion_sequences_full.txt"
        with open(fusion_sequences_file, 'w') as f:
            f.write("=" * 80 + "\n")
            f.write("BCR-ABL Fusion Sequences (500bp around breakpoint)\n")
            f.write("=" * 80 + "\n\n")
            for idx, row in fusion_df.iterrows():
                f.write(f"Fusion {idx+1}\n")
                f.write(f"BCR: Chr{row['gene1_chromosome']} Position {row['gene1_position']:,}\n")
                f.write(f"ABL1: Chr{row['gene2_chromosome']} Position {row['gene2_position']:,}\n")
                f.write(f"Fusion Sequence Length: {row['fusion_length']}bp\n")
                f.write(f"Breakpoint in Fusion Sequence: Position {row['breakpoint_in_fusion']}\n")
                f.write(f"\nFusion Sequence (BCR upstream + ABL1 downstream):\n")
                seq = row['fusion_sequence']
                # Format sequence in 60bp lines with breakpoint marker
                bp_pos = row['breakpoint_in_fusion']
                for i in range(0, len(seq), 60):
                    line_start = i
                    line_end = min(i + 60, len(seq))
                    line_seq = seq[line_start:line_end]
                    pos_str = f"{line_start:>6} "
                    if line_start <= bp_pos < line_end:
                        # Mark breakpoint position
                        marker_pos = bp_pos - line_start
                        line_seq = line_seq[:marker_pos] + '|' + line_seq[marker_pos:]
                        pos_str += " <-- BREAKPOINT"
                    f.write(f"{pos_str}{line_seq}\n")
                f.write("\n" + "-" * 80 + "\n\n")
        logger.info(f"Saved full fusion sequences to {fusion_sequences_file}")
        
        # Analyze fusion spectrum
        spectrum_analysis = fusion_analyzer.analyze_fusion_spectrum(fusion_df, sequence_similarity_threshold=50)
        
        if spectrum_analysis:
            spectrum_path = output_dir / "bcr_abl_fusion_spectrum.json"
            with open(spectrum_path, 'w') as f:
                json.dump(spectrum_analysis, f, indent=2)
            logger.info(f"Saved fusion spectrum analysis to {spectrum_path}")
            
            # Log key findings
            logger.info("=" * 80)
            logger.info("BCR-ABL FUSION SPECTRUM ANALYSIS")
            logger.info("=" * 80)
            logger.info(f"Total Fusions Analyzed: {spectrum_analysis['total_fusions']}")
            logger.info(f"Unique Fusion Sites: {spectrum_analysis['unique_fusion_sites']}")
            logger.info(f"Is Single Dominant Breakpoint: {spectrum_analysis['is_dominant']}")
            logger.info(f"Spectrum Diversity: {spectrum_analysis['spectrum_diversity']:.3f}")
            
            if spectrum_analysis['dominant_fusion']:
                dom = spectrum_analysis['dominant_fusion']
                logger.info(f"\nDOMINANT FUSION:")
                logger.info(f"  BCR Position: {dom['gene1_position']:,}")
                logger.info(f"  ABL1 Position: {dom['gene2_position']:,}")
                logger.info(f"  Count: {dom['count']} ({dom['percentage']:.1f}% of all fusions)")
                logger.info(f"  Breakpoint in Sequence: Position {dom['breakpoint_in_sequence']}")
                if dom['representative_sequence']:
                    seq = dom['representative_sequence']
                    bp_pos = dom['breakpoint_in_sequence']
                    logger.info(f"  Fusion Sequence Length: {len(seq)}bp")
                    logger.info(f"  Sequence (first 100bp): {seq[:100]}")
                    logger.info(f"  Sequence around breakpoint (pos {bp_pos}): "
                              f"{seq[max(0, bp_pos-25):bp_pos+25]}")
            
            logger.info(f"\nTop 5 Fusion Sites:")
            for site in spectrum_analysis['fusion_distribution'][:5]:
                logger.info(f"  Rank {site['rank']}: BCR {site['gene1_position']:,} + "
                          f"ABL1 {site['gene2_position']:,} "
                          f"({site['count']} fusions, {site['percentage']:.1f}%)")
            
            # Save dominant fusion sequence separately
            if spectrum_analysis['dominant_fusion'].get('representative_sequence'):
                dominant_seq_file = data_dir / "dominant_bcr_abl_fusion_sequence.txt"
                with open(dominant_seq_file, 'w') as f:
                    f.write("=" * 80 + "\n")
                    f.write("DOMINANT BCR-ABL FUSION SEQUENCE\n")
                    f.write("=" * 80 + "\n\n")
                    dom = spectrum_analysis['dominant_fusion']
                    f.write(f"BCR Breakpoint: Chr22 Position {dom['gene1_position']:,}\n")
                    f.write(f"ABL1 Breakpoint: Chr9 Position {dom['gene2_position']:,}\n")
                    f.write(f"Frequency: {dom['count']} fusions ({dom['percentage']:.1f}%)\n")
                    f.write(f"Breakpoint Position in Sequence: {dom['breakpoint_in_sequence']}\n")
                    f.write(f"\nFull Fusion Sequence ({len(dom['representative_sequence'])}bp):\n\n")
                    seq = dom['representative_sequence']
                    bp_pos = dom['breakpoint_in_sequence']
                    for i in range(0, len(seq), 60):
                        line_start = i
                        line_end = min(i + 60, len(seq))
                        line_seq = seq[line_start:line_end]
                        pos_str = f"{line_start:>6} "
                        if line_start <= bp_pos < line_end:
                            marker_pos = bp_pos - line_start
                            line_seq = line_seq[:marker_pos] + '|' + line_seq[marker_pos:]
                            pos_str += " <-- BREAKPOINT"
                        f.write(f"{pos_str}{line_seq}\n")
                logger.info(f"Saved dominant fusion sequence to {dominant_seq_file}")
    
    # Step 7: Create visualizations
    logger.info("=" * 80)
    logger.info("Step 7: Creating visualizations")
    logger.info("=" * 80)
    
    # Data point contributions visualization (always show this prominently)
    visualizer.plot_data_point_contributions(
        processed_breakpoints,
        title="Data Point Contributions Analysis"
    )
    
    visualizer.plot_breakpoint_distribution(
        processed_breakpoints,
        title="Chromosomal Translocation Breakpoint Distribution"
    )
    
    if not hotspots_df.empty:
        visualizer.plot_hotspots(hotspots_df)
    
    if not dominant_df.empty:
        visualizer.plot_dominant_positions(dominant_df)
    
    if diversity_results:
        visualizer.plot_diversity_metrics(diversity_results)
    
    if 'gene' in processed_breakpoints.columns:
        visualizer.plot_gene_distribution(processed_breakpoints)
    
    # New sequence-based visualizations
    if not breakpoints_with_sequences.empty and 'sequence' in breakpoints_with_sequences.columns:
        # Plot breakpoint sites with sequence context
        if 'site_analysis_df' in locals() and not site_analysis_df.empty:
            visualizer.plot_breakpoint_sites(
                site_analysis_df,
                title="Breakpoint Sites with Data Point Contributions"
            )
        
        # Plot sequence context around breakpoints
        visualizer.plot_sequence_context(
            breakpoints_with_sequences,
            title="500bp Sequence Context Around Breakpoints"
        )
        
        # BCR-ABL specific visualizations
        if 'spectrum_analysis' in locals() and spectrum_analysis:
            # Plot fusion spectrum
            visualizer.plot_fusion_spectrum(
                spectrum_analysis,
                title="BCR-ABL Fusion Breakpoint Spectrum Analysis"
            )
            
            # Plot dominant fusion sequence
            if spectrum_analysis.get('dominant_fusion'):
                visualizer.plot_dominant_fusion_sequence(
                    spectrum_analysis['dominant_fusion'],
                    title="Dominant BCR-ABL Fusion Sequence"
                )
    
    # Gene fusion schematic (load from CSV - only needs positions, not sequences)
    # This is outside the sequence check since we only need positions
    fusion_path = data_dir / "bcr_abl_fusion_sequences.csv"
    fusion_schematic_df = None
    
    if fusion_path.exists():
        try:
            fusion_schematic_df = pd.read_csv(fusion_path)
            logger.info(f"Loaded {len(fusion_schematic_df)} fusion records from CSV for schematic")
        except Exception as e:
            logger.warning(f"Could not load fusion data for schematic: {e}")
    elif 'fusion_df' in locals() and not fusion_df.empty and 'gene1_position' in fusion_df.columns:
        fusion_schematic_df = fusion_df
        logger.info(f"Using fusion_df for schematic: {len(fusion_schematic_df)} fusions")
    
    if fusion_schematic_df is not None and not fusion_schematic_df.empty:
        logger.info(f"Creating schematic with {len(fusion_schematic_df)} fusion connections")
        logger.info("=" * 80)
        logger.info("Creating gene fusion schematic")
        logger.info("=" * 80)
        
        structure_fetcher = GeneStructureFetcher()
        
        # Get gene structures (cache these)
        structure_cache = data_dir / "gene_structures.json"
        
        if structure_cache.exists():
            logger.info(f"Loading gene structures from cache: {structure_cache}")
            with open(structure_cache, 'r') as f:
                structures = json.load(f)
                bcr_structure = structures.get('BCR')
                abl1_structure = structures.get('ABL1')
        else:
            bcr_structure = structure_fetcher.get_gene_structure('BCR')
            abl1_structure = structure_fetcher.get_gene_structure('ABL1')
            # Cache structures
            with open(structure_cache, 'w') as f:
                json.dump({'BCR': bcr_structure, 'ABL1': abl1_structure}, f, indent=2)
            logger.info(f"Cached gene structures to {structure_cache}")
        
        if bcr_structure and abl1_structure:
            visualizer.plot_gene_fusion_schematic(
                fusion_schematic_df,
                bcr_structure,
                abl1_structure,
                title="BCR-ABL Fusion Schematic\n(All Fusion Connections Overlaid - Zoomed to Breakpoint Regions)"
            )
            logger.info("Gene fusion schematic created successfully")
        else:
            logger.warning("Could not fetch gene structures for schematic")
        
        # Plot BCR vs ABL1 breakpoint distribution comparison
        if not breakpoints_with_sequences.empty:
            # Filter for BCR-ABL only
            bcr_abl_bps = breakpoints_with_sequences[
                breakpoints_with_sequences['gene'].isin(['BCR', 'ABL1'])
            ]
            if not bcr_abl_bps.empty:
                visualizer.plot_breakpoint_distribution_comparison(
                    bcr_abl_bps,
                    title="BCR vs ABL1 Breakpoint Distribution Comparison"
                )
    
    # Step 8: Generate report
    logger.info("=" * 80)
    logger.info("Step 8: Generating analysis report")
    logger.info("=" * 80)
    
    report_path = output_dir / f"analysis_report_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
    with open(report_path, 'w') as f:
        f.write("=" * 80 + "\n")
        f.write("Chromosomal Translocation Analysis Report\n")
        f.write("=" * 80 + "\n\n")
        f.write(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n\n")
        
        f.write("SUMMARY STATISTICS\n")
        f.write("-" * 80 + "\n")
        if summary_stats:
            f.write(f"Total Breakpoints: {summary_stats.get('total_breakpoints', 'N/A')}\n")
            f.write(f"Unique Chromosomes: {summary_stats.get('unique_chromosomes', 'N/A')}\n")
            f.write(f"Unique Genes: {summary_stats.get('unique_genes', 'N/A')}\n")
            if 'position_stats' in summary_stats:
                pos_stats = summary_stats['position_stats']
                f.write(f"\nPosition Statistics:\n")
                f.write(f"  Mean: {pos_stats.get('mean', 'N/A'):,.0f}\n")
                f.write(f"  Median: {pos_stats.get('median', 'N/A'):,.0f}\n")
                f.write(f"  Std Dev: {pos_stats.get('std', 'N/A'):,.0f}\n")
                f.write(f"  Range: {pos_stats.get('min', 'N/A'):,.0f} - {pos_stats.get('max', 'N/A'):,.0f}\n")
        
        f.write("\n\nDIVERSITY METRICS\n")
        f.write("-" * 80 + "\n")
        if diversity_results:
            if 'shannon_diversity' in diversity_results:
                f.write(f"Shannon Diversity Index: {diversity_results['shannon_diversity']:.3f}\n")
            if 'simpson_diversity' in diversity_results:
                f.write(f"Simpson Diversity Index: {diversity_results['simpson_diversity']:.3f}\n")
            f.write(f"Positional Standard Deviation: {diversity_results.get('positional_std', 'N/A'):,.0f} bp\n")
            f.write(f"Positional Range: {diversity_results.get('positional_range', 'N/A'):,.0f} bp\n")
            f.write(f"Unique Positions: {diversity_results.get('unique_positions', 'N/A')}\n")
        
        f.write("\n\nDOMINANT POSITIONS\n")
        f.write("-" * 80 + "\n")
        if not dominant_df.empty:
            f.write(f"Top 10 Dominant Positions:\n\n")
            for idx, row in dominant_df.head(10).iterrows():
                f.write(f"  {idx+1}. Chr {row['chromosome']}: {row['window_start']:,}-{row['window_end']:,}\n")
                f.write(f"     Breakpoints: {row['breakpoint_count']}\n")
                f.write(f"     Mean Position: {row['mean_position']:,.0f}\n")
                if row.get('genes'):
                    f.write(f"     Genes: {', '.join(row['genes'])}\n")
                f.write("\n")
        
        f.write("\n\nHOTSPOTS\n")
        f.write("-" * 80 + "\n")
        if not hotspots_df.empty:
            f.write(f"Total Hotspots Identified: {len(hotspots_df)}\n")
            f.write(f"Total Breakpoints in Hotspots: {hotspots_df['breakpoint_count'].sum()}\n")
        else:
            f.write("No hotspots identified.\n")
        
        f.write("\n\nBREAKPOINT SITES WITH SEQUENCE CONTEXT\n")
        f.write("-" * 80 + "\n")
        if 'site_analysis_df' in locals() and not site_analysis_df.empty:
            f.write(f"Total Unique Breakpoint Sites: {len(site_analysis_df)}\n\n")
            f.write("Top 10 Breakpoint Sites:\n\n")
            for idx, row in site_analysis_df.head(10).iterrows():
                f.write(f"  {idx+1}. Chr {row['chromosome']} - {row['gene']}\n")
                f.write(f"     Position: {row['breakpoint_position']:,}\n")
                f.write(f"     Data Points: {row['breakpoint_count']}\n")
                f.write(f"     Position Range: {row.get('position_range', 'N/A')}\n")
                f.write(f"     Unique Positions: {row.get('unique_positions', 'N/A')}\n")
                f.write(f"     Sequence Length: {row.get('sequence_length', 0)}bp\n")
                f.write("\n")
        else:
            f.write("No breakpoint site analysis available.\n")
        
        f.write("\n\nDATA POINT SUMMARY\n")
        f.write("-" * 80 + "\n")
        f.write(f"Total Data Points: {len(processed_breakpoints):,}\n")
        if 'chromosome' in processed_breakpoints.columns:
            f.write(f"Data Points by Chromosome:\n")
            chrom_counts = processed_breakpoints['chromosome'].value_counts()
            for chrom, count in chrom_counts.items():
                f.write(f"  Chr {chrom}: {count} data points\n")
        if 'gene' in processed_breakpoints.columns:
            f.write(f"\nData Points by Gene:\n")
            gene_counts = processed_breakpoints['gene'].value_counts()
            for gene, count in gene_counts.items():
                f.write(f"  {gene}: {count} data points\n")
        
        f.write("\n\nBCR-ABL FUSION ANALYSIS\n")
        f.write("-" * 80 + "\n")
        if 'spectrum_analysis' in locals() and spectrum_analysis:
            spec = spectrum_analysis
            f.write(f"Total BCR-ABL Fusions: {spec['total_fusions']}\n")
            f.write(f"Unique Fusion Sites: {spec['unique_fusion_sites']}\n")
            f.write(f"Single Dominant Breakpoint: {'YES' if spec['is_dominant'] else 'NO (SPECTRUM)'}\n")
            f.write(f"Spectrum Diversity: {spec['spectrum_diversity']:.3f}\n\n")
            
            if spec['dominant_fusion']:
                dom = spec['dominant_fusion']
                f.write("DOMINANT FUSION:\n")
                f.write(f"  BCR Position (Chr22): {dom['gene1_position']:,}\n")
                f.write(f"  ABL1 Position (Chr9): {dom['gene2_position']:,}\n")
                f.write(f"  Frequency: {dom['count']} fusions ({dom['percentage']:.1f}%)\n")
                f.write(f"  Breakpoint in Fusion Sequence: Position {dom['breakpoint_in_sequence']}\n")
                f.write(f"  Fusion Sequence Length: {len(dom['representative_sequence']) if dom['representative_sequence'] else 0}bp\n\n")
            
            f.write("Top 10 Fusion Sites:\n")
            for site in spec['fusion_distribution'][:10]:
                f.write(f"  {site['rank']}. BCR {site['gene1_position']:,} + ABL1 {site['gene2_position']:,} "
                       f"({site['count']} fusions, {site['percentage']:.1f}%)\n")
        else:
            f.write("Fusion analysis not available.\n")
    
    logger.info(f"Saved analysis report to {report_path}")
    
    logger.info("=" * 80)
    logger.info("Analysis Complete!")
    logger.info("=" * 80)
    logger.info(f"Results saved to: {output_dir}")
    logger.info(f"Figures saved to: {visualizer.output_dir}")
    logger.info(f"Processed data saved to: {data_dir}")


if __name__ == "__main__":
    main()

