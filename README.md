# Chromosomal Translocation Analysis

This project analyzes chromosomal translocation breakpoints in cancer, with a focus on identifying dominant positions and measuring diversity in translocation locations. The analysis uses publicly available datasets and APIs to investigate patterns in translocation events, such as BCR-ABL translocations in chronic myeloid leukemia (CML).

## Project Structure

```
patient-identification/
├── config.yaml              # Configuration file
├── requirements.txt         # Python dependencies
├── main.py                  # Main analysis script
├── README.md               # This file
├── data/
│   ├── raw/                # Raw data from APIs
│   └── processed/          # Processed breakpoint data
├── src/
│   ├── __init__.py
│   ├── logger_config.py    # Logging configuration
│   ├── data_fetcher.py     # Data fetching from APIs
│   ├── analyzer.py         # Breakpoint analysis
│   └── visualizer.py       # Visualization functions
├── analysis/               # Additional analysis scripts
├── outputs/
│   ├── figures/            # Generated plots
│   └── reports/            # Analysis reports
└── logs/                   # Log files
```

## Features

- **Data Fetching**: Automated data retrieval from public APIs (GDC, COSMIC, etc.)
- **Breakpoint Analysis**: Extraction and processing of translocation breakpoints
- **Hotspot Identification**: Detection of recurrent translocation hotspots
- **Diversity Metrics**: Calculation of Shannon/Simpson diversity indices
- **Dominant Position Analysis**: Identification of most frequent translocation sites
- **Visualization**: Comprehensive plots and charts
- **Logging**: Full logging and progress tracking throughout

## Installation

1. Clone or navigate to the project directory:
```bash
cd /Users/matthewpenner/Cambridge/trans/patient-identification
```

2. Create a virtual environment (recommended):
```bash
python -m venv venv
source venv/bin/activate  # On macOS/Linux
# or
venv\Scripts\activate  # On Windows
```

3. Install dependencies:
```bash
pip install -r requirements.txt
```

## Configuration

Edit `config.yaml` to configure:
- API endpoints and settings
- Cancer types and genes of interest
- Analysis parameters (window size, minimum breakpoints, etc.)
- Logging level and output settings

### Example Configuration

The default configuration focuses on:
- **Cancer Types**: Chronic Myeloid Leukemia, ALL, AML
- **Genes of Interest**: BCR, ABL1, MLL, TEL, AML1
- **Reference Genome**: GRCh38
- **Window Size**: 1000 bp for clustering

## Usage

Run the main analysis script:

```bash
python main.py
```

The script will:
1. Fetch data from configured APIs
2. Extract and process breakpoint coordinates
3. Identify translocation hotspots
4. Analyze dominant positions
5. Calculate diversity metrics
6. Generate visualizations
7. Create an analysis report

### Output Files

- **Processed Data**: `data/processed/processed_breakpoints.csv`
- **Hotspots**: `data/processed/hotspots.csv`
- **Dominant Positions**: `data/processed/dominant_positions.csv`
- **Diversity Metrics**: `outputs/reports/diversity_metrics.json`
- **Summary Statistics**: `outputs/reports/summary_statistics.json`
- **Analysis Report**: `outputs/reports/analysis_report_YYYYMMDD_HHMMSS.txt`
- **Figures**: `outputs/figures/*.png`
- **Logs**: `logs/translocation_analysis.log`

## Data Sources

### Genomic Data Commons (GDC)
- **URL**: https://api.gdc.cancer.gov
- **Access**: Public API, no authentication required
- **Data**: TCGA and other cancer genomics datasets

### COSMIC (Catalogue of Somatic Mutations in Cancer)
- **URL**: https://cancer.sanger.ac.uk/cosmic
- **Access**: Requires registration and API key
- **Data**: Comprehensive cancer mutation database

### Mitelman Database
- **URL**: https://cgap.nci.nih.gov/Chromosomes/Mitelman
- **Access**: Public download
- **Data**: Chromosome aberrations and gene fusions

## Analysis Methods

### Hotspot Identification
Breakpoints are clustered within a configurable window size (default: 1000 bp). Regions with at least N breakpoints (default: 3) are identified as hotspots.

### Diversity Metrics
- **Shannon Diversity Index**: Measures positional diversity
- **Simpson Diversity Index**: Alternative diversity measure
- **Positional Statistics**: Standard deviation, range, unique positions

### Dominant Positions
Genomic regions with the highest frequency of translocation breakpoints are identified and ranked.

## Logging

All operations are logged with timestamps and progress tracking:
- Console output for real-time monitoring
- Log file: `logs/translocation_analysis.log`
- Progress bars using `tqdm` for long-running operations

## Example Results

The analysis will identify:
- **Dominant Positions**: Most frequent translocation sites (e.g., BCR breakpoint cluster region)
- **Hotspots**: Recurrent translocation regions
- **Diversity**: Measure of how spread out or clustered breakpoints are
- **Gene Distribution**: Frequency of translocations by gene

## Extending the Project

### Adding New Data Sources
1. Create a new fetcher class in `src/data_fetcher.py`
2. Add configuration in `config.yaml`
3. Integrate into `TranslocationDataFetcher`

### Custom Analysis
Add new analysis functions to `src/analyzer.py` and call them from `main.py`

### Additional Visualizations
Extend `src/visualizer.py` with new plotting functions

## Requirements

- Python 3.8+
- See `requirements.txt` for full dependency list

## License

This project is for research purposes. Please ensure compliance with data usage policies from respective data sources.

## Notes

- Some APIs may require registration or have rate limits
- Data structures may vary between sources and may require adjustment
- The current implementation includes sample data generation for demonstration when APIs are unavailable

## Troubleshooting

- **No data fetched**: Check API endpoints in `config.yaml` and network connectivity
- **Import errors**: Ensure all dependencies are installed (`pip install -r requirements.txt`)
- **Empty results**: Verify that data sources are enabled and filters are correct

## Contact

For questions or issues, please refer to the project documentation or log files.

