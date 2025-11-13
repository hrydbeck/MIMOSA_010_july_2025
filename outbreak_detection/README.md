# MIMOSA Outbreak Detection System

This system provides automated outbreak detection functionality for MIMOSA. It processes Jasen JSON files through R scripts and runs ReporTree and fast_profiles analyses in parallel to generate alerts.

## Overview

The outbreak detection system consists of several components:

1. **JSON Processing**: R script (`process_jasen_json_outbreak.R`) that extracts cgMLST profiles from Jasen JSON files
2. **ReporTree Analysis**: Python script (`reportree_processor.py`) that runs phylogenetic analysis using Docker
3. **Fast Profiles**: Python scripts for rapid profile comparison and alert generation
4. **Distance Matrix Generation**: Comprehensive pairwise allelic distance analysis for all samples
5. **Main Orchestrator**: Central coordinator (`outbreak_detector.py`) that manages the entire workflow

## Directory Structure

```
MIMOSA_010_july_2025/
├── alerts/                        # Timestamped alert outputs
│   ├── reportree/                # ReporTree analysis alerts
│   └── fast/                     # Fast profiles alerts
└── outbreak_detection/
    ├── config.json               # Configuration file
    ├── requirements.txt          # Python dependencies
    ├── outbreak_detector.py     # Main orchestration script
    ├── reportree_processor.py   # ReporTree analysis handler
    ├── test_outbreak_detection.py # Test script
    ├── fast_profiles/            # Fast profile comparison system
    │   ├── ref/                  # Reference profile databases
    │   ├── compare_new_to_ref.py # Profile comparison
    │   ├── convert_profiles_to_npy.py # Convert TSV to numpy
    │   ├── append_profiles_to_npy.py # Update reference
    │   ├── run_compare_and_alert.py # Alert generation
    │   └── generate_distance_matrix.py # Distance matrix generation
    └── intermediate_files/       # Processing intermediate files
        ├── profiles_for_reportree/ # R script outputs
        ├── clusters/             # ReporTree outputs
        └── distance_matrices/    # Pairwise distance analysis results
```

## Prerequisites

1. **R Environment**: R with required packages (rjson, readr, dplyr, tibble, tidyr, lubridate)
2. **Docker**: For running ReporTree analysis
3. **Python 3.7+**: With numpy for fast profile processing

## Installation

1. Install R dependencies:

```bash
R -e "install.packages(c('rjson', 'readr', 'dplyr', 'tibble', 'tidyr', 'lubridate'))"
```

2. Install Python dependencies:

```bash
cd outbreak_detection
pip install -r requirements.txt
```

3. Ensure Docker is installed and the ReporTree image is available:

```bash
docker pull insapathogenomics/reportree
```

## Distance Matrix Generation

The outbreak detection system can generate comprehensive distance matrices showing pairwise allelic differences between all samples. This feature provides:

### **Key Features:**

- **Pairwise Comparison**: All-vs-all sample distance calculation
- **Multiple Formats**: CSV matrices, numpy arrays, and summary statistics
- **Threshold Analysis**: Pre-configured threshold reports (0, 5, 10, 15, 20, 25, 50 differences)
- **Reference Integration**: Combines new samples with historical reference data
- **Performance Optimized**: Block-based processing for large datasets

### **Output Files:**

- `distance_matrix_<organism>_<timestamp>_distances.csv` - Full distance matrix
- `distance_matrix_<organism>_<timestamp>_comparable_loci.csv` - Number of comparable loci per pair
- `distance_matrix_<organism>_<timestamp>_percent_differences.csv` - Percentage differences
- `distance_matrix_<organism>_<timestamp>_threshold_report.md` - Human-readable analysis
- `distance_matrix_<organism>_<timestamp>_summary.json` - Analysis metadata

### **Use Cases:**

- **Outbreak Investigation**: Identify closely related samples across different time points
- **Quality Control**: Validate fast_profiles alerts with comprehensive distance data
- **Phylogenetic Preparation**: Generate distance data for downstream phylogenetic analysis
- **Surveillance**: Monitor genomic diversity trends over time

### **Configuration:**

```json
"distance_matrix": {
  "enabled": true,
  "generate_for_fast_profiles": true,
  "include_reference_data": true,
  "threshold_analysis": [0, 5, 10, 15, 20, 25, 50],
  "save_formats": ["csv", "numpy", "summary"]
}
```

## Configuration

Edit `config.json` to customize:

- **Thresholds**: Distance thresholds for ReporTree and fast_profiles
- **Organism-specific settings**: Different thresholds per organism
- **SMTP settings**: For email alerts
- **Docker settings**: Image names and timeouts

## Usage

### Basic Usage

Run outbreak detection on a directory of JSON files:

```bash
python3 outbreak_detection/outbreak_detector.py \
    --input-dir /path/to/jasen/json/files \
    --base-dir /path/to/MIMOSA_010_july_2025 \
    --config outbreak_detection/config.json
```

### Input Directory Structure

The input directory should be organized by organism:

```
input_dir/
├── staphylococcus_aureus/
│   ├── sample_001.json
│   ├── sample_002.json
│   └── sample_003.json
└── enterococcus_faecium/
    ├── sample_004.json
    └── sample_005.json
```

### Command Line Options

- `--input-dir`: Directory containing JSON files organized by organism
- `--base-dir`: MIMOSA base directory (contains scripts/ and outbreak_detection/)
- `--config`: Configuration file (optional)
- `--reportree-threshold`: Distance threshold for ReporTree (default: 10)
- `--fast-threshold`: Distance threshold for fast_profiles (default: 10)
- `--verbose`: Enable verbose logging

## Testing

Run the test suite with sample data:

```bash
python3 outbreak_detection/test_outbreak_detection.py \
    --base-dir /path/to/MIMOSA_010_july_2025 \
    --keep-files  # Optional: keep test files for inspection
```

This will:

1. Create sample JSON files
2. Run the complete outbreak detection workflow
3. Show generated output files

## Workflow Details

### Step 1: JSON Processing

- R script processes Jasen JSON files
- Extracts cgMLST allele profiles
- Generates enhanced metadata with Swedish regions
- Outputs TSV files for downstream analysis

### Step 2: Parallel Analysis

- **ReporTree**: Phylogenetic analysis with MSTreeV2 method
- **Fast Profiles**: Rapid profile comparison against reference database

### Step 3: Alert Generation

- Identifies close matches below distance threshold
- Generates JSON and TSV alert files
- Sends email notifications (if configured)
- Updates reference databases with new profiles

## Output Files

### Profiles

- `intermediate_files/profiles_for_reportree/<organism>/cgmlst.profile.<organism>_<date>_<seq>`
- `intermediate_files/profiles_for_reportree/<organism>/metadata.tsv.<organism>_<date>_<seq>`

### Clusters

- `intermediate_files/clusters/<organism>/<label>/`
  - ReporTree analysis results
  - Partition files
  - GrapeTree visualizations

### Alerts

**ReporTree Alerts** (in `./alerts/reportree/`):

- `reportree_<organism>_<timestamp>.json` - ReporTree analysis results and cluster information
- `reportree_<organism>_<timestamp>.md` - Human-readable markdown summary with cluster visualization

**Fast Profiles Alerts** (in `./alerts/fast/`):

- `matches_<organism>_<timestamp>.tsv` - TSV format matches below threshold
- `alert_<organism>_<timestamp>.json` - JSON format alerts with detailed metadata
- `alert_<organism>_<timestamp>.md` - Human-readable markdown summary with risk assessment
- `outbreak_detection_summary_<timestamp>.json` - Summary of complete analysis run

### Reference Databases

- `fast_profiles/ref/<organism>/profiles.npy`
- `fast_profiles/ref/<organism>/samples.txt`
- `fast_profiles/ref/<organism>/loci.txt`

## Integration with MIMOSA

The outbreak detection system is designed to integrate with MIMOSA's existing infrastructure:

1. **JSON Input**: Compatible with Jasen JSON format used by MIMOSA
2. **R Processing**: Extends existing `process_jasen_json.R` with outbreak-specific features
3. **Alert Format**: JSON alerts can be consumed by MIMOSA frontend
4. **Database Updates**: Reference profiles can be integrated with MIMOSA's MongoDB

## Environmental Variables

For email notifications:

- `SMTP_HOST`: SMTP server hostname
- `SMTP_PORT`: SMTP server port (default: 587)
- `SMTP_USER`: SMTP username
- `SMTP_PASS`: SMTP password
- `ALERT_TO`: Email address for alerts

## Troubleshooting

### Common Issues

1. **R script fails**: Check R package installation
2. **Docker timeout**: Increase timeout in config.json
3. **Permission errors**: Ensure Docker user permissions are correct
4. **Missing reference**: Initial run creates reference automatically

### Logging

Use `--verbose` flag for detailed logging. Logs include:

- File processing status
- Docker command execution
- Parallel task completion
- Alert generation details

## Version Control and File Management

The outbreak detection system generates many intermediate and output files that should not be tracked in version control:

### Ignored Files (via .gitignore)

- `alerts/` - All timestamped alert outputs (ReporTree and fast profiles)
- `outbreak_detection/intermediate_files/` - R script outputs and ReporTree results
- `outbreak_detection/fast_profiles/ref/` - Reference databases (.npy, .txt files)
- `outbreak_detection/fast_profiles/backup/` - Backup files
- `test_outbreak_data/` - Test data directories
- `*.log` - Log files
- `*.npy` - Numpy arrays
- `*.bak` - Backup files

### Directory Structure Preservation

Essential directories are preserved in git using `.gitkeep` files:

- `intermediate_files/.gitkeep`
- `fast_profiles/alerts/.gitkeep`
- `fast_profiles/ref/.gitkeep`

This ensures the directory structure is maintained while excluding generated content.

## Performance Notes

- ReporTree analysis scales with sample count (O(n²))
- Fast profiles comparison is optimized with numpy arrays
- Parallel execution improves overall throughput
- Reference databases grow incrementally

## Future Enhancements

- Real-time monitoring with file watchers
- Web interface for alert management
- Machine learning-based outbreak prediction
- Integration with geographical data
- Advanced cluster validation algorithms

## License

This outbreak detection system extends MIMOSA and inherits its licensing terms.
