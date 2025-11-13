# 🚀 Add Outbreak Detection System

## 📋 Overview

This PR adds a comprehensive outbreak detection system to MIMOSA that integrates ReporTree phylogenetic analysis with fast profile comparison for genomic surveillance.

## 🆕 New Features

### Core System

- **Outbreak Detection Pipeline**: Complete workflow from JSON input to alert generation
- **ReporTree Integration**: Configurable phylogenetic clustering using Docker
- **Fast Profiles**: High-performance genomic profile comparison
- **Dual Alert System**: Both ReporTree and fast profile-based alerts
- **Configurable File Copying**: Backup system for analysis results

### Key Components

- `outbreak_detection/outbreak_detector.py` - Main orchestration system
- `outbreak_detection/reportree_processor.py` - ReporTree Docker integration
- `outbreak_detection/fast_profiles/` - Fast profile analysis suite
- `outbreak_detection/config.json` - Centralized configuration
- `scripts/process_jasen_json_outbreak.R` - R processing for ReporTree

## 🔧 Technical Details

### Dependencies

- Docker (for ReporTree v2.5.4)
- Python 3.8+ with numpy, pandas, pathlib
- R with required packages for JSON processing

### Configuration

- ReporTree distance thresholds (default: 10)
- Fast profile distance thresholds (default: 10)
- Organism-specific filtering
- File copying destinations for backup

### Input/Output

- **Input**: JSON files organized by organism subdirectories
- **Output**:
  - ReporTree clusters and visualizations
  - Fast profile alerts
  - Analysis logs and metadata

## 🧪 Testing

- Unit tests in `outbreak_detection/test_outbreak_detection.py`
- Integration tested with sample data
- Docker environment validation

## 📁 File Organization

All new functionality is contained within:

- `outbreak_detection/` - New module (no impact on existing code)
- `alerts/` - Output directories
- `scripts/process_jasen_json_outbreak.R` - Single R script addition

## 🔄 Compatibility

- Zero impact on existing MIMOSA functionality
- Self-contained module design
- Optional integration with existing workflows

## 🚀 Usage

```bash
python outbreak_detection/outbreak_detector.py \
  --input-dir /path/to/json/files \
  --base-dir /path/to/MIMOSA \
  --config outbreak_detection/config.json
```

## 📝 Documentation

- Complete README in `outbreak_detection/README.md`
- Configuration examples and usage instructions
- Architecture overview and component descriptions
