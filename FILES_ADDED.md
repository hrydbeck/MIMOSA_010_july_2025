# Files Added in This PR

## Core Outbreak Detection System

- `outbreak_detection/outbreak_detector.py` - Main orchestration and workflow management
- `outbreak_detection/reportree_processor.py` - ReporTree Docker integration and processing
- `outbreak_detection/config.json` - Centralized configuration for thresholds and settings

## Fast Profiles Module

- `outbreak_detection/fast_profiles/append_profiles_to_npy.py` - Profile data management
- `outbreak_detection/fast_profiles/compare_new_to_ref.py` - Genomic distance comparison
- `outbreak_detection/fast_profiles/convert_profiles_to_npy.py` - Data format conversion
- `outbreak_detection/fast_profiles/run_compare_and_alert.py` - Alert generation logic

## Supporting Files

- `outbreak_detection/README.md` - Complete documentation and usage guide
- `outbreak_detection/requirements.txt` - Python dependencies
- `outbreak_detection/test_outbreak_detection.py` - Unit tests and validation
- `scripts/process_jasen_json_outbreak.R` - R script for JSON processing

## System Utilities

- `outbreak_detection/reset_outbreak_detection.py` - Python system reset script
- `outbreak_detection/reset_outbreak_detection.sh` - Bash system reset script

## Output Directories

- `alerts/fast/.gitkeep` - Fast profile alerts output
- `alerts/reportree/.gitkeep` - ReporTree alerts output
- `outbreak_detection/fast_profiles/alerts/.gitkeep` - Fast profile working directory
- `outbreak_detection/fast_profiles/ref/.gitkeep` - Reference data directory
- `outbreak_detection/intermediate_files/.gitkeep` - Analysis intermediate files
- `outbreak_detection/alerts/fast_profiles/.gitkeep` - Consolidated fast profiles alerts
- `outbreak_detection/alerts/reportree/.gitkeep` - Consolidated ReporTree alerts

## Documentation Structure

- `docs/README.md` - Documentation index and navigation
- `docs/cheatsheat_outbreak_detection.md` - Quick reference commands
- `docs/outbreak_detection/README.md` - Complete outbreak detection guide (copy)
- `docs/outbreak_detection/FILE_COPYING_GUIDE.md` - File backup and copying configuration
- `docs/outbreak_detection/REPORTREE_VERSION_COMPARISON.md` - ReporTree version analysis

## Modified Files

- `.gitignore` - Added outbreak detection output patterns

---

**Total: 16 new files, 1 modified file**
**Impact: Zero risk to existing MIMOSA functionality**
