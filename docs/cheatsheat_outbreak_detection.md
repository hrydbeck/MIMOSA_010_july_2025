# 🚀 MIMOSA Outbreak Detection - Quick Reference

## 🧹 Reset System

```bash
# Clean all intermediate files and alerts
python3 outbreak_detection/reset_outbreak_detection.py

# Or use bash version
./outbreak_detection/reset_outbreak_detection.sh
```

## 🔍 Run Outbreak Detection

### Standard Analysis

```bash
python outbreak_detection/outbreak_detector.py \
 --input-dir /mnt/produktion/Klinisk_Mikrobiologi/MIMOSA/EQA_INSSIGHT/jasen_results/ \
 --base-dir /home/halfdan/projects_u_22_04/MIMOSA_010_july_2025 \
 --config outbreak_detection/config.json \
 --organism saureus
```

### Test with Local Data

```bash
python outbreak_detection/outbreak_detector.py \
 --input-dir /home/halfdan/projects_u_22_04/jasen/results_K_pneumoniae_EQA_INSSIGHT/ \
 --base-dir /home/halfdan/projects_u_22_04/MIMOSA_010_july_2025 \
 --config outbreak_detection/config.json \
 --organism kpneumoniae
```

## ⚡ Fast Outbreak Detection (New!)

### With Timing Comparison

```bash
cd outbreak_detection/fast_profiles
python fast_outbreak_detection.py \
 --profile-file /path/to/profiles.tsv \
 --organism "S. aureus" \
 --threshold 10 \
 --timing-comparison \
 --base-dir /path/to/reportree/files
```

### Quick Analysis (No ReporTree comparison)

```bash
python fast_outbreak_detection.py \
 --profile-file /path/to/profiles.tsv \
 --organism "K. pneumoniae" \
 --threshold 15
```

## 📁 Output Locations

- **ReporTree alerts**: `outbreak_detection/alerts/reportree/`
- **Fast profiles alerts**: `outbreak_detection/alerts/fast_profiles/`
- **Intermediate files**: `outbreak_detection/intermediate_files/`

## 📖 Full Documentation

- [Complete outbreak detection guide](outbreak_detection/README.md)
- [File copying and backup](outbreak_detection/FILE_COPYING_GUIDE.md)
- [ReporTree version comparison](outbreak_detection/REPORTREE_VERSION_COMPARISON.md)
