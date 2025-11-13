#!/usr/bin/env python3
"""
generate_distance_matrix.py

Generate a comprehensive distance matrix showing the number of allelic differences
between all pairs of samples in the fast_profiles analysis.

This provides a full pairwise comparison matrix that can be used for:
- Outbreak investigation
- Phylogenetic analysis preparation
- Quality control and validation
- Visual analysis of genomic relationships
"""

import numpy as np
import pandas as pd
import argparse
import sys
from pathlib import Path
from typing import List, Tuple, Optional, Dict
import json
from datetime import datetime


def load_profiles_tsv(filepath: str) -> Tuple[np.ndarray, List[str], List[str]]:
    """
    Load profiles from TSV file.
    Returns: (profiles_matrix, sample_names, locus_names)
    """
    try:
        with open(filepath, 'r') as f:
            lines = [line.strip() for line in f if line.strip()]
        
        if not lines:
            return np.array([]), [], []
        
        # Parse header
        header = lines[0].split('\t')
        if len(header) < 2:
            raise ValueError("Invalid TSV format: need at least sample ID and one locus")
        
        sample_col = header[0]  # Usually 'jasenid' or 'sample'
        locus_names = header[1:]  # All other columns are loci
        
        profiles = []
        sample_names = []
        
        for line in lines[1:]:
            parts = line.split('\t')
            if len(parts) != len(header):
                continue  # Skip malformed lines
            
            sample_names.append(parts[0])
            
            # Convert allele calls to integers, treating non-numeric as 0
            profile = []
            for allele in parts[1:]:
                try:
                    # Handle common missing allele representations
                    if allele in ['0', '', 'NA', 'NULL', '-']:
                        profile.append(0)
                    else:
                        profile.append(int(allele))
                except ValueError:
                    profile.append(0)  # Unknown alleles treated as missing
            
            profiles.append(profile)
        
        if not profiles:
            return np.array([]), [], []
        
        return np.array(profiles, dtype=np.int32), sample_names, locus_names
    
    except Exception as e:
        print(f"Error loading profiles from {filepath}: {e}", file=sys.stderr)
        return np.array([]), [], []


def load_reference_npy(ref_dir: str) -> Tuple[Optional[np.ndarray], Optional[List[str]], Optional[List[str]]]:
    """
    Load reference profiles from numpy files.
    Expected files: profiles.npy, samples.txt, loci.txt
    """
    ref_path = Path(ref_dir)
    
    profiles_file = ref_path / "profiles.npy"
    samples_file = ref_path / "samples.txt"
    loci_file = ref_path / "loci.txt"
    
    if not all(f.exists() for f in [profiles_file, samples_file, loci_file]):
        return None, None, None
    
    try:
        profiles = np.load(profiles_file)
        
        with open(samples_file, 'r') as f:
            samples = [line.strip() for line in f if line.strip()]
        
        with open(loci_file, 'r') as f:
            loci = [line.strip() for line in f if line.strip()]
        
        return profiles, samples, loci
    
    except Exception as e:
        print(f"Error loading reference data: {e}", file=sys.stderr)
        return None, None, None


def calculate_pairwise_distances(profiles: np.ndarray, sample_names: List[str], 
                                block_size: int = 1000) -> Tuple[np.ndarray, np.ndarray]:
    """
    Calculate pairwise distances between all samples.
    Returns: (distance_matrix, comparable_loci_matrix)
    """
    n_samples = profiles.shape[0]
    
    distances = np.full((n_samples, n_samples), -1, dtype=np.int32)
    comparable_loci = np.full((n_samples, n_samples), 0, dtype=np.int32)
    
    print(f"Calculating pairwise distances for {n_samples} samples...", file=sys.stderr)
    
    for i in range(n_samples):
        if i % 100 == 0:
            print(f"Progress: {i}/{n_samples} samples processed", file=sys.stderr)
        
        for j in range(i, n_samples):  # Only calculate upper triangle + diagonal
            prof_i = profiles[i]
            prof_j = profiles[j]
            
            # Find positions where both profiles have valid data (non-zero)
            valid_mask = (prof_i != 0) & (prof_j != 0)
            n_comparable = np.sum(valid_mask)
            
            if n_comparable == 0:
                # No comparable loci
                distances[i, j] = -1
                distances[j, i] = -1
                comparable_loci[i, j] = 0
                comparable_loci[j, i] = 0
            else:
                # Count differences in valid positions
                n_differences = np.sum((prof_i != prof_j) & valid_mask)
                
                distances[i, j] = n_differences
                distances[j, i] = n_differences
                comparable_loci[i, j] = n_comparable
                comparable_loci[j, i] = n_comparable
    
    print(f"Distance matrix calculation complete", file=sys.stderr)
    return distances, comparable_loci


def save_distance_matrix(distances: np.ndarray, comparable_loci: np.ndarray, 
                        sample_names: List[str], output_dir: Path, 
                        prefix: str = "distance_matrix") -> Dict[str, str]:
    """
    Save distance matrix in multiple formats.
    Returns dictionary of output file paths.
    """
    output_files = {}
    
    # 1. Save as CSV with sample names
    df_distances = pd.DataFrame(distances, index=sample_names, columns=sample_names)
    csv_file = output_dir / f"{prefix}_distances.csv"
    df_distances.to_csv(csv_file)
    output_files['distances_csv'] = str(csv_file)
    
    # 2. Save comparable loci matrix
    df_comparable = pd.DataFrame(comparable_loci, index=sample_names, columns=sample_names)
    comparable_file = output_dir / f"{prefix}_comparable_loci.csv"
    df_comparable.to_csv(comparable_file)
    output_files['comparable_loci_csv'] = str(comparable_file)
    
    # 3. Save percentage differences matrix
    with np.errstate(divide='ignore', invalid='ignore'):
        pct_differences = np.where(comparable_loci > 0, 
                                 (distances / comparable_loci) * 100, 
                                 np.nan)
    
    df_pct = pd.DataFrame(pct_differences, index=sample_names, columns=sample_names)
    pct_file = output_dir / f"{prefix}_percent_differences.csv"
    df_pct.to_csv(pct_file)
    output_files['percent_differences_csv'] = str(pct_file)
    
    # 4. Save as numpy arrays for fast loading
    np.save(output_dir / f"{prefix}_distances.npy", distances)
    np.save(output_dir / f"{prefix}_comparable_loci.npy", comparable_loci)
    output_files['distances_npy'] = str(output_dir / f"{prefix}_distances.npy")
    output_files['comparable_loci_npy'] = str(output_dir / f"{prefix}_comparable_loci.npy")
    
    # 5. Save sample order
    samples_file = output_dir / f"{prefix}_samples.txt"
    with open(samples_file, 'w') as f:
        for sample in sample_names:
            f.write(f"{sample}\n")
    output_files['samples_txt'] = str(samples_file)
    
    # 6. Create summary statistics
    valid_distances = distances[distances >= 0]
    summary = {
        'n_samples': len(sample_names),
        'n_comparisons': len(sample_names) * (len(sample_names) - 1) // 2,
        'min_distance': int(valid_distances.min()) if len(valid_distances) > 0 else None,
        'max_distance': int(valid_distances.max()) if len(valid_distances) > 0 else None,
        'mean_distance': float(valid_distances.mean()) if len(valid_distances) > 0 else None,
        'median_distance': float(np.median(valid_distances)) if len(valid_distances) > 0 else None,
        'timestamp': datetime.now().isoformat(),
        'files_generated': output_files
    }
    
    summary_file = output_dir / f"{prefix}_summary.json"
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    output_files['summary_json'] = str(summary_file)
    
    return output_files


def generate_threshold_report(distances: np.ndarray, comparable_loci: np.ndarray,
                            sample_names: List[str], thresholds: List[int] = None) -> str:
    """
    Generate a report showing sample pairs within different distance thresholds.
    """
    if thresholds is None:
        thresholds = [0, 5, 10, 15, 20, 25, 50]
    
    report_lines = []
    report_lines.append("# Distance Matrix Threshold Analysis")
    report_lines.append(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    report_lines.append(f"Total samples: {len(sample_names)}")
    report_lines.append("")
    
    n_samples = len(sample_names)
    total_pairs = n_samples * (n_samples - 1) // 2
    
    for threshold in thresholds:
        # Count pairs within threshold (excluding self-comparisons)
        mask = (distances >= 0) & (distances <= threshold)
        np.fill_diagonal(mask, False)  # Exclude diagonal
        n_pairs_within = np.sum(mask) // 2  # Divide by 2 since matrix is symmetric
        
        pct_within = (n_pairs_within / total_pairs) * 100 if total_pairs > 0 else 0
        
        report_lines.append(f"## Threshold ≤ {threshold} differences")
        report_lines.append(f"- Pairs within threshold: {n_pairs_within}/{total_pairs} ({pct_within:.1f}%)")
        
        if n_pairs_within > 0 and n_pairs_within <= 20:  # Show details for small numbers
            pairs = []
            for i in range(n_samples):
                for j in range(i + 1, n_samples):
                    if distances[i, j] >= 0 and distances[i, j] <= threshold:
                        pairs.append((sample_names[i], sample_names[j], 
                                    distances[i, j], comparable_loci[i, j]))
            
            pairs.sort(key=lambda x: x[2])  # Sort by distance
            report_lines.append("- Sample pairs:")
            for s1, s2, dist, comp in pairs:
                pct_diff = (dist / comp * 100) if comp > 0 else 0
                report_lines.append(f"  - {s1} ↔ {s2}: {dist} differences ({pct_diff:.1f}%, {comp} loci)")
        
        report_lines.append("")
    
    return "\n".join(report_lines)


def main():
    parser = argparse.ArgumentParser(description="Generate comprehensive distance matrix for fast_profiles")
    parser.add_argument("--input", required=True, help="Input TSV file with profiles")
    parser.add_argument("--ref-dir", help="Optional: Reference directory with .npy files to include")
    parser.add_argument("--output-dir", required=True, help="Output directory for distance matrix files")
    parser.add_argument("--prefix", default="distance_matrix", help="Prefix for output files")
    parser.add_argument("--block-size", type=int, default=1000, help="Block size for memory management")
    parser.add_argument("--thresholds", nargs='+', type=int, default=[0, 5, 10, 15, 20, 25, 50],
                       help="Distance thresholds for summary report")
    
    args = parser.parse_args()
    
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Load new profiles
    print(f"Loading profiles from {args.input}...", file=sys.stderr)
    new_profiles, new_samples, new_loci = load_profiles_tsv(args.input)
    if new_profiles.size == 0:
        print("No profiles loaded from input file", file=sys.stderr)
        return 1
    
    all_profiles = new_profiles
    all_samples = new_samples
    all_loci = new_loci
    
    # Optionally include reference profiles
    if args.ref_dir:
        print(f"Loading reference profiles from {args.ref_dir}...", file=sys.stderr)
        ref_profiles, ref_samples, ref_loci = load_reference_npy(args.ref_dir)
        if ref_profiles is not None:
            # Check loci compatibility
            if len(new_loci) != len(ref_loci):
                print(f"Warning: Loci count mismatch. New: {len(new_loci)}, Ref: {len(ref_loci)}", 
                      file=sys.stderr)
                # Use the smaller set of loci
                min_loci = min(len(new_loci), len(ref_loci))
                new_profiles = new_profiles[:, :min_loci]
                ref_profiles = ref_profiles[:, :min_loci]
                all_loci = new_loci[:min_loci]
            
            # Combine new and reference profiles
            all_profiles = np.vstack([new_profiles, ref_profiles])
            all_samples = new_samples + ref_samples
            print(f"Combined {len(new_samples)} new + {len(ref_samples)} reference samples", file=sys.stderr)
    
    print(f"Total samples for distance matrix: {len(all_samples)}", file=sys.stderr)
    print(f"Number of loci: {all_profiles.shape[1]}", file=sys.stderr)
    
    # Calculate distance matrix
    distances, comparable_loci = calculate_pairwise_distances(all_profiles, all_samples, args.block_size)
    
    # Save results
    print(f"Saving distance matrix to {output_dir}...", file=sys.stderr)
    output_files = save_distance_matrix(distances, comparable_loci, all_samples, 
                                      output_dir, args.prefix)
    
    # Generate threshold report
    report = generate_threshold_report(distances, comparable_loci, all_samples, args.thresholds)
    report_file = output_dir / f"{args.prefix}_threshold_report.md"
    with open(report_file, 'w') as f:
        f.write(report)
    output_files['threshold_report'] = str(report_file)
    
    # Print summary
    print("\n🎉 Distance matrix generation complete!", file=sys.stderr)
    print(f"📊 Matrix size: {len(all_samples)} × {len(all_samples)}", file=sys.stderr)
    print(f"📁 Output directory: {output_dir}", file=sys.stderr)
    print("\n📋 Files generated:", file=sys.stderr)
    for desc, filepath in output_files.items():
        print(f"  - {desc}: {Path(filepath).name}", file=sys.stderr)
    
    return 0


if __name__ == "__main__":
    sys.exit(main())