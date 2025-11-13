#!/usr/bin/env python3
"""
reproduce_hamming_distances.py

Reproduce Hamming distance and simplified distance matrices from profile data.
This demonstrates how ReporTree calculates distances from allelic profiles.
"""

import pandas as pd
import numpy as np
import argparse
import sys
from pathlib import Path
from typing import List, Dict, Tuple
import json
from datetime import datetime


def load_profile_data(profile_file: Path) -> pd.DataFrame:
    """Load profile data from TSV file."""
    try:
        df = pd.read_csv(profile_file, sep='\t', index_col=0)
        print(f"✅ Loaded profile data: {df.shape[0]} samples × {df.shape[1]} loci", file=sys.stderr)
        return df
    except Exception as e:
        print(f"❌ Error loading profile data: {e}", file=sys.stderr)
        sys.exit(1)


def calculate_hamming_distances(profiles: pd.DataFrame, missing_code: str = "0") -> pd.DataFrame:
    """Calculate Hamming distance matrix from allelic profiles."""
    samples = profiles.index.tolist()
    n_samples = len(samples)
    
    # Create distance matrix
    distance_matrix = np.zeros((n_samples, n_samples), dtype=np.int32)
    
    print(f"🧮 Calculating Hamming distances for {n_samples} samples...", file=sys.stderr)
    
    for i, sample_i in enumerate(samples):
        for j, sample_j in enumerate(samples):
            if i == j:
                distance_matrix[i, j] = 0
            elif i < j:  # Only calculate upper triangle
                # Get profiles for both samples
                profile_i = profiles.loc[sample_i]
                profile_j = profiles.loc[sample_j]
                
                # Count differences, excluding missing data
                differences = 0
                compared_loci = 0
                
                for locus_i, locus_j in zip(profile_i, profile_j):
                    # Skip if either has missing data
                    if str(locus_i) == missing_code or str(locus_j) == missing_code:
                        continue
                    
                    compared_loci += 1
                    if str(locus_i) != str(locus_j):
                        differences += 1
                
                distance_matrix[i, j] = differences
                distance_matrix[j, i] = differences  # Symmetric
                
                if (i * n_samples + j) % 50 == 0:
                    print(f"  Progress: {i * n_samples + j}/{n_samples * n_samples} comparisons", file=sys.stderr)
    
    # Create DataFrame with sample names
    hamming_df = pd.DataFrame(distance_matrix, index=samples, columns=samples)
    return hamming_df


def extract_close_pairs(hamming_df: pd.DataFrame, threshold: int = 50) -> List[Tuple[str, str, int]]:
    """Extract pairs of samples within distance threshold for simplified dist matrix."""
    close_pairs = []
    samples = hamming_df.index.tolist()
    
    for i, sample_i in enumerate(samples):
        for j, sample_j in enumerate(samples[i+1:], i+1):
            distance = hamming_df.loc[sample_i, sample_j]
            if distance <= threshold:
                close_pairs.append((sample_i, sample_j, distance))
    
    return close_pairs


def save_hamming_matrix(hamming_df: pd.DataFrame, output_dir: Path, prefix: str = "reproduced_hamming"):
    """Save Hamming distance matrix in ReporTree format."""
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Save full matrix (matching ReporTree _dist_hamming.tsv format)
    hamming_file = output_dir / f"{prefix}_dist_hamming.tsv"
    
    # Add "dists" column header like ReporTree
    hamming_df_with_header = hamming_df.copy()
    hamming_df_with_header.index.name = "dists"
    
    hamming_df_with_header.to_csv(hamming_file, sep='\t')
    print(f"💾 Saved Hamming matrix: {hamming_file}", file=sys.stderr)
    
    return hamming_file


def save_simplified_distances(close_pairs: List[Tuple[str, str, int]], 
                            output_dir: Path, prefix: str = "reproduced") -> Path:
    """Save simplified distance matrix in ReporTree _dist.tsv format."""
    output_dir.mkdir(parents=True, exist_ok=True)
    
    dist_file = output_dir / f"{prefix}_dist.tsv"
    
    with open(dist_file, 'w') as f:
        for sample1, sample2, distance in close_pairs:
            f.write(f"{sample1}\t{sample2}\t{distance}\n")
    
    print(f"💾 Saved simplified distances: {dist_file} ({len(close_pairs)} pairs)", file=sys.stderr)
    return dist_file


def compare_with_reference(reproduced_hamming: pd.DataFrame, reference_hamming_file: Path) -> Dict:
    """Compare reproduced matrix with ReporTree reference."""
    try:
        ref_df = pd.read_csv(reference_hamming_file, sep='\t', index_col=0)
        
        # Find common samples
        common_samples = set(reproduced_hamming.index) & set(ref_df.index)
        common_samples = sorted(list(common_samples))
        
        if not common_samples:
            print("⚠️ No common samples found between reproduced and reference matrices", file=sys.stderr)
            return {}
        
        print(f"🔍 Comparing {len(common_samples)} common samples", file=sys.stderr)
        
        # Extract common submatrices
        repro_sub = reproduced_hamming.loc[common_samples, common_samples]
        ref_sub = ref_df.loc[common_samples, common_samples]
        
        # Calculate differences
        differences = []
        matches = 0
        total_comparisons = 0
        
        for i, sample1 in enumerate(common_samples):
            for j, sample2 in enumerate(common_samples[i+1:], i+1):
                repro_dist = repro_sub.loc[sample1, sample2]
                ref_dist = ref_sub.loc[sample1, sample2]
                
                total_comparisons += 1
                if repro_dist == ref_dist:
                    matches += 1
                else:
                    differences.append({
                        'sample1': sample1,
                        'sample2': sample2,
                        'reproduced': repro_dist,
                        'reference': ref_dist,
                        'diff': abs(repro_dist - ref_dist)
                    })
        
        accuracy = (matches / total_comparisons) * 100 if total_comparisons > 0 else 0
        
        comparison = {
            'common_samples': len(common_samples),
            'total_comparisons': total_comparisons,
            'matches': matches,
            'accuracy_percent': accuracy,
            'differences': differences[:10]  # Show first 10 differences
        }
        
        print(f"📊 Comparison results:", file=sys.stderr)
        print(f"  - Accuracy: {accuracy:.1f}% ({matches}/{total_comparisons})", file=sys.stderr)
        print(f"  - Differences: {len(differences)} pairs", file=sys.stderr)
        
        return comparison
        
    except Exception as e:
        print(f"⚠️ Could not compare with reference: {e}", file=sys.stderr)
        return {}


def main():
    parser = argparse.ArgumentParser(description="Reproduce Hamming distances from profile data")
    parser.add_argument("--profile-file", required=True, help="Input profile file (.tsv)")
    parser.add_argument("--output-dir", required=True, help="Output directory")
    parser.add_argument("--reference-hamming", help="Reference Hamming distance file for comparison")
    parser.add_argument("--missing-code", default="0", help="Missing data code (default: 0)")
    parser.add_argument("--threshold", type=int, default=50, help="Distance threshold for simplified matrix")
    parser.add_argument("--prefix", default="reproduced", help="Output file prefix")
    
    args = parser.parse_args()
    
    profile_file = Path(args.profile_file)
    output_dir = Path(args.output_dir)
    
    # Load profile data
    profiles = load_profile_data(profile_file)
    
    # Calculate Hamming distances
    print(f"🔄 Starting Hamming distance calculation...", file=sys.stderr)
    hamming_matrix = calculate_hamming_distances(profiles, args.missing_code)
    
    # Save Hamming matrix
    hamming_file = save_hamming_matrix(hamming_matrix, output_dir, args.prefix)
    
    # Extract close pairs for simplified distance matrix
    close_pairs = extract_close_pairs(hamming_matrix, args.threshold)
    simplified_file = save_simplified_distances(close_pairs, output_dir, args.prefix)
    
    # Generate summary statistics
    distances = hamming_matrix.values.astype(float)
    np.fill_diagonal(distances, np.nan)  # Exclude self-distances
    valid_distances = distances[~np.isnan(distances)]
    
    summary = {
        'n_samples': len(profiles),
        'n_loci': len(profiles.columns),
        'n_comparisons': len(profiles) * (len(profiles) - 1) // 2,
        'min_distance': int(valid_distances.min()) if len(valid_distances) > 0 else None,
        'max_distance': int(valid_distances.max()) if len(valid_distances) > 0 else None,
        'mean_distance': float(valid_distances.mean()) if len(valid_distances) > 0 else None,
        'median_distance': float(np.median(valid_distances)) if len(valid_distances) > 0 else None,
        'pairs_within_threshold': len(close_pairs),
        'threshold_used': args.threshold,
        'missing_code': args.missing_code,
        'timestamp': datetime.now().isoformat()
    }
    
    # Compare with reference if provided
    if args.reference_hamming:
        comparison = compare_with_reference(hamming_matrix, Path(args.reference_hamming))
        summary['comparison'] = comparison
    
    # Save summary
    summary_file = output_dir / f"{args.prefix}_summary.json"
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    
    # Print results
    print(f"\n🎉 Distance matrices reproduced successfully!", file=sys.stderr)
    print(f"📊 Summary:", file=sys.stderr)
    print(f"  - Samples: {summary['n_samples']}", file=sys.stderr)
    print(f"  - Loci: {summary['n_loci']}", file=sys.stderr)
    print(f"  - Distance range: {summary['min_distance']} - {summary['max_distance']}", file=sys.stderr)
    print(f"  - Pairs ≤{args.threshold} differences: {summary['pairs_within_threshold']}", file=sys.stderr)
    print(f"📁 Files generated:", file=sys.stderr)
    print(f"  - {hamming_file.name}", file=sys.stderr)
    print(f"  - {simplified_file.name}", file=sys.stderr)
    print(f"  - {summary_file.name}", file=sys.stderr)
    
    return 0


if __name__ == "__main__":
    sys.exit(main())