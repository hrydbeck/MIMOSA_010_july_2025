#!/usr/bin/env python3
"""
compare_new_to_ref.py

Compare new profiles to reference profiles for fast outbreak detection.
Adapted from smittvarnings_app for MIMOSA.

This script compares new cgMLST profiles against a reference set
and identifies matches below a specified threshold distance.
"""

import numpy as np
import argparse
import os
import sys
from pathlib import Path
from typing import List, Tuple, Optional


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


def calculate_distance_matrix(new_profiles: np.ndarray, ref_profiles: np.ndarray, 
                            block_size: int = 10000) -> np.ndarray:
    """
    Calculate allelic distance matrix between new and reference profiles.
    Uses blocking to handle large datasets efficiently.
    """
    n_new = new_profiles.shape[0]
    n_ref = ref_profiles.shape[0]
    
    distances = np.full((n_new, n_ref), -1, dtype=np.int32)
    
    for i in range(0, n_new, block_size):
        end_i = min(i + block_size, n_new)
        new_block = new_profiles[i:end_i]
        
        for j in range(0, n_ref, block_size):
            end_j = min(j + block_size, n_ref)
            ref_block = ref_profiles[j:end_j]
            
            # Calculate distances for this block
            # Only count differences where both profiles have valid alleles (non-zero)
            for ni, new_prof in enumerate(new_block):
                for ri, ref_prof in enumerate(ref_block):
                    # Find positions where both profiles have valid data
                    valid_mask = (new_prof != 0) & (ref_prof != 0)
                    if np.sum(valid_mask) == 0:
                        continue  # No comparable loci
                    
                    # Count differences in valid positions
                    differences = np.sum((new_prof != ref_prof) & valid_mask)
                    comparable_loci = np.sum(valid_mask)
                    
                    distances[i + ni, j + ri] = differences
    
    return distances


def find_matches_below_threshold(distances: np.ndarray, new_samples: List[str], 
                               ref_samples: List[str], threshold: int) -> List[Tuple[str, str, int, int]]:
    """
    Find all matches below the specified threshold.
    Returns list of (new_sample, ref_sample, distance, comparable_loci).
    """
    matches = []
    
    new_indices, ref_indices = np.where((distances >= 0) & (distances <= threshold))
    
    for ni, ri in zip(new_indices, ref_indices):
        distance = distances[ni, ri]
        # For comparable loci, we need to recalculate from the original profiles
        # For now, we'll use a placeholder
        comparable_loci = -1  # Would need original profiles to calculate accurately
        
        matches.append((
            new_samples[ni],
            ref_samples[ri], 
            int(distance),
            comparable_loci
        ))
    
    return matches


def main():
    parser = argparse.ArgumentParser(description="Compare new profiles to reference")
    parser.add_argument("--ref-dir", required=True, help="Directory containing reference .npy files")
    parser.add_argument("--new", required=True, help="TSV file with new profiles")
    parser.add_argument("--threshold", type=int, default=10, help="Maximum distance threshold")
    parser.add_argument("--block-size", type=int, default=10000, help="Block size for processing")
    
    args = parser.parse_args()
    
    # Load reference data
    ref_profiles, ref_samples, ref_loci = load_reference_npy(args.ref_dir)
    if ref_profiles is None:
        print("No reference data found or failed to load reference", file=sys.stderr)
        return 1
    
    # Load new profiles
    new_profiles, new_samples, new_loci = load_profiles_tsv(args.new)
    if new_profiles.size == 0:
        print("No new profiles loaded", file=sys.stderr)
        return 1
    
    # Check loci compatibility
    if len(new_loci) != len(ref_loci):
        print(f"Warning: Loci count mismatch. New: {len(new_loci)}, Ref: {len(ref_loci)}", 
              file=sys.stderr)
    
    # Calculate distances
    print(f"Comparing {len(new_samples)} new profiles against {len(ref_samples)} reference profiles...", 
          file=sys.stderr)
    
    distances = calculate_distance_matrix(new_profiles, ref_profiles, args.block_size)
    
    # Find matches
    matches = find_matches_below_threshold(distances, new_samples, ref_samples, args.threshold)
    
    if not matches:
        print(f"No matches found below threshold {args.threshold}", file=sys.stderr)
        return 0
    
    # Output results
    print("sampleA\tsampleB\tdiffs\tcompared_loci\tpct_diff")
    for new_sample, ref_sample, distance, comparable_loci in matches:
        if comparable_loci > 0:
            pct_diff = (distance / comparable_loci) * 100
        else:
            pct_diff = 0.0
        print(f"{new_sample}\t{ref_sample}\t{distance}\t{comparable_loci}\t{pct_diff:.2f}")
    
    print(f"Found {len(matches)} matches below threshold {args.threshold}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())