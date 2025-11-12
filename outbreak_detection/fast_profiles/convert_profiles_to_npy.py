#!/usr/bin/env python3
"""
convert_profiles_to_npy.py

Convert TSV profiles to numpy format for fast comparison.
Creates reference files: profiles.npy, samples.txt, loci.txt
"""

import numpy as np
import argparse
import sys
from pathlib import Path
from typing import List, Tuple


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


def save_reference_data(profiles: np.ndarray, samples: List[str], loci: List[str], output_dir: str):
    """Save reference data to numpy and text files."""
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Save profiles as numpy array
    np.save(output_path / "profiles.npy", profiles)
    
    # Save sample names
    with open(output_path / "samples.txt", 'w') as f:
        for sample in samples:
            f.write(f"{sample}\n")
    
    # Save locus names
    with open(output_path / "loci.txt", 'w') as f:
        for locus in loci:
            f.write(f"{locus}\n")
    
    print(f"Reference data saved to {output_dir}")
    print(f"  - Profiles: {profiles.shape[0]} samples x {profiles.shape[1]} loci")
    print(f"  - Files: profiles.npy, samples.txt, loci.txt")


def main():
    parser = argparse.ArgumentParser(description="Convert TSV profiles to numpy reference format")
    parser.add_argument("--input", required=True, help="Input TSV file with profiles")
    parser.add_argument("--output-dir", required=True, help="Output directory for reference files")
    
    args = parser.parse_args()
    
    # Load profiles
    profiles, samples, loci = load_profiles_tsv(args.input)
    
    if profiles.size == 0:
        print("No profiles loaded from input file", file=sys.stderr)
        return 1
    
    # Save reference data
    save_reference_data(profiles, samples, loci, args.output_dir)
    
    return 0


if __name__ == "__main__":
    sys.exit(main())