#!/usr/bin/env python3
"""
append_profiles_to_npy.py

Append new profiles to existing reference numpy arrays.
Maintains reference dataset by adding new samples.
"""

import numpy as np
import argparse
import sys
from pathlib import Path
from typing import List, Tuple, Set
from convert_profiles_to_npy import load_profiles_tsv


def load_reference_data(ref_dir: str) -> Tuple[np.ndarray, List[str], List[str]]:
    """Load existing reference data."""
    ref_path = Path(ref_dir)
    
    profiles_file = ref_path / "profiles.npy"
    samples_file = ref_path / "samples.txt"
    loci_file = ref_path / "loci.txt"
    
    if not all(f.exists() for f in [profiles_file, samples_file, loci_file]):
        raise FileNotFoundError("Reference files not found. Use convert_profiles_to_npy.py first.")
    
    profiles = np.load(profiles_file)
    
    with open(samples_file, 'r') as f:
        samples = [line.strip() for line in f if line.strip()]
    
    with open(loci_file, 'r') as f:
        loci = [line.strip() for line in f if line.strip()]
    
    return profiles, samples, loci


def append_new_profiles(ref_profiles: np.ndarray, ref_samples: List[str], ref_loci: List[str],
                       new_profiles: np.ndarray, new_samples: List[str], new_loci: List[str]) -> Tuple[np.ndarray, List[str], List[str]]:
    """Append new profiles to reference, handling loci compatibility."""
    
    # Check for duplicate samples
    ref_samples_set = set(ref_samples)
    unique_new_samples = []
    unique_new_profiles = []
    
    for i, sample in enumerate(new_samples):
        if sample not in ref_samples_set:
            unique_new_samples.append(sample)
            unique_new_profiles.append(new_profiles[i])
    
    if not unique_new_samples:
        print("No new unique samples to add")
        return ref_profiles, ref_samples, ref_loci
    
    unique_new_profiles = np.array(unique_new_profiles)
    
    # Handle loci compatibility
    if ref_loci != new_loci:
        print(f"Warning: Loci mismatch. Reference has {len(ref_loci)}, new has {len(new_loci)}")
        
        # For now, require exact match. Could implement loci alignment in future.
        if len(ref_loci) != len(new_loci):
            raise ValueError("Cannot append profiles with different number of loci")
        
        # Assume same loci in same order for now
        print("Assuming loci are in same order (basic implementation)")
    
    # Append profiles and samples
    combined_profiles = np.vstack([ref_profiles, unique_new_profiles])
    combined_samples = ref_samples + unique_new_samples
    
    print(f"Added {len(unique_new_samples)} new samples to reference")
    print(f"Reference now contains {len(combined_samples)} total samples")
    
    return combined_profiles, combined_samples, ref_loci


def save_updated_reference(profiles: np.ndarray, samples: List[str], loci: List[str], output_dir: str):
    """Save updated reference data."""
    output_path = Path(output_dir)
    
    # Backup existing files
    backup_dir = output_path / "backup"
    backup_dir.mkdir(exist_ok=True)
    
    for filename in ["profiles.npy", "samples.txt", "loci.txt"]:
        src = output_path / filename
        if src.exists():
            dst = backup_dir / f"{filename}.bak"
            dst.write_bytes(src.read_bytes())
    
    # Save updated data
    np.save(output_path / "profiles.npy", profiles)
    
    with open(output_path / "samples.txt", 'w') as f:
        for sample in samples:
            f.write(f"{sample}\n")
    
    with open(output_path / "loci.txt", 'w') as f:
        for locus in loci:
            f.write(f"{locus}\n")
    
    print(f"Updated reference saved to {output_dir}")
    print(f"Backup created in {backup_dir}")


def main():
    parser = argparse.ArgumentParser(description="Append new profiles to reference")
    parser.add_argument("--ref-dir", required=True, help="Directory containing reference files")
    parser.add_argument("--new", required=True, help="TSV file with new profiles to append")
    
    args = parser.parse_args()
    
    try:
        # Load reference data
        ref_profiles, ref_samples, ref_loci = load_reference_data(args.ref_dir)
        print(f"Loaded reference: {len(ref_samples)} samples, {len(ref_loci)} loci")
        
        # Load new profiles
        new_profiles, new_samples, new_loci = load_profiles_tsv(args.new)
        if new_profiles.size == 0:
            print("No new profiles to append")
            return 0
        
        print(f"Loaded new profiles: {len(new_samples)} samples, {len(new_loci)} loci")
        
        # Append profiles
        combined_profiles, combined_samples, combined_loci = append_new_profiles(
            ref_profiles, ref_samples, ref_loci,
            new_profiles, new_samples, new_loci
        )
        
        # Save updated reference
        save_updated_reference(combined_profiles, combined_samples, combined_loci, args.ref_dir)
        
        return 0
        
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())