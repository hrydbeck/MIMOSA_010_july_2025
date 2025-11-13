#!/usr/bin/env python3
"""
reportree_processor.py

Enhanced ReporTree processing for MIMOSA outbreak detection.
Adapted from smittvarnings_app logic with MIMOSA-specific enhancements.
"""

import os
import sys
import json
import subprocess
import logging
from pathlib import Path
from typing import List, Dict, Optional, Tuple

# Set up logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

class ReporTreeProcessor:
    def __init__(self, base_dir: str, reportree_image: str = "insapathogenomics/reportree:latest"):
        self.base_dir = Path(base_dir)
        self.reportree_image = reportree_image
        # Check if we're being called from the main project directory or outbreak_detection directory
        if (self.base_dir / "outbreak_detection" / "intermediate_files").exists():
            # Called from main project directory
            self.profiles_dir = self.base_dir / "outbreak_detection" / "intermediate_files" / "profiles_for_reportree"
            self.clusters_dir = self.base_dir / "outbreak_detection" / "intermediate_files" / "clusters"
        else:
            # Called from outbreak_detection directory
            self.profiles_dir = self.base_dir / "intermediate_files" / "profiles_for_reportree"
            self.clusters_dir = self.base_dir / "intermediate_files" / "clusters"
        self.clusters_dir.mkdir(parents=True, exist_ok=True)
        
    def find_profile_pairs(self) -> List[Dict[str, str]]:
        """Find matching profile and metadata file pairs."""
        if not self.profiles_dir.exists():
            logger.warning(f"Profiles directory does not exist: {self.profiles_dir}")
            return []
            
        pairs = []
        
        # Look through subfolders (organism types)
        for subfolder in self.profiles_dir.iterdir():
            if not subfolder.is_dir():
                continue
                
            organism = subfolder.name
            files = list(subfolder.glob("*"))
            
            # Find profile files
            profiles = [f for f in files if f.name.startswith('cgmlst.profile.')]
            metas = [f for f in files if f.name.startswith('metadata.tsv.')]
            
            for profile in profiles:
                # Expected format: cgmlst.profile.<organism>_<YYYY-MM-DD>_<n>
                profile_name = profile.name
                # Extract the suffix after cgmlst.profile.
                if not profile_name.startswith(f'cgmlst.profile.'):
                    continue
                    
                suffix = profile_name[len('cgmlst.profile.'):]
                expected_meta = f"metadata.tsv.{suffix}"
                
                meta_file = subfolder / expected_meta
                if meta_file in metas:
                    pairs.append({
                        'organism': organism,
                        'label': suffix,
                        'profile': str(profile),
                        'metadata': str(meta_file)
                    })
                    
        return pairs
    
    def is_valid_tsv(self, filepath: str) -> bool:
        """Check if file is a valid TSV with content."""
        try:
            path = Path(filepath)
            if not path.exists() or path.stat().st_size == 0:
                return False
                
            with open(path, 'r') as f:
                first_line = f.readline().strip()
                return '\t' in first_line
        except Exception as e:
            logger.error(f"Error checking TSV validity for {filepath}: {e}")
            return False
    
    def _run_single_reportree_analysis(self, profile_file, metadata_file, organism, label):
        """Run ReporTree analysis for a single profile/metadata pair"""
        try:
            # Ensure output directory exists - ReporTree needs this for log files
            base_clusters_dir = Path(self.base_dir) / "outbreak_detection" / "intermediate_files" / "clusters"
            output_dir = base_clusters_dir / organism / label
            output_dir.mkdir(parents=True, exist_ok=True)
            
            # Build Docker command matching smittvarnings_app exactly
            # Change working directory to /data inside container and use full python path
            profile_path_obj = Path(profile_file)
            metadata_path_obj = Path(metadata_file)
            profile_relative = f"outbreak_detection/intermediate_files/profiles_for_reportree/{organism}/{profile_path_obj.name}"
            metadata_relative = f"outbreak_detection/intermediate_files/profiles_for_reportree/{organism}/{metadata_path_obj.name}"
            output_relative = f"outbreak_detection/intermediate_files/clusters/{organism}/{label}"
            
            cmd_parts = [
                'docker', 'run', '--rm',
                '-v', f'{self.base_dir}:/data',
                '-w', '/data',  # Set working directory to /data
                self.reportree_image,
                '/usr/local/bin/python3', '/app/ReporTree/reportree.py',
                '-m', f'/data/{metadata_relative}',
                '-a', f'/data/{profile_relative}',
                '--columns_summary_report', 'Region,n_Region',
                '-out', f'/data/{output_relative}',
                '--analysis', 'grapetree',
                '--method', 'MSTreeV2',
                '-thr', '10'
            ]
            
            cmd = ' '.join(cmd_parts)
            logger.info(f"🚀 Running ReporTree for {label} (organism={organism})")
            logger.info(f"▶️ Command: {cmd}")
            
            result = subprocess.run(cmd_parts, capture_output=True, text=True, check=False)
            
            if result.returncode == 0:
                logger.info(f"✅ ReporTree completed successfully for {label}")
                if result.stdout:
                    logger.info(f"ReporTree output: {result.stdout}")
                return True
            else:
                logger.error(f"❌ ReporTree failed for {label} with return code {result.returncode}")
                if result.stderr:
                    logger.error(f"ReporTree error: {result.stderr}")
                return False
                
        except Exception as e:
            logger.error(f"❌ Exception running ReporTree for {label}: {e}")
            return False
    
    def scan_cluster_composition(self, organism: str, label: str) -> None:
        """Analyze cluster composition for alert generation."""
        cluster_folder = self.clusters_dir / organism
        if not cluster_folder.exists():
            logger.warning(f"⚠️ Cluster folder does not exist: {cluster_folder}")
            return
            
        logger.info(f"🔍 Scanning cluster composition for {organism}/{label}")
        
        # Look for partition files
        partition_files = list(cluster_folder.glob(f"{label}/*_partitions.tsv"))
        
        if not partition_files:
            logger.warning(f"⚠️ No partition files found for {organism}/{label}")
            return
            
        for partition_file in partition_files:
            logger.info(f"📊 Found partition file: {partition_file}")
            # Here you could add additional cluster analysis logic
            # For now, just log the discovery
            
        logger.info(f"✅ Finished scanning clusters for {organism}/{label}")
    
    def find_latest_partitions(self, organism: str) -> Optional[str]:
        """Find the latest partition file for an organism."""
        cluster_folder = self.clusters_dir / organism
        if not cluster_folder.exists():
            return None
            
        partition_files = list(cluster_folder.glob("*/*_partitions.tsv"))
        if not partition_files:
            return None
            
        # Sort by modification time (most recent first)
        partition_files.sort(key=lambda x: x.stat().st_mtime, reverse=True)
        return str(partition_files[0])
    
    def process_all_pairs(self, threshold: int = 10) -> int:
        """Process all available profile pairs."""
        pairs = self.find_profile_pairs()
        if not pairs:
            logger.info("⏳ No profile pairs found to process")
            return 0
            
        processed_count = 0
        
        for pair in pairs:
            organism = pair['organism']
            label = pair['label']
            profile_path = pair['profile']
            metadata_path = pair['metadata']
            
            # Validate files before processing
            if not self.is_valid_tsv(profile_path):
                logger.warning(f"⚠️ Skipping {label} - invalid profile file: {profile_path}")
                continue
                
            if not self.is_valid_tsv(metadata_path):
                logger.warning(f"⚠️ Skipping {label} - invalid metadata file: {metadata_path}")
                continue
            
            logger.info(f"🔄 Processing pair: {organism}/{label}")
            
            # Run ReporTree analysis
            success = self._run_single_reportree_analysis(
                profile_path, metadata_path, organism, label
            )
            
            if success:
                # Scan cluster composition
                self.scan_cluster_composition(organism, label)
                processed_count += 1
            else:
                logger.error(f"❌ Failed to process {organism}/{label}")
                
        return processed_count


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description="Process profiles through ReporTree for outbreak detection")
    parser.add_argument("--base-dir", required=True, 
                       help="Base directory containing outbreak_detection structure")
    parser.add_argument("--threshold", type=int, default=10,
                       help="Distance threshold for ReporTree (default: 10)")
    parser.add_argument("--organism", 
                       help="Specific organism to process (if not provided, processes all)")
    parser.add_argument("--config", 
                       help="Config file path (optional, for ReporTree version settings)")
    
    args = parser.parse_args()
    
    # Load config to get ReporTree version settings
    reportree_image = "insapathogenomics/reportree:latest"  # Default
    if args.config and os.path.exists(args.config):
        try:
            with open(args.config, 'r') as f:
                config = json.load(f)
            
            # Get ReporTree image configuration
            docker_config = config.get('docker', {})
            reportree_base = docker_config.get('reportree_image', 'insapathogenomics/reportree')
            reportree_version = docker_config.get('reportree_version', 'latest')
            reportree_image = f"{reportree_base}:{reportree_version}"
            
            print(f"🐳 Using ReporTree image: {reportree_image}")
        except Exception as e:
            print(f"⚠️  Warning: Could not load config file {args.config}: {e}")
            print(f"🐳 Using default ReporTree image: {reportree_image}")
    else:
        print(f"🐳 Using default ReporTree image: {reportree_image}")
    
    processor = ReporTreeProcessor(args.base_dir, reportree_image)
    
    if args.organism:
        # Process specific organism
        pairs = [pair for pair in processor.find_profile_pairs() 
                if pair['organism'] == args.organism]
        if not pairs:
            logger.error(f"No pairs found for organism: {args.organism}")
            return 1
    else:
        pairs = processor.find_profile_pairs()
    
    if not pairs:
        logger.info("No profile pairs available for processing")
        return 0
    
    logger.info(f"Found {len(pairs)} profile pairs to process")
    processed = processor.process_all_pairs(args.threshold)
    
    logger.info(f"🎉 Processing complete. Successfully processed {processed}/{len(pairs)} pairs")
    return 0


if __name__ == "__main__":
    sys.exit(main())

import os
import sys
import json
import subprocess
import logging
from pathlib import Path
from typing import List, Dict, Optional, Tuple

# Set up logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

class ReporTreeProcessor:
    def __init__(self, base_dir: str, reportree_image: str = "insapathogenomics/reportree:latest"):
        self.base_dir = Path(base_dir)
        self.reportree_image = reportree_image
        # Check if we're being called from the main project directory or outbreak_detection directory
        if (self.base_dir / "outbreak_detection" / "intermediate_files").exists():
            # Called from main project directory
            self.profiles_dir = self.base_dir / "outbreak_detection" / "intermediate_files" / "profiles_for_reportree"
            self.clusters_dir = self.base_dir / "outbreak_detection" / "intermediate_files" / "clusters"
        else:
            # Called from outbreak_detection directory
            self.profiles_dir = self.base_dir / "intermediate_files" / "profiles_for_reportree"
            self.clusters_dir = self.base_dir / "intermediate_files" / "clusters"
        self.clusters_dir.mkdir(parents=True, exist_ok=True)
        
    def find_profile_pairs(self) -> List[Dict[str, str]]:
        """Find matching profile and metadata file pairs."""
        if not self.profiles_dir.exists():
            logger.warning(f"Profiles directory does not exist: {self.profiles_dir}")
            return []
            
        pairs = []
        
        # Look through subfolders (organism types)
        for subfolder in self.profiles_dir.iterdir():
            if not subfolder.is_dir():
                continue
                
            organism = subfolder.name
            files = list(subfolder.glob("*"))
            
            # Find profile files
            profiles = [f for f in files if f.name.startswith('cgmlst.profile.')]
            metas = [f for f in files if f.name.startswith('metadata.tsv.')]
            
            for profile in profiles:
                # Expected format: cgmlst.profile.<organism>_<YYYY-MM-DD>_<n>
                profile_name = profile.name
                # Extract the suffix after cgmlst.profile.
                if not profile_name.startswith(f'cgmlst.profile.'):
                    continue
                    
                suffix = profile_name[len('cgmlst.profile.'):]
                expected_meta = f"metadata.tsv.{suffix}"
                
                meta_file = subfolder / expected_meta
                if meta_file in metas:
                    pairs.append({
                        'organism': organism,
                        'label': suffix,
                        'profile': str(profile),
                        'metadata': str(meta_file)
                    })
                    
        return pairs
    
    def is_valid_tsv(self, filepath: str) -> bool:
        """Check if file is a valid TSV with content."""
        try:
            path = Path(filepath)
            if not path.exists() or path.stat().st_size == 0:
                return False
                
            with open(path, 'r') as f:
                first_line = f.readline().strip()
                return '\t' in first_line
        except Exception as e:
            logger.error(f"Error checking TSV validity for {filepath}: {e}")
            return False
    
def run_reportree_organism(organism_path, output_dir, threshold, reportree_image="insapathogenomics/reportree:latest"):
    """Run ReporTree analysis for a specific organism"""
    organism_name = os.path.basename(organism_path)
    print(f"🧬 Processing organism: {organism_name}")
    
    # Create output directory for this organism
    organism_output_dir = os.path.join(output_dir, organism_name)
    os.makedirs(organism_output_dir, exist_ok=True)
    
    # Find FASTA files in the organism directory
    fasta_files = glob.glob(os.path.join(organism_path, "*.fasta"))
    
    if not fasta_files:
        print(f"⚠️  No FASTA files found in {organism_path}")
        return False
    def _run_single_reportree_analysis(self, profile_file, metadata_file, organism, label):
        """Run ReporTree analysis for a single profile/metadata pair"""
        try:
            # Ensure output directory exists - ReporTree needs this for log files
            base_clusters_dir = Path(self.base_dir) / "outbreak_detection" / "intermediate_files" / "clusters"
            output_dir = base_clusters_dir / organism / label
            output_dir.mkdir(parents=True, exist_ok=True)
            
            # Build Docker command matching smittvarnings_app exactly
            # Change working directory to /data inside container and use full python path
            profile_path_obj = Path(profile_file)
            metadata_path_obj = Path(metadata_file)
            profile_relative = f"outbreak_detection/intermediate_files/profiles_for_reportree/{organism}/{profile_path_obj.name}"
            metadata_relative = f"outbreak_detection/intermediate_files/profiles_for_reportree/{organism}/{metadata_path_obj.name}"
            output_relative = f"outbreak_detection/intermediate_files/clusters/{organism}/{label}"
            
            cmd_parts = [
                'docker', 'run', '--rm',
                '-v', f'{self.base_dir}:/data',
                '-w', '/data',  # Set working directory to /data
                docker_image,
                '/usr/local/bin/python3', '/app/ReporTree/reportree.py',
                '-m', f'/data/{metadata_relative}',
                '-a', f'/data/{profile_relative}',
                '--columns_summary_report', 'Region,n_Region',
                '-out', f'/data/{output_relative}',
                '--analysis', 'grapetree',
                '--method', 'MSTreeV2',
                '-thr', '10'
            ]
            
            cmd = ' '.join(cmd_parts)
            logger.info(f"🚀 Running ReporTree for {label} (organism={organism})")
            logger.info(f"▶️ Command: {cmd}")
            
            result = subprocess.run(cmd_parts, capture_output=True, text=True, check=False)
            
            if result.returncode == 0:
                logger.info(f"✅ ReporTree completed successfully for {label}")
                if result.stdout:
                    logger.info(f"ReporTree output: {result.stdout}")
                return True
            else:
                logger.error(f"❌ ReporTree failed for {label} with return code {result.returncode}")
                if result.stderr:
                    logger.error(f"ReporTree error: {result.stderr}")
                return False
                
        except Exception as e:
            logger.error(f"❌ Exception running ReporTree for {label}: {e}")
            return False
    
    def scan_cluster_composition(self, organism: str, label: str) -> None:
        """Analyze cluster composition for alert generation."""
        cluster_folder = self.clusters_dir / organism
        if not cluster_folder.exists():
            logger.warning(f"⚠️ Cluster folder does not exist: {cluster_folder}")
            return
            
        logger.info(f"🔍 Scanning cluster composition for {organism}/{label}")
        
        # Look for partition files
        partition_files = list(cluster_folder.glob(f"{label}/*_partitions.tsv"))
        
        if not partition_files:
            logger.warning(f"⚠️ No partition files found for {organism}/{label}")
            return
            
        for partition_file in partition_files:
            logger.info(f"📊 Found partition file: {partition_file}")
            # Here you could add additional cluster analysis logic
            # For now, just log the discovery
            
        logger.info(f"✅ Finished scanning clusters for {organism}/{label}")
    
    def find_latest_partitions(self, organism: str) -> Optional[str]:
        """Find the latest partition file for an organism."""
        cluster_folder = self.clusters_dir / organism
        if not cluster_folder.exists():
            return None
            
        partition_files = list(cluster_folder.glob("*/*_partitions.tsv"))
        if not partition_files:
            return None
            
        # Sort by modification time (most recent first)
        partition_files.sort(key=lambda x: x.stat().st_mtime, reverse=True)
        return str(partition_files[0])
    
    def process_all_pairs(self, threshold: int = 10) -> int:
        """Process all available profile pairs."""
        pairs = self.find_profile_pairs()
        if not pairs:
            logger.info("⏳ No profile pairs found to process")
            return 0
            
        processed_count = 0
        
        for pair in pairs:
            organism = pair['organism']
            label = pair['label']
            profile_path = pair['profile']
            metadata_path = pair['metadata']
            
            # Validate files before processing
            if not self.is_valid_tsv(profile_path):
                logger.warning(f"⚠️ Skipping {label} - invalid profile file: {profile_path}")
                continue
                
            if not self.is_valid_tsv(metadata_path):
                logger.warning(f"⚠️ Skipping {label} - invalid metadata file: {metadata_path}")
                continue
            
            logger.info(f"🔄 Processing pair: {organism}/{label}")
            
            # Run ReporTree analysis
            success = self._run_single_reportree_analysis(
                "insapathogenomics/reportree:latest",
                profile_path, metadata_path, organism, label
            )
            
            if success:
                # Scan cluster composition
                self.scan_cluster_composition(organism, label)
                processed_count += 1
            else:
                logger.error(f"❌ Failed to process {organism}/{label}")
                
        return processed_count


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description="Process profiles through ReporTree for outbreak detection")
    parser.add_argument("--base-dir", required=True, 
                       help="Base directory containing outbreak_detection structure")
    parser.add_argument("--threshold", type=int, default=10,
                       help="Distance threshold for ReporTree (default: 10)")
    parser.add_argument("--organism", 
                       help="Specific organism to process (if not provided, processes all)")
    parser.add_argument("--config", 
                       help="Config file path (optional, for ReporTree version settings)")
    
    args = parser.parse_args()
    
    processor = ReporTreeProcessor(args.base_dir)
    
    if args.organism:
        # Process specific organism
        pairs = [pair for pair in processor.find_profile_pairs() 
                if pair['organism'] == args.organism]
        if not pairs:
            logger.error(f"No pairs found for organism: {args.organism}")
            return 1
    else:
        pairs = processor.find_profile_pairs()
    
    if not pairs:
        logger.info("No profile pairs available for processing")
        return 0
    
    logger.info(f"Found {len(pairs)} profile pairs to process")
    processed = processor.process_all_pairs(args.threshold)
    
    logger.info(f"🎉 Processing complete. Successfully processed {processed}/{len(pairs)} pairs")
    return 0


if __name__ == "__main__":
    sys.exit(main())