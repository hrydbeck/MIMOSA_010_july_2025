#!/usr/bin/env python3
"""
outbreak_detector.py

Main orchestration script for MIMOSA outbreak detection.
Processes jasen JSON files through R script, then runs ReporTree and fast_profiles in parallel.

This script coordinates:
1. Jasen JSON processing via R script
2. Parallel execution of ReporTree and fast_profiles analysis
3. Alert generation and notification
"""

import os
import sys
import json
import argparse
import logging
import subprocess
import concurrent.futures
import time
from pathlib import Path
from typing import List, Dict, Optional, Tuple
from datetime import datetime

# Set up logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


class OutbreakDetector:
    def __init__(self, base_dir: str, config: Optional[Dict] = None, config_path: Optional[str] = None):
        self.base_dir = Path(base_dir)
        self.config = config or {}
        self.config_path = config_path
        
        # Track start time for copying only new files
        from datetime import datetime
        self.session_start_time = datetime.now().timestamp()
        
        # Directory structure
        self.outbreak_dir = self.base_dir / "outbreak_detection"
        self.scripts_dir = self.base_dir / "scripts"
        self.profiles_dir = self.outbreak_dir / "intermediate_files" / "profiles_for_reportree"
        self.clusters_dir = self.outbreak_dir / "intermediate_files" / "clusters"
        self.fast_profiles_dir = self.outbreak_dir / "fast_profiles"
        self.ref_dir = self.fast_profiles_dir / "ref"
        
        # Alert directories as requested
        self.alerts_base_dir = self.outbreak_detection_dir / "alerts"
        self.reportree_alerts_dir = self.alerts_base_dir / "reportree"
        self.fast_alerts_dir = self.alerts_base_dir / "fast_profiles"
        
        # Create necessary directories
        for directory in [self.profiles_dir, self.clusters_dir, self.ref_dir, 
                         self.reportree_alerts_dir, self.fast_alerts_dir]:
            directory.mkdir(parents=True, exist_ok=True)
        
        # Scripts paths
        self.r_script = self.scripts_dir / "process_jasen_json_outbreak.R"
        self.reportree_script = self.outbreak_dir / "reportree_processor.py"
        self.compare_script = self.fast_profiles_dir / "run_compare_and_alert.py"
        self.append_script = self.fast_profiles_dir / "append_profiles_to_npy.py"
        self.convert_script = self.fast_profiles_dir / "convert_profiles_to_npy.py"
        self.distance_matrix_script = self.fast_profiles_dir / "generate_distance_matrix.py"
        
    def check_docker_availability(self) -> Tuple[bool, str]:
        """Check if Docker is available and ReporTree image exists.
        
        Returns:
            Tuple of (is_available, message)
        """
        # Get ReporTree version from config
        reportree_base = self.config.get("docker", {}).get("reportree_image", "insapathogenomics/reportree")
        reportree_version = self.config.get("docker", {}).get("reportree_version", "latest")
        reportree_image = f"{reportree_base}:{reportree_version}"
        
        try:
            # Check if docker command exists
            result = subprocess.run(['docker', '--version'], 
                                  capture_output=True, text=True, check=False)
            if result.returncode != 0:
                return False, "Docker is not installed or not in PATH. Please install Docker to use ReporTree analysis."
            
            # Check if Docker daemon is running
            result = subprocess.run(['docker', 'info'], 
                                  capture_output=True, text=True, check=False)
            if result.returncode != 0:
                return False, "Docker daemon is not running. Please start Docker service to use ReporTree analysis."
            
            # Check if specific ReporTree version exists
            result = subprocess.run(['docker', 'images', reportree_image, '--format', '{{.Repository}}:{{.Tag}}'], 
                                  capture_output=True, text=True, check=False)
            if result.returncode != 0 or reportree_image not in result.stdout:
                return False, f"ReporTree Docker image not found. Please run: docker pull {reportree_image}"
            
            return True, f"Docker and ReporTree image ({reportree_image}) are available"
            
        except FileNotFoundError:
            return False, "Docker is not installed. Please install Docker to use ReporTree analysis."
        except Exception as e:
            return False, f"Error checking Docker availability: {e}"
        
    def find_json_files(self, input_dir: str, organism_filter: Optional[str] = None) -> Dict[str, List[str]]:
        """Find JSON files organized by subfolder (organism).
        
        Handles Jasen pipeline structure:
        - Direct JSON files in organism folders: organism/*.json
        - JSON files in analysis_result subdirectory: organism/analysis_result/*.json
        
        Args:
            input_dir: Directory containing organism subfolders
            organism_filter: If specified, only process this organism (e.g., 'saureus')
        """
        input_path = Path(input_dir)
        if not input_path.exists():
            logger.error(f"Input directory does not exist: {input_dir}")
            return {}
        
        json_files = {}
        
        # Look for JSON files in subfolders
        for subfolder in input_path.iterdir():
            if not subfolder.is_dir():
                continue
            
            organism = subfolder.name
            
            # Skip if organism filter is specified and this doesn't match
            if organism_filter and organism != organism_filter:
                logger.debug(f"Skipping {organism} (filtering for {organism_filter})")
                continue
            
            files = []
            
            # First, look for JSON files directly in organism folder
            direct_files = list(subfolder.glob("*.json"))
            files.extend(direct_files)
            
            # Then, look for JSON files in analysis_result subdirectory (Jasen pipeline structure)
            analysis_result_dir = subfolder / "analysis_result"
            if analysis_result_dir.exists() and analysis_result_dir.is_dir():
                analysis_files = list(analysis_result_dir.glob("*.json"))
                files.extend(analysis_files)
                if analysis_files:
                    logger.info(f"Found {len(analysis_files)} JSON files in {organism}/analysis_result/")
            
            if files:
                json_files[organism] = [str(f) for f in files]
                logger.info(f"Found {len(files)} JSON files total for {organism}")
        
        if organism_filter and not json_files:
            logger.warning(f"No JSON files found for specified organism: {organism_filter}")
        
        return json_files
    
    def process_json_files(self, json_files: Dict[str, List[str]]) -> List[Tuple[str, str, str]]:
        """Process JSON files through R script. Returns (organism, profile_file, metadata_file) tuples."""
        results = []
        
        for organism, files in json_files.items():
            if not files:
                continue
            
            logger.info(f"🧠 Processing {len(files)} JSON files for {organism}")
            
            # Create update label with timestamp
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            update_label = f"{organism}_{timestamp}"
            
            # Prepare R command
            cmd = [
                "Rscript",
                str(self.r_script),
                str(self.profiles_dir),
                update_label
            ] + files
            
            logger.info(f"Running R script: Rscript {self.r_script.name} ...")
            
            try:
                # Set environment
                env = os.environ.copy()
                env['TZ'] = env.get('TZ', 'UTC')
                
                result = subprocess.run(cmd, capture_output=True, text=True, env=env, check=False)
                
                if result.returncode == 0:
                    logger.info(f"✅ R processing completed for {organism}")
                    
                    # Parse output to find generated files
                    profile_file = None
                    metadata_file = None
                    
                    for line in result.stdout.split('\n'):
                        if '✅ cgMLST profile written:' in line:
                            # Look for the next line with the file path
                            continue
                        elif line.strip().startswith('- ') and 'cgmlst.profile.' in line:
                            profile_file = line.strip().lstrip('- ')
                        elif '✅ Enhanced metadata written:' in line:
                            # Look for the next line with the file path
                            continue
                        elif line.strip().startswith('- ') and 'metadata.tsv.' in line:
                            metadata_file = line.strip().lstrip('- ')
                    
                    if profile_file and metadata_file:
                        results.append((organism, profile_file, metadata_file))
                        logger.info(f"Generated files for {organism}: {Path(profile_file).name}, {Path(metadata_file).name}")
                    else:
                        logger.warning(f"Could not determine output files for {organism}")
                
                else:
                    logger.error(f"❌ R processing failed for {organism}: {result.stderr}")
                    
            except Exception as e:
                logger.error(f"❌ Exception during R processing for {organism}: {e}")
        
        return results
    
    def run_reportree_analysis(self, organism: str, profile_file: str, metadata_file: str) -> bool:
        """Run ReporTree analysis for a specific organism."""
        try:
            logger.info(f"🌳 Starting ReporTree analysis for {organism}")
            
            # Check Docker availability first
            docker_available, docker_message = self.check_docker_availability()
            if not docker_available:
                logger.error(f"❌ ReporTree analysis skipped for {organism}: {docker_message}")
                logger.info("💡 ReporTree requires Docker. Install Docker and pull the image when online:")
                logger.info("   docker pull insapathogenomics/reportree:latest")
                return False
            
            logger.info("✅ Docker and ReporTree image are available")
            
            cmd = [
                sys.executable,
                str(self.reportree_script),
                "--base-dir", str(self.base_dir),  # Use main project directory, not outbreak_detection
                "--organism", organism,
                "--threshold", str(self.config.get("reportree_threshold", 10))
            ]
            
            # Add config parameter only if config_path is available
            if self.config_path:
                cmd.extend(["--config", str(self.config_path)])
            
            result = subprocess.run(cmd, capture_output=True, text=True, check=False)
            
            if result.returncode == 0:
                logger.info(f"✅ ReporTree analysis completed for {organism}")
                if result.stdout:
                    logger.info(f"ReporTree output: {result.stdout}")
                
                # Generate ReporTree alert after successful analysis
                self._generate_reportree_alert(organism, profile_file, metadata_file)
                return True
            else:
                logger.error(f"❌ ReporTree analysis failed for {organism}: {result.stderr}")
                return False
                
        except Exception as e:
            logger.error(f"❌ Exception during ReporTree analysis for {organism}: {e}")
            return False
    
    def run_fast_profiles_analysis(self, organism: str, profile_file: str, metadata_file: str) -> bool:
        """Run fast_profiles analysis for a specific organism."""
        try:
            logger.info(f"⚡ Starting fast_profiles analysis for {organism}")
            
            # Check if reference exists, create if not
            organism_ref_dir = self.ref_dir / organism
            if not organism_ref_dir.exists() or not (organism_ref_dir / "profiles.npy").exists():
                logger.info(f"Creating initial reference for {organism}")
                self._create_initial_reference(organism, profile_file)
                
                # Generate distance matrix for initial reference if configured
                self._generate_distance_matrix(organism, profile_file)
                
                return True
            
            # Run comparison
            compare_cmd = [
                sys.executable,
                str(self.compare_script),
                "--ref-dir", str(organism_ref_dir),
                "--new", profile_file,
                "--threshold", str(self.config.get("fast_threshold", 10)),
                "--out-dir", str(self.fast_alerts_dir),
                "--organism", organism
            ]
            
            logger.info(f"Running fast_profiles comparison for {organism}")
            compare_result = subprocess.run(compare_cmd, capture_output=True, text=True, check=False)
            
            if compare_result.returncode == 0:
                logger.info(f"✅ Fast_profiles comparison completed for {organism}")
                
                # Append to reference if no critical alerts
                logger.info(f"Appending new profiles to reference for {organism}")
                append_cmd = [
                    sys.executable,
                    str(self.append_script),
                    "--ref-dir", str(organism_ref_dir),
                    "--new", profile_file
                ]
                
                append_result = subprocess.run(append_cmd, capture_output=True, text=True, check=False)
                
                if append_result.returncode == 0:
                    logger.info(f"✅ Reference updated for {organism}")
                else:
                    logger.warning(f"⚠️ Failed to update reference for {organism}: {append_result.stderr}")
                
                # Generate distance matrix if configured
                self._generate_distance_matrix(organism, profile_file)
                
                return True
            else:
                logger.error(f"❌ Fast_profiles comparison failed for {organism}: {compare_result.stderr}")
                return False
                
        except Exception as e:
            logger.error(f"❌ Exception during fast_profiles analysis for {organism}: {e}")
            return False
    
    def _create_initial_reference(self, organism: str, profile_file: str) -> None:
        """Create initial reference for an organism."""
        organism_ref_dir = self.ref_dir / organism
        organism_ref_dir.mkdir(parents=True, exist_ok=True)
        
        cmd = [
            sys.executable,
            str(self.convert_script),
            "--input", profile_file,
            "--output-dir", str(organism_ref_dir)
        ]
        
        result = subprocess.run(cmd, capture_output=True, text=True, check=False)
        
        if result.returncode == 0:
            logger.info(f"✅ Initial reference created for {organism}")
        else:
            logger.error(f"❌ Failed to create initial reference for {organism}: {result.stderr}")
    
    def _generate_distance_matrix(self, organism: str, profile_file: str) -> None:
        """Generate comprehensive distance matrix for fast_profiles analysis."""
        try:
            distance_config = self.config.get("distance_matrix", {})
            
            if not distance_config.get("enabled", False) or not distance_config.get("generate_for_fast_profiles", True):
                logger.debug(f"Distance matrix generation disabled for {organism}")
                return
            
            logger.info(f"📊 Generating distance matrix for {organism}")
            
            # Create output directory for distance matrices
            matrix_output_dir = self.outbreak_dir / "intermediate_files" / "distance_matrices" / organism
            matrix_output_dir.mkdir(parents=True, exist_ok=True)
            
            # Generate timestamp for unique naming
            timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            
            # First, try to generate distance matrix from ReporTree distances if available
            reportree_success = self._generate_reportree_distance_matrix(organism, matrix_output_dir, timestamp)
            
            # If ReporTree method fails or is not available, use fast_profiles method
            if not reportree_success:
                self._generate_fastprofiles_distance_matrix(organism, profile_file, matrix_output_dir, timestamp)
                
        except Exception as e:
            logger.error(f"❌ Exception during distance matrix generation for {organism}: {e}")
    
    def _generate_reportree_distance_matrix(self, organism: str, output_dir: Path, timestamp: str) -> bool:
        """Generate distance matrix using ReporTree distances."""
        # Look for ReporTree distance file in clusters directory
        organism_cluster_dir = self.clusters_dir / organism
        dist_files = []
        
        if organism_cluster_dir.exists():
            # Look in subdirectories and top-level
            dist_files = list(organism_cluster_dir.glob("*/*_dist.tsv")) + list(organism_cluster_dir.glob("*_dist.tsv"))
        
        if not dist_files:
            logger.debug(f"No ReporTree distance files found for {organism}, will use fast_profiles method")
            return False
        
        # Use the most recent distance file
        dist_files.sort(key=lambda x: x.stat().st_mtime, reverse=True)
        dist_file = dist_files[0]
        
        reportree_matrix_script = self.fast_profiles_dir / "generate_reportree_distance_matrix.py"
        if not reportree_matrix_script.exists():
            logger.warning(f"ReporTree distance matrix script not found: {reportree_matrix_script}")
            return False
        
        try:
            matrix_prefix = f"reportree_distance_matrix_{organism}_{timestamp}"
            
            cmd = [
                sys.executable,
                str(reportree_matrix_script),
                "--dist-file", str(dist_file),
                "--output-dir", str(output_dir),
                "--prefix", matrix_prefix
            ]
            
            logger.info(f"Generating ReporTree distance matrix for {organism} using {dist_file.name}")
            result = subprocess.run(cmd, capture_output=True, text=True, check=False)
            
            if result.returncode == 0:
                logger.info(f"✅ ReporTree distance matrix generated for {organism}")
                
                # Log key output files
                csv_file = output_dir / f"{matrix_prefix}_distances.csv"
                report_file = output_dir / f"{matrix_prefix}_threshold_report.md"
                
                if csv_file.exists():
                    logger.info(f"📊 ReporTree distance matrix CSV: {csv_file.name}")
                if report_file.exists():
                    logger.info(f"📋 ReporTree threshold report: {report_file.name}")
                
                return True
            else:
                logger.warning(f"⚠️ ReporTree distance matrix generation failed for {organism}: {result.stderr}")
                return False
                
        except Exception as e:
            logger.error(f"❌ Exception during ReporTree distance matrix generation for {organism}: {e}")
            return False
    
    def _generate_fastprofiles_distance_matrix(self, organism: str, profile_file: str, output_dir: Path, timestamp: str):
        """Generate distance matrix using fast_profiles method."""
        matrix_prefix = f"fastprofiles_distance_matrix_{organism}_{timestamp}"
        
        cmd = [
            sys.executable,
            str(self.distance_matrix_script),
            "--input", profile_file,
            "--output-dir", str(output_dir),
            "--prefix", matrix_prefix
        ]
        
        # Add threshold analysis
        distance_config = self.config.get("distance_matrix", {})
        thresholds = distance_config.get("threshold_analysis", [0, 5, 10, 15, 20, 25, 50])
        if thresholds:
            cmd.extend(["--thresholds"] + [str(t) for t in thresholds])
        
        try:
            logger.info(f"Generating fast_profiles distance matrix for {organism}")
            result = subprocess.run(cmd, capture_output=True, text=True, check=False)
            
            if result.returncode == 0:
                logger.info(f"✅ Fast_profiles distance matrix generated for {organism}")
                
                # Log key output files
                csv_file = output_dir / f"{matrix_prefix}_distances.csv"
                report_file = output_dir / f"{matrix_prefix}_threshold_report.md"
                
                if csv_file.exists():
                    logger.info(f"📊 Fast_profiles distance matrix CSV: {csv_file.name}")
                if report_file.exists():
                    logger.info(f"📋 Fast_profiles threshold report: {report_file.name}")
                
            else:
                logger.warning(f"⚠️ Fast_profiles distance matrix generation failed for {organism}: {result.stderr}")
                
        except Exception as e:
            logger.error(f"❌ Exception during fast_profiles distance matrix generation for {organism}: {e}")
    
    def _generate_reportree_alert(self, organism: str, profile_file: str, metadata_file: str) -> None:
        """Generate timestamped ReporTree alert after successful analysis."""
        try:
            timestamp = datetime.now().strftime("%Y%m%dT%H%M%SZ")
            
            # Look for cluster analysis results
            organism_cluster_dir = self.clusters_dir / organism
            if not organism_cluster_dir.exists():
                logger.warning(f"No cluster directory found for {organism}")
                return
            
            # Find latest partition and distance files (they may be in subdirs or top-level)
            partition_files = list(organism_cluster_dir.glob("*/*_partitions.tsv")) + list(organism_cluster_dir.glob("*_partitions.tsv"))
            distance_files = list(organism_cluster_dir.glob("*/*_dist_hamming.tsv")) + list(organism_cluster_dir.glob("*_dist_hamming.tsv"))
            
            if not partition_files and not distance_files:
                logger.warning(f"No partition or distance files found for ReporTree alert generation for {organism}")
                return
            
            # Use partition file if available, otherwise use distance file
            if partition_files:
                partition_files.sort(key=lambda x: x.stat().st_mtime, reverse=True)
                latest_analysis_file = partition_files[0]
                analysis_type = "partition"
            else:
                distance_files.sort(key=lambda x: x.stat().st_mtime, reverse=True)
                latest_analysis_file = distance_files[0]
                analysis_type = "distance_matrix"
            
            # Create alert data
            alert_data = {
                "timestamp": datetime.utcnow().isoformat() + "Z",
                "alert_type": "reportree_analysis",
                "source": "reportree",
                "organism": organism,
                "threshold": self.config.get("reportree_threshold", 10),
                "profile_file": str(Path(profile_file).name),
                "metadata_file": str(Path(metadata_file).name),
                "analysis_file": str(latest_analysis_file.name),
                "analysis_type": analysis_type,
                "cluster_analysis": {
                    "partition_files_found": len(partition_files),
                    "distance_files_found": len(distance_files),
                    "latest_analysis": latest_analysis_file.stem
                }
            }
            
            # Try to parse analysis file for sample information
            try:
                with open(latest_analysis_file, 'r') as f:
                    lines = f.readlines()
                    if len(lines) > 1:  # Has header + data
                        alert_data["cluster_analysis"]["sample_count"] = len(lines) - 1
                        alert_data["cluster_analysis"]["analysis_data_available"] = True
            except Exception as e:
                logger.warning(f"Could not parse analysis file {latest_analysis_file}: {e}")
                alert_data["cluster_analysis"]["analysis_data_available"] = False
            
            # Save ReporTree alert (JSON)
            alert_filename = f"reportree_{organism}_{timestamp}.json"
            alert_file = self.reportree_alerts_dir / alert_filename
            
            with open(alert_file, 'w') as f:
                json.dump(alert_data, f, indent=2)
            
            # Generate companion markdown alert
            markdown_filename = f"reportree_{organism}_{timestamp}.md"
            markdown_file = self.reportree_alerts_dir / markdown_filename
            self._generate_reportree_markdown(alert_data, markdown_file, latest_analysis_file)
            
            logger.info(f"✅ ReporTree alerts generated: {alert_file} and {markdown_file}")
            
        except Exception as e:
            logger.error(f"❌ Failed to generate ReporTree alert for {organism}: {e}")
    
    def _generate_reportree_markdown(self, alert_data: Dict, markdown_file: Path, partition_file: Path) -> None:
        """Generate human-readable markdown summary for ReporTree alert."""
        try:
            organism = alert_data.get("organism", "Unknown")
            timestamp = alert_data.get("timestamp", "Unknown")
            threshold = alert_data.get("threshold", 10)
            
            markdown_content = f"""# 🌳 ReporTree Analysis Alert

## Alert Summary
- **🕐 Timestamp:** {timestamp}
- **🦠 Organism:** `{organism}`
- **📏 Distance Threshold:** {threshold}
- **📊 Analysis Type:** Phylogenetic clustering using MSTreeV2

## Why This Alert Was Generated

This ReporTree alert was triggered because phylogenetic analysis has been completed for **{organism}** samples. The analysis provides insights into potential outbreak clusters by examining genetic relatedness between samples.

## Analysis Results

### 📈 Sample Analysis
"""
            
            cluster_info = alert_data.get("cluster_analysis", {})
            sample_count = cluster_info.get("sample_count", "Unknown")
            partition_files = cluster_info.get("partition_files_found", 0)
            
            markdown_content += f"""
- **Total Samples Analyzed:** {sample_count}
- **Partition Files Generated:** {partition_files}
- **Analysis Status:** {'✅ Completed Successfully' if cluster_info.get('partition_data_available') else '⚠️ Limited Data Available'}

### 🔍 Cluster Detection

"""
            
            # Try to parse partition file for cluster details
            if partition_file.exists():
                try:
                    clusters = self._parse_partition_file(partition_file)
                    if clusters:
                        markdown_content += f"**Clusters Identified:** {len(clusters)} distinct clusters\n\n"
                        markdown_content += "| Cluster ID | Sample Count | Samples |\n"
                        markdown_content += "|------------|--------------|----------|\n"
                        
                        for i, (cluster_id, samples) in enumerate(clusters.items(), 1):
                            if i <= 10:  # Show first 10 clusters
                                sample_list = ", ".join(samples[:5])  # First 5 samples
                                if len(samples) > 5:
                                    sample_list += f" (+{len(samples)-5} more)"
                                markdown_content += f"| {cluster_id} | {len(samples)} | {sample_list} |\n"
                        
                        if len(clusters) > 10:
                            markdown_content += f"| ... | ... | *({len(clusters)-10} more clusters)* |\n"
                    else:
                        markdown_content += "⚠️ No distinct clusters identified - all samples may be closely related.\n"
                        
                except Exception as e:
                    markdown_content += f"⚠️ Could not parse cluster details: {e}\n"
            else:
                markdown_content += "⚠️ Partition file not available for detailed cluster analysis.\n"
            
            markdown_content += f"""

### 📋 Technical Details

- **Profile File:** `{alert_data.get('profile_file', 'Unknown')}`
- **Metadata File:** `{alert_data.get('metadata_file', 'Unknown')}`
- **Partition File:** `{alert_data.get('partition_file', 'Unknown')}`
- **Analysis Method:** MSTreeV2 (Minimum Spanning Tree)
- **Software:** ReporTree via Docker container

### 🎯 Interpretation

**What does this mean?**

1. **Cluster Analysis Complete:** All samples have been analyzed for genetic similarity
2. **Distance Threshold {threshold}:** Samples differing by ≤{threshold} alleles are considered related
3. **Phylogenetic Relationships:** The analysis reveals how samples are genetically connected

**Next Steps:**

- 🔍 Review cluster compositions for potential outbreak investigations  
- 📊 Examine samples within the same cluster for epidemiological links
- 🌍 Cross-reference with geographic and temporal data
- ⚡ Check fast profiles alerts for rapid similarity matches

---
*Generated by MIMOSA Outbreak Detection System*  
*Analysis completed at {timestamp}*
"""
            
            with open(markdown_file, 'w') as f:
                f.write(markdown_content)
                
        except Exception as e:
            logger.error(f"❌ Failed to generate ReporTree markdown for {markdown_file}: {e}")
    
    def _parse_partition_file(self, partition_file: Path) -> Dict[str, List[str]]:
        """Parse ReporTree partition file to extract cluster information."""
        clusters = {}
        try:
            with open(partition_file, 'r') as f:
                lines = f.readlines()
                
            if len(lines) <= 1:  # No data beyond header
                return clusters
                
            # Skip header line
            for line in lines[1:]:
                parts = line.strip().split('\t')
                if len(parts) >= 2:
                    sample_id = parts[0]
                    cluster_id = parts[1] if parts[1] else "singleton"
                    
                    if cluster_id not in clusters:
                        clusters[cluster_id] = []
                    clusters[cluster_id].append(sample_id)
                    
        except Exception as e:
            logger.warning(f"Error parsing partition file {partition_file}: {e}")
            
        return clusters
    
    def run_parallel_analysis(self, processed_files: List[Tuple[str, str, str]]) -> Dict[str, Dict[str, bool]]:
        """Run ReporTree and fast_profiles analyses in parallel."""
        results = {}
        
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
            # Submit all tasks
            future_to_task = {}
            
            for organism, profile_file, metadata_file in processed_files:
                # Submit ReporTree task
                reportree_future = executor.submit(
                    self.run_reportree_analysis, organism, profile_file, metadata_file
                )
                future_to_task[reportree_future] = (organism, "reportree")
                
                # Submit fast_profiles task
                fast_profiles_future = executor.submit(
                    self.run_fast_profiles_analysis, organism, profile_file, metadata_file
                )
                future_to_task[fast_profiles_future] = (organism, "fast_profiles")
            
            # Collect results
            for future in concurrent.futures.as_completed(future_to_task):
                organism, analysis_type = future_to_task[future]
                
                if organism not in results:
                    results[organism] = {}
                
                try:
                    success = future.result()
                    results[organism][analysis_type] = success
                    logger.info(f"{'✅' if success else '❌'} {analysis_type} completed for {organism}")
                except Exception as e:
                    logger.error(f"❌ {analysis_type} failed for {organism}: {e}")
                    results[organism][analysis_type] = False
        
        return results
    
    def generate_summary_report(self, results: Dict[str, Dict[str, bool]]) -> None:
        """Generate a summary report of the analysis."""
        logger.info("📊 Generating summary report")
        
        total_organisms = len(results)
        successful_reportree = sum(1 for r in results.values() if r.get("reportree", False))
        successful_fast_profiles = sum(1 for r in results.values() if r.get("fast_profiles", False))
        
        summary = {
            "timestamp": datetime.utcnow().isoformat() + "Z",
            "total_organisms": total_organisms,
            "successful_reportree": successful_reportree,
            "successful_fast_profiles": successful_fast_profiles,
            "results": results
        }
        
        # Save summary report to fast alerts directory
        report_file = self.fast_alerts_dir / f"outbreak_detection_summary_{datetime.now().strftime('%Y%m%dT%H%M%S')}.json"
        with open(report_file, 'w') as f:
            json.dump(summary, f, indent=2)
        
        logger.info(f"📋 Summary report saved to {report_file}")
        logger.info(f"🎯 Results: {successful_reportree}/{total_organisms} ReporTree, {successful_fast_profiles}/{total_organisms} fast_profiles")
        logger.info(f"📁 Alert directories:")
        logger.info(f"   - ReporTree alerts: {self.reportree_alerts_dir}")
        logger.info(f"   - Fast profiles alerts: {self.fast_alerts_dir}")
        
        # Copy files if configured
        self._copy_files_if_configured()
    
    def _is_file_new(self, file_path: Path) -> bool:
        """Check if a file was created/modified during this session."""
        try:
            file_mtime = file_path.stat().st_mtime
            return file_mtime >= self.session_start_time
        except (OSError, AttributeError):
            return False
    
    def _copy_new_files_from_dir(self, src_dir: Path, dest_dir: Path, description: str) -> int:
        """Copy only files that are newer than session start time."""
        copied_count = 0
        
        if not src_dir.exists():
            return copied_count
        
        import shutil
        dest_dir.mkdir(parents=True, exist_ok=True)
        
        # Recursively find and copy new files
        for root, dirs, files in src_dir.walk():
            # Calculate relative path from src_dir
            rel_path = root.relative_to(src_dir)
            dest_root = dest_dir / rel_path
            
            # Create destination directory if needed
            dest_root.mkdir(parents=True, exist_ok=True)
            
            # Copy new files
            for file_name in files:
                src_file = root / file_name
                if self._is_file_new(src_file):
                    dest_file = dest_root / file_name
                    try:
                        shutil.copy2(src_file, dest_file)
                        copied_count += 1
                        logger.debug(f"Copied new file: {src_file.relative_to(src_dir)}")
                    except Exception as e:
                        logger.warning(f"Failed to copy {src_file}: {e}")
        
        if copied_count > 0:
            logger.info(f"📁 Copied {copied_count} new {description} files to: {dest_dir}")
        else:
            logger.info(f"📁 No new {description} files to copy")
        
        return copied_count
    
    def _copy_files_if_configured(self):
        """Copy only new intermediate files and alerts to configured destinations if copying is enabled."""
        copy_config = self.config.get('file_copying', {})
        
        if not copy_config.get('enabled', False):
            logger.debug("File copying is disabled in configuration")
            return
        
        logger.info("📋 Copying new files to backup locations...")
        total_copied = 0
        
        try:
            # Copy new intermediate files if configured
            if copy_config.get('copy_intermediate_files', True):
                intermediate_dest = copy_config.get('intermediate_files_destination')
                if intermediate_dest:
                    dest_dir = Path(intermediate_dest)
                    copied_count = self._copy_new_files_from_dir(
                        self.outbreak_dir / "intermediate_files", 
                        dest_dir, 
                        "intermediate"
                    )
                    total_copied += copied_count
                else:
                    logger.warning("⚠️ intermediate_files_destination not configured")
            
            # Copy new alerts if configured
            if copy_config.get('copy_alerts', True):
                alerts_dest = copy_config.get('alerts_destination')
                if alerts_dest:
                    dest_dir = Path(alerts_dest)
                    copied_count = self._copy_new_files_from_dir(
                        self.alerts_base_dir, 
                        dest_dir, 
                        "alert"
                    )
                    total_copied += copied_count
                else:
                    logger.warning("⚠️ alerts_destination not configured")
            
            if total_copied > 0:
                logger.info(f"🎯 Total new files copied in this session: {total_copied}")
            else:
                logger.info("🎯 No new files to copy - all existing files were from previous sessions")
                
        except Exception as e:
            logger.error(f"❌ Error copying files: {e}")
            logger.info("💡 Check that destination directories are writable and have sufficient space")


def main():
    parser = argparse.ArgumentParser(description="MIMOSA Outbreak Detection System")
    parser.add_argument("--input-dir", required=True, 
                       help="Directory containing JSON files organized by organism subfolders")
    parser.add_argument("--base-dir", required=True,
                       help="Base directory for MIMOSA (contains scripts/ and outbreak_detection/)")
    parser.add_argument("--config", 
                       help="Configuration file (JSON) with thresholds and settings")
    parser.add_argument("--reportree-threshold", type=int, default=10,
                       help="Distance threshold for ReporTree (default: 10)")
    parser.add_argument("--fast-threshold", type=int, default=10,
                       help="Distance threshold for fast_profiles (default: 10)")
    parser.add_argument("--organism", 
                       help="Specific organism to process (e.g., 'saureus'). If not specified, processes all organisms found.")
    parser.add_argument("--verbose", "-v", action="store_true",
                       help="Enable verbose logging")
    
    args = parser.parse_args()
    
    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)
    
    # Load configuration
    config = {
        "reportree_threshold": args.reportree_threshold,
        "fast_threshold": args.fast_threshold
    }
    
    if args.config:
        try:
            with open(args.config, 'r') as f:
                file_config = json.load(f)
                config.update(file_config)
        except Exception as e:
            logger.warning(f"Could not load config file {args.config}: {e}")
    
    # Initialize detector
    detector = OutbreakDetector(args.base_dir, config, args.config)
    
    logger.info("🚀 Starting MIMOSA Outbreak Detection")
    logger.info(f"Input directory: {args.input_dir}")
    logger.info(f"Base directory: {args.base_dir}")
    logger.info(f"ReporTree threshold: {config['reportree_threshold']}")
    logger.info(f"Fast_profiles threshold: {config['fast_threshold']}")
    
    # Display ReporTree version prominently
    reportree_base = config.get("docker", {}).get("reportree_image", "insapathogenomics/reportree")
    reportree_version = config.get("docker", {}).get("reportree_version", "latest")
    logger.info(f"🐳 ReporTree Docker image: {reportree_base}:{reportree_version}")
    
    if args.organism:
        logger.info(f"Organism filter: {args.organism}")
    
    try:
        # Step 1: Find JSON files
        json_files = detector.find_json_files(args.input_dir, args.organism)
        if not json_files:
            logger.error("No JSON files found in input directory")
            return 1
        
        total_files = sum(len(files) for files in json_files.values())
        logger.info(f"Found {total_files} JSON files across {len(json_files)} organisms")
        
        # Step 2: Process JSON files through R script
        processed_files = detector.process_json_files(json_files)
        if not processed_files:
            logger.error("No files were successfully processed by R script")
            return 1
        
        logger.info(f"Successfully processed {len(processed_files)} organism datasets")
        
        # Step 3: Run parallel analyses
        logger.info("🔄 Starting parallel ReporTree and fast_profiles analyses")
        results = detector.run_parallel_analysis(processed_files)
        
        # Step 4: Generate summary
        detector.generate_summary_report(results)
        
        logger.info("🎉 Outbreak detection analysis completed")
        return 0
        
    except KeyboardInterrupt:
        logger.info("Analysis interrupted by user")
        return 1
    except Exception as e:
        logger.error(f"Unexpected error: {e}")
        if args.verbose:
            import traceback
            traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main())