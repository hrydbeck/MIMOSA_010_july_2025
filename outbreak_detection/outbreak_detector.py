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
    def __init__(self, base_dir: str, config: Optional[Dict] = None):
        self.base_dir = Path(base_dir)
        self.config = config or {}
        
        # Directory structure
        self.outbreak_dir = self.base_dir / "outbreak_detection"
        self.scripts_dir = self.base_dir / "scripts"
        self.profiles_dir = self.outbreak_dir / "intermediate_files" / "profiles_for_reportree"
        self.clusters_dir = self.outbreak_dir / "intermediate_files" / "clusters"
        self.fast_profiles_dir = self.outbreak_dir / "fast_profiles"
        self.ref_dir = self.fast_profiles_dir / "ref"
        
        # Alert directories as requested
        self.alerts_base_dir = self.base_dir / "alerts"
        self.reportree_alerts_dir = self.alerts_base_dir / "reportree"
        self.fast_alerts_dir = self.alerts_base_dir / "fast"
        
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
    
    def find_json_files(self, input_dir: str) -> Dict[str, List[str]]:
        """Find JSON files organized by subfolder (organism)."""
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
            files = list(subfolder.glob("*.json"))
            
            if files:
                json_files[organism] = [str(f) for f in files]
                logger.info(f"Found {len(files)} JSON files for {organism}")
        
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
            
            cmd = [
                sys.executable,
                str(self.reportree_script),
                "--base-dir", str(self.outbreak_dir),
                "--organism", organism,
                "--threshold", str(self.config.get("reportree_threshold", 10))
            ]
            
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
    
    def _generate_reportree_alert(self, organism: str, profile_file: str, metadata_file: str) -> None:
        """Generate timestamped ReporTree alert after successful analysis."""
        try:
            timestamp = datetime.now().strftime("%Y%m%dT%H%M%SZ")
            
            # Look for cluster analysis results
            organism_cluster_dir = self.clusters_dir / organism
            if not organism_cluster_dir.exists():
                logger.warning(f"No cluster directory found for {organism}")
                return
            
            # Find latest partition files
            partition_files = list(organism_cluster_dir.glob("*/*_partitions.tsv"))
            distance_files = list(organism_cluster_dir.glob("*/*_dist_hamming.tsv"))
            
            if not partition_files:
                logger.warning(f"No partition files found for ReporTree alert generation for {organism}")
                return
            
            # Sort by modification time (most recent first)
            partition_files.sort(key=lambda x: x.stat().st_mtime, reverse=True)
            latest_partition = partition_files[0]
            
            # Create alert data
            alert_data = {
                "timestamp": datetime.utcnow().isoformat() + "Z",
                "alert_type": "reportree_analysis",
                "source": "reportree",
                "organism": organism,
                "threshold": self.config.get("reportree_threshold", 10),
                "profile_file": str(Path(profile_file).name),
                "metadata_file": str(Path(metadata_file).name),
                "partition_file": str(latest_partition.name),
                "cluster_analysis": {
                    "partition_files_found": len(partition_files),
                    "distance_files_found": len(distance_files),
                    "latest_analysis": latest_partition.parent.name
                }
            }
            
            # Try to parse partition file for cluster information
            try:
                with open(latest_partition, 'r') as f:
                    lines = f.readlines()
                    if len(lines) > 1:  # Has header + data
                        alert_data["cluster_analysis"]["sample_count"] = len(lines) - 1
                        alert_data["cluster_analysis"]["partition_data_available"] = True
            except Exception as e:
                logger.warning(f"Could not parse partition file {latest_partition}: {e}")
                alert_data["cluster_analysis"]["partition_data_available"] = False
            
            # Save ReporTree alert (JSON)
            alert_filename = f"reportree_{organism}_{timestamp}.json"
            alert_file = self.reportree_alerts_dir / alert_filename
            
            with open(alert_file, 'w') as f:
                json.dump(alert_data, f, indent=2)
            
            # Generate companion markdown alert
            markdown_filename = f"reportree_{organism}_{timestamp}.md"
            markdown_file = self.reportree_alerts_dir / markdown_filename
            self._generate_reportree_markdown(alert_data, markdown_file, latest_partition)
            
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
    detector = OutbreakDetector(args.base_dir, config)
    
    logger.info("🚀 Starting MIMOSA Outbreak Detection")
    logger.info(f"Input directory: {args.input_dir}")
    logger.info(f"Base directory: {args.base_dir}")
    logger.info(f"ReporTree threshold: {config['reportree_threshold']}")
    logger.info(f"Fast_profiles threshold: {config['fast_threshold']}")
    
    try:
        # Step 1: Find JSON files
        json_files = detector.find_json_files(args.input_dir)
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