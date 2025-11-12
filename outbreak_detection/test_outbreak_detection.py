#!/usr/bin/env python3
"""
test_outbreak_detection.py

Simple test script to verify outbreak detection functionality.
Creates sample JSON files and runs the complete workflow.
"""

import os
import json
import tempfile
import shutil
import sys
from pathlib import Path
from datetime import datetime


def create_sample_json_files(test_dir: Path) -> None:
    """Create sample Jasen JSON files for testing."""
    
    # Create organism directories
    s_aureus_dir = test_dir / "staphylococcus_aureus"
    s_aureus_dir.mkdir(parents=True, exist_ok=True)
    
    # Sample S. aureus JSON files
    for i in range(3):
        sample_data = {
            "jasenid": f"SA_TEST_{i+1:03d}",
            "sample": f"SA_TEST_{i+1:03d}",
            "typing_result": [
                {
                    "type": "cgmlst",
                    "software": "chewbbaca",
                    "result": {
                        "alleles": {
                            f"locus_{j:04d}": str((i * 100 + j) % 999 + 1) 
                            for j in range(1, 101)  # 100 loci
                        }
                    }
                }
            ],
            "metadata": {
                "run_date": datetime.now().isoformat(),
                "version": "test_1.0"
            }
        }
        
        with open(s_aureus_dir / f"sample_{i+1:03d}.json", 'w') as f:
            json.dump(sample_data, f, indent=2)
    
    print(f"✅ Created 3 sample JSON files in {s_aureus_dir}")


def run_outbreak_detection_test(base_dir: Path, test_input_dir: Path) -> bool:
    """Run the outbreak detection system with test data."""
    
    outbreak_script = base_dir / "outbreak_detection" / "outbreak_detector.py"
    config_file = base_dir / "outbreak_detection" / "config.json"
    
    if not outbreak_script.exists():
        print(f"❌ Outbreak detection script not found: {outbreak_script}")
        return False
    
    # Run the outbreak detection
    import subprocess
    
    cmd = [
        sys.executable,
        str(outbreak_script),
        "--input-dir", str(test_input_dir),
        "--base-dir", str(base_dir),
        "--config", str(config_file) if config_file.exists() else "",
        "--verbose"
    ]
    
    print(f"🚀 Running: {' '.join(cmd)}")
    
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=False)
        
        print("📤 STDOUT:")
        print(result.stdout)
        
        if result.stderr:
            print("⚠️ STDERR:")
            print(result.stderr)
        
        if result.returncode == 0:
            print("✅ Outbreak detection test completed successfully")
            return True
        else:
            print(f"❌ Outbreak detection test failed with return code {result.returncode}")
            return False
            
    except Exception as e:
        print(f"❌ Exception running outbreak detection: {e}")
        return False


def check_output_files(base_dir: Path) -> None:
    """Check what output files were created."""
    
    outbreak_dir = base_dir / "outbreak_detection"
    
    # Check profiles directory
    profiles_dir = outbreak_dir / "intermediate_files" / "profiles_for_reportree"
    if profiles_dir.exists():
        print(f"📁 Profiles directory: {profiles_dir}")
        for subdir in profiles_dir.iterdir():
            if subdir.is_dir():
                files = list(subdir.glob("*"))
                print(f"   {subdir.name}: {len(files)} files")
                for f in files[:3]:  # Show first 3 files
                    print(f"     - {f.name}")
    
    # Check clusters directory
    clusters_dir = outbreak_dir / "intermediate_files" / "clusters"
    if clusters_dir.exists():
        print(f"📁 Clusters directory: {clusters_dir}")
        for subdir in clusters_dir.iterdir():
            if subdir.is_dir():
                files = list(subdir.glob("**/*"))
                print(f"   {subdir.name}: {len(files)} files")
    
    # Check new alert directories
    alerts_base_dir = base_dir / "alerts"
    if alerts_base_dir.exists():
        print(f"📁 Alerts base directory: {alerts_base_dir}")
        
        # Check ReporTree alerts
        reportree_alerts_dir = alerts_base_dir / "reportree"
        if reportree_alerts_dir.exists():
            files = list(reportree_alerts_dir.glob("*"))
            print(f"   ReporTree alerts: {len(files)} files")
            for f in files[:3]:  # Show first 3 files
                print(f"     - {f.name}")
        
        # Check Fast alerts
        fast_alerts_dir = alerts_base_dir / "fast"
        if fast_alerts_dir.exists():
            files = list(fast_alerts_dir.glob("*"))
            print(f"   Fast alerts: {len(files)} files")
            for f in files[:3]:  # Show first 3 files
                print(f"     - {f.name}")
    
    # Check old alerts directory (for backward compatibility)
    old_alerts_dir = outbreak_dir / "fast_profiles" / "alerts"
    if old_alerts_dir.exists():
        files = list(old_alerts_dir.glob("*"))
        if files:
            print(f"📁 Legacy alerts directory: {old_alerts_dir}")
            print(f"   {len(files)} files (these should migrate to ./alerts/)")
            for f in files[:3]:
                print(f"     - {f.name}")
    
    # Check reference directory
    ref_dir = outbreak_dir / "fast_profiles" / "ref"
    if ref_dir.exists():
        print(f"📁 Reference directory: {ref_dir}")
        for subdir in ref_dir.iterdir():
            if subdir.is_dir():
                files = list(subdir.glob("*"))
                print(f"   {subdir.name}: {len(files)} files")


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description="Test MIMOSA outbreak detection system")
    parser.add_argument("--base-dir", required=True,
                       help="Base directory for MIMOSA (contains scripts/ and outbreak_detection/)")
    parser.add_argument("--keep-files", action="store_true",
                       help="Keep test files after completion")
    
    args = parser.parse_args()
    
    base_dir = Path(args.base_dir)
    
    if not base_dir.exists():
        print(f"❌ Base directory does not exist: {base_dir}")
        return 1
    
    # Create temporary test directory
    if args.keep_files:
        test_dir = base_dir / "test_outbreak_data"
        test_dir.mkdir(exist_ok=True)
        cleanup = False
    else:
        test_dir = Path(tempfile.mkdtemp(prefix="mimosa_outbreak_test_"))
        cleanup = True
    
    try:
        print(f"📁 Using test directory: {test_dir}")
        
        # Create sample data
        print("📝 Creating sample JSON files...")
        create_sample_json_files(test_dir)
        
        # Run outbreak detection
        print("🔍 Running outbreak detection...")
        success = run_outbreak_detection_test(base_dir, test_dir)
        
        # Check outputs
        print("📊 Checking output files...")
        check_output_files(base_dir)
        
        if success:
            print("🎉 Test completed successfully!")
            return 0
        else:
            print("❌ Test failed!")
            return 1
            
    finally:
        if cleanup and test_dir.exists():
            shutil.rmtree(test_dir)
            print(f"🧹 Cleaned up test directory: {test_dir}")


if __name__ == "__main__":
    sys.exit(main())