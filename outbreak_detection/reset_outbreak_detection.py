#!/usr/bin/env python3
"""
reset_outbreak_detection.py

Reset script for MIMOSA outbreak detection system
Cleans up intermediate files, alerts, and restores folders to initial state
"""

import os
import shutil
import glob
from pathlib import Path


def reset_directory(dir_path: Path, description: str):
    """Safely remove and recreate directory with .gitkeep"""
    print(f"🗂️  Resetting {description}...")
    
    if dir_path.exists():
        print(f"   - Removing existing content from: {dir_path}")
        # Remove all contents but preserve the directory
        for item in dir_path.iterdir():
            if item.is_file():
                item.unlink()
            elif item.is_dir():
                shutil.rmtree(item)
    else:
        print(f"   - Creating directory: {dir_path}")
        dir_path.mkdir(parents=True, exist_ok=True)
    
    # Create .gitkeep to ensure directory is tracked
    gitkeep = dir_path / ".gitkeep"
    gitkeep.touch()
    
    print(f"   ✅ {description} reset successfully")
    print()


def main():
    script_dir = Path(__file__).parent
    base_dir = script_dir.parent
    
    print("🧹 MIMOSA Outbreak Detection Reset Script")
    print("================================================")
    print(f"Base directory: {base_dir}")
    print(f"Script directory: {script_dir}")
    print()
    
    # Reset intermediate files
    print("🔄 Resetting intermediate files...")
    reset_directory(script_dir / "intermediate_files" / "profiles_for_reportree", 
                    "Profiles for ReporTree")
    reset_directory(script_dir / "intermediate_files" / "clusters", 
                    "ReporTree clusters")
    
    # Reset test comparison files
    print("🔄 Resetting test comparison files...")
    test_comparison_dir = script_dir / "test_comparison"
    if test_comparison_dir.exists():
        print("   - Removing test comparison results...")
        for item in test_comparison_dir.iterdir():
            if item.is_file():
                item.unlink()
            elif item.is_dir():
                shutil.rmtree(item)
        gitkeep = test_comparison_dir / ".gitkeep"
        gitkeep.touch()
        print("   ✅ Test comparison files cleared")
    
    # Reset fast_phylo_test files
    print("🔄 Resetting fast_phylo_test files...")
    fast_phylo_test_dir = script_dir / "fast_phylo_test"
    if fast_phylo_test_dir.exists():
        print("   - Removing fast phylo test results...")
        for item in fast_phylo_test_dir.iterdir():
            if item.is_file():
                item.unlink()
            elif item.is_dir():
                shutil.rmtree(item)
        gitkeep = fast_phylo_test_dir / ".gitkeep"
        gitkeep.touch()
        print("   ✅ Fast phylo test files cleared")
    
    # Reset fast_profiles reference data
    print("🔄 Resetting fast_profiles reference data...")
    reset_directory(script_dir / "fast_profiles" / "ref", 
                    "Fast profiles reference")
    
    # Clean fast_profiles __pycache__
    fast_profiles_cache = script_dir / "fast_profiles" / "__pycache__"
    if fast_profiles_cache.exists():
        print("   - Removing fast_profiles Python cache...")
        shutil.rmtree(fast_profiles_cache)
        print("   ✅ Fast profiles cache cleared")
    
    # Reset alerts - consolidated in outbreak_detection/alerts/
    print("🔄 Resetting alerts...")
    reset_directory(script_dir / "alerts" / "fast_profiles", 
                    "Fast profiles alerts")
    reset_directory(script_dir / "alerts" / "reportree", 
                    "ReporTree alerts")
    
    # Clean up Python cache files
    print("🧹 Cleaning Python cache files...")
    pycache_dirs = list(script_dir.rglob("__pycache__"))
    pyc_files = list(script_dir.rglob("*.pyc"))
    
    for cache_dir in pycache_dirs:
        if cache_dir.is_dir():
            shutil.rmtree(cache_dir)
    
    for pyc_file in pyc_files:
        if pyc_file.is_file():
            pyc_file.unlink()
    
    print(f"   ✅ Removed {len(pycache_dirs)} cache directories and {len(pyc_files)} .pyc files")
    print()
    
    # Clean up temporary files
    print("🧹 Cleaning temporary files...")
    temp_patterns = ["*.tmp", "*.temp"]
    log_patterns = ["*.log"]
    
    temp_files = []
    for pattern in temp_patterns:
        temp_files.extend(script_dir.rglob(pattern))
    
    log_files = []
    for pattern in log_patterns:
        log_files.extend(base_dir.rglob(pattern))
    
    for temp_file in temp_files + log_files:
        if temp_file.is_file():
            temp_file.unlink()
    
    print(f"   ✅ Removed {len(temp_files + log_files)} temporary files")
    print()
    
    # Show final directory structure
    print("📁 Final directory structure:")
    dirs_to_check = [
        (script_dir / "intermediate_files" / "profiles_for_reportree", 
         "outbreak_detection/intermediate_files/profiles_for_reportree/"),
        (script_dir / "intermediate_files" / "clusters", 
         "outbreak_detection/intermediate_files/clusters/"),
        (script_dir / "test_comparison", 
         "outbreak_detection/test_comparison/"),
        (script_dir / "fast_phylo_test", 
         "outbreak_detection/fast_phylo_test/"),
        (script_dir / "fast_profiles" / "ref", 
         "outbreak_detection/fast_profiles/ref/"),
        (script_dir / "alerts" / "fast_profiles", 
         "outbreak_detection/alerts/fast_profiles/"),
        (script_dir / "alerts" / "reportree", 
         "outbreak_detection/alerts/reportree/")
    ]
    
    for dir_path, description in dirs_to_check:
        if dir_path.exists():
            item_count = len(list(dir_path.iterdir()))
            print(f"   {description} - {item_count} items")
        else:
            print(f"   {description} - (does not exist)")
    
    print()
    print("✅ MIMOSA Outbreak Detection system has been reset successfully!")
    print()
    print("📝 What was reset:")
    print("   • All intermediate profile files for ReporTree")
    print("   • All ReporTree cluster analysis results")
    print("   • All test comparison files (ReporTree version comparisons)")
    print("   • All fast phylo test results")
    print("   • All fast_profiles reference data")
    print("   • All consolidated alerts (fast_profiles and reportree)")
    print("   • Python cache files (__pycache__, *.pyc)")
    print("   • Temporary files (*.tmp, *.temp, *.log)")
    print()
    print("💡 The system is now ready for a fresh outbreak detection run.")
    print("   Run: python outbreak_detection/outbreak_detector.py --help")


if __name__ == "__main__":
    main()