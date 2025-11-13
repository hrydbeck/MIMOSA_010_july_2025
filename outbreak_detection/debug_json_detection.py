#!/usr/bin/env python3
"""
Debug script to test JSON file detection in the outbreak detector.
"""

import sys
from pathlib import Path

# Add the outbreak_detection directory to path so we can import the detector
sys.path.append('/home/halfdan/projects_u_22_04/MIMOSA_010_july_2025/outbreak_detection')

from outbreak_detector import OutbreakDetector

def debug_json_detection():
    print("🔍 Debugging JSON file detection...")
    
    # Test path
    test_path = "/mnt/arkiv02/8_Bioinformatics/Halfdan_arkiv02/wsl_ubuntu/run_jasen/out/saureus/"
    
    print(f"📁 Testing path: {test_path}")
    
    # Check if path exists
    path_obj = Path(test_path)
    print(f"   Path exists: {path_obj.exists()}")
    print(f"   Is directory: {path_obj.is_dir()}")
    
    if path_obj.exists():
        print(f"   Contents:")
        try:
            for item in path_obj.iterdir():
                print(f"     - {item.name} ({'dir' if item.is_dir() else 'file'})")
        except Exception as e:
            print(f"     Error listing contents: {e}")
    
    # Test the actual detector method
    print("\n🧬 Testing OutbreakDetector.find_json_files()...")
    
    try:
        detector = OutbreakDetector("/home/halfdan/projects_u_22_04/MIMOSA_010_july_2025")
        json_files = detector.find_json_files(test_path, "saureus")
        
        print(f"   Result: {json_files}")
        
        if json_files:
            for organism, files in json_files.items():
                print(f"   Organism: {organism}")
                print(f"   Files found: {len(files)}")
                for f in files[:3]:  # Show first 3 files
                    print(f"     - {f}")
                if len(files) > 3:
                    print(f"     ... and {len(files) - 3} more")
        else:
            print("   No JSON files found")
            
    except Exception as e:
        print(f"   Error: {e}")
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    debug_json_detection()