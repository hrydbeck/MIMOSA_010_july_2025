#!/usr/bin/env python3
"""
Test script to verify the new file copying configuration.
"""

import json
import sys
from pathlib import Path

def test_config():
    config_path = Path("/home/halfdan/projects_u_22_04/MIMOSA_010_july_2025/outbreak_detection/config.json")
    
    print("🧪 Testing file copying configuration...")
    
    try:
        with open(config_path, 'r') as f:
            config = json.load(f)
        
        file_copying = config.get("file_copying", {})
        
        print(f"✅ Configuration loaded successfully")
        print(f"📋 File copying settings:")
        print(f"   - Enabled: {file_copying.get('enabled', False)}")
        print(f"   - Copy intermediate files: {file_copying.get('copy_intermediate_files', True)}")
        print(f"   - Copy alerts: {file_copying.get('copy_alerts', True)}")
        print(f"   - Intermediate files destination: {file_copying.get('intermediate_files_destination', 'Not set')}")
        print(f"   - Alerts destination: {file_copying.get('alerts_destination', 'Not set')}")
        
        if file_copying.get("enabled", False):
            print("⚠️ File copying is ENABLED - files will be copied after processing")
        else:
            print("ℹ️ File copying is DISABLED - no files will be copied")
            
        return True
        
    except Exception as e:
        print(f"❌ Error loading configuration: {e}")
        return False

if __name__ == "__main__":
    success = test_config()
    sys.exit(0 if success else 1)