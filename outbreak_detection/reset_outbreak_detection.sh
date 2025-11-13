#!/bin/bash
# reset_outbreak_detection.sh
# 
# Reset script for MIMOSA outbreak detection system
# Cleans up intermediate files, alerts, and restores folders to initial state

set -e  # Exit on any error

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"

echo "🧹 MIMOSA Outbreak Detection Reset Script"
echo "================================================"
echo "Base directory: $BASE_DIR"
echo "Script directory: $SCRIPT_DIR"
echo ""

# Function to safely remove and recreate directory
reset_directory() {
    local dir_path="$1"
    local description="$2"
    
    echo "🗂️  Resetting $description..."
    
    if [ -d "$dir_path" ]; then
        echo "   - Removing existing content from: $dir_path"
        rm -rf "$dir_path"/*
    else
        echo "   - Creating directory: $dir_path"
    fi
    
    mkdir -p "$dir_path"
    
    # Create .gitkeep to ensure directory is tracked
    touch "$dir_path/.gitkeep"
    
    echo "   ✅ $description reset successfully"
    echo ""
}

# Reset intermediate files
echo "🔄 Resetting intermediate files..."
reset_directory "$SCRIPT_DIR/intermediate_files/profiles_for_reportree" "Profiles for ReporTree"
reset_directory "$SCRIPT_DIR/intermediate_files/clusters" "ReporTree clusters"

# Reset test comparison files
echo "🔄 Resetting test comparison files..."
if [ -d "$SCRIPT_DIR/test_comparison" ]; then
    echo "   - Removing test comparison results..."
    rm -rf "$SCRIPT_DIR/test_comparison"/*
    mkdir -p "$SCRIPT_DIR/test_comparison"
    touch "$SCRIPT_DIR/test_comparison/.gitkeep"
    echo "   ✅ Test comparison files cleared"
fi

# Reset fast_phylo_test files
echo "🔄 Resetting fast_phylo_test files..."
if [ -d "$SCRIPT_DIR/fast_phylo_test" ]; then
    echo "   - Removing fast phylo test results..."
    rm -rf "$SCRIPT_DIR/fast_phylo_test"/*
    mkdir -p "$SCRIPT_DIR/fast_phylo_test"
    touch "$SCRIPT_DIR/fast_phylo_test/.gitkeep"
    echo "   ✅ Fast phylo test files cleared"
fi

# Reset fast_profiles reference data and alerts
echo "🔄 Resetting fast_profiles reference data..."
reset_directory "$SCRIPT_DIR/fast_profiles/ref" "Fast profiles reference"

# Clean fast_profiles __pycache__
if [ -d "$SCRIPT_DIR/fast_profiles/__pycache__" ]; then
    echo "   - Removing fast_profiles Python cache..."
    rm -rf "$SCRIPT_DIR/fast_profiles/__pycache__"
    echo "   ✅ Fast profiles cache cleared"
fi

# Reset alerts - consolidated in outbreak_detection/alerts/
echo "🔄 Resetting alerts..."
reset_directory "$SCRIPT_DIR/alerts/fast_profiles" "Fast profiles alerts"
reset_directory "$SCRIPT_DIR/alerts/reportree" "ReporTree alerts"

# Clean up any Python cache files
echo "🧹 Cleaning Python cache files..."
find "$SCRIPT_DIR" -name "__pycache__" -type d -exec rm -rf {} + 2>/dev/null || true
find "$SCRIPT_DIR" -name "*.pyc" -delete 2>/dev/null || true
echo "   ✅ Python cache cleaned"
echo ""

# Clean up any temporary files
echo "🧹 Cleaning temporary files..."
find "$SCRIPT_DIR" -name "*.tmp" -delete 2>/dev/null || true
find "$SCRIPT_DIR" -name "*.temp" -delete 2>/dev/null || true
find "$BASE_DIR" -name "*.log" -delete 2>/dev/null || true
echo "   ✅ Temporary files cleaned"
echo ""

# Show final directory structure
echo "📁 Final directory structure:"
if [ -d "$SCRIPT_DIR/intermediate_files/profiles_for_reportree" ]; then
    echo "   outbreak_detection/intermediate_files/profiles_for_reportree/ - $(ls -la "$SCRIPT_DIR/intermediate_files/profiles_for_reportree" | wc -l) items"
fi
if [ -d "$SCRIPT_DIR/intermediate_files/clusters" ]; then
    echo "   outbreak_detection/intermediate_files/clusters/ - $(ls -la "$SCRIPT_DIR/intermediate_files/clusters" | wc -l) items"
fi
if [ -d "$SCRIPT_DIR/test_comparison" ]; then
    echo "   outbreak_detection/test_comparison/ - $(ls -la "$SCRIPT_DIR/test_comparison" | wc -l) items"
fi
if [ -d "$SCRIPT_DIR/fast_phylo_test" ]; then
    echo "   outbreak_detection/fast_phylo_test/ - $(ls -la "$SCRIPT_DIR/fast_phylo_test" | wc -l) items"
fi
if [ -d "$SCRIPT_DIR/fast_profiles/ref" ]; then
    echo "   outbreak_detection/fast_profiles/ref/ - $(ls -la "$SCRIPT_DIR/fast_profiles/ref" | wc -l) items"
fi
if [ -d "$SCRIPT_DIR/alerts/fast_profiles" ]; then
    echo "   outbreak_detection/alerts/fast_profiles/ - $(ls -la "$SCRIPT_DIR/alerts/fast_profiles" | wc -l) items"
fi
if [ -d "$SCRIPT_DIR/alerts/reportree" ]; then
    echo "   outbreak_detection/alerts/reportree/ - $(ls -la "$SCRIPT_DIR/alerts/reportree" | wc -l) items"
fi
echo ""

echo "✅ MIMOSA Outbreak Detection system has been reset successfully!"
echo ""
echo "📝 What was reset:"
echo "   • All intermediate profile files for ReporTree"
echo "   • All ReporTree cluster analysis results"
echo "   • All test comparison files (ReporTree version comparisons)"
echo "   • All fast phylo test results"
echo "   • All fast_profiles reference data"
echo "   • All consolidated alerts (fast_profiles and reportree)"
echo "   • Python cache files (__pycache__, *.pyc)"
echo "   • Temporary files (*.tmp, *.temp, *.log)"
echo ""
echo "💡 The system is now ready for a fresh outbreak detection run."
echo "   Run: python outbreak_detection/outbreak_detector.py --help"