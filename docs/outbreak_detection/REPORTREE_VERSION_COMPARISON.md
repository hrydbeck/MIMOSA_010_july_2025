## ReporTree Version Comparison Results

### Summary

**✅ CONFIRMED: ReporTree latest version produces MORE output files than v2.5.4**

### Detailed Comparison

| Metric                        | v2.5.4 | latest | Difference   |
| ----------------------------- | ------ | ------ | ------------ |
| **Total Files**               | 14     | 16     | **+2 files** |
| **ReporTree Version**         | 2.5.4  | 2.6.0  |              |
| **GrapeTree Scripts Version** | 1.5.0  | 1.6.0  |              |
| **Metadata Report Version**   | 1.1.0  | 1.4.0  |              |

### Files Present in Both Versions

- ✅ `*.log` - Execution logs
- ✅ `*.nwk` - Newick tree format
- ✅ `*_clean_missing_matrix.tsv` - Cleaned profile matrix
- ✅ `*_clusterComposition.tsv` - Cluster composition
- ✅ `*_dist.tsv` - Distance matrix
- ✅ `*_dist_grapetree.tsv` - GrapeTree distance matrix
- ✅ `*_dist_hamming.tsv` - Hamming distance matrix
- ✅ `*_loci_used.txt` - List of loci used in analysis
- ✅ `*_metadata_w_partitions.tsv` - Metadata with partition info
- ✅ `*_partitions.tsv` - Sample partitions
- ✅ `*_partitions_summary.tsv` - Partition summary
- ✅ `*_redundantSamples.txt` - Redundant samples

### Additional Files ONLY in Latest Version

1. **`latest_flt_samples_matrix.tsv` (57K)**
   - Filtered samples matrix after quality control
   - Contains cleaned allelic profiles for samples that passed filtering
2. **`latest_loci_report.tsv` (354 bytes)**
   - Quality report for each sample showing:
     - Number of missing loci
     - Number of called loci
     - Percentage of loci called
   - Example: INS24_result has 82 missing, 1779 called (95.6% called)

### Technical Differences Observed

- **Sample Filtering**: Latest version includes explicit sample filtering step with threshold reporting
- **Quality Metrics**: Latest version provides detailed loci quality statistics per sample
- **Enhanced Reporting**: More comprehensive output with additional quality control files

### Recommendation

**Use ReporTree `latest` version** because:

1. ✅ **Richer Output**: 2 additional important files for quality assessment
2. ✅ **Better Quality Control**: Explicit sample filtering and quality reporting
3. ✅ **Enhanced Analysis**: More comprehensive phylogenetic analysis results
4. ✅ **Updated Components**: All internal scripts updated to newer versions
5. ✅ **Same Core Results**: All essential files (trees, partitions, distances) still generated

The additional files in the latest version provide valuable quality control information that helps assess the reliability of the clustering analysis, making it superior for outbreak detection purposes.
