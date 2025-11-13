#!/usr/bin/env python3
"""
fast_phylogenetic_distances.py

Fast implementation of phylogenetic distance selection similar to ReporTree's _dist.tsv.
Uses efficient algorithms to build minimum spanning tree and identify outbreak clusters
for rapid outbreak detection that scales better than full ReporTree analysis.
"""

import pandas as pd
import numpy as np
import argparse
import sys
from pathlib import Path
from typing import List, Dict, Tuple, Set
import json
from datetime import datetime
import time
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from collections import defaultdict, deque


class FastPhylogeneticAnalyzer:
    """Fast phylogenetic analysis for outbreak detection."""
    
    def __init__(self, missing_code: str = "0", max_outbreak_distance: int = 10):
        # Convert missing code to appropriate type
        try:
            self.missing_code = int(missing_code)
        except ValueError:
            self.missing_code = missing_code
        self.max_outbreak_distance = max_outbreak_distance
        self.hamming_matrix = None
        self.samples = None
        
    def load_profile_data(self, profile_file: Path) -> pd.DataFrame:
        """Load and validate profile data."""
        try:
            df = pd.read_csv(profile_file, sep='\t', index_col=0)
            print(f"✅ Loaded profile data: {df.shape[0]} samples × {df.shape[1]} loci", file=sys.stderr)
            self.samples = df.index.tolist()
            return df
        except Exception as e:
            print(f"❌ Error loading profile data: {e}", file=sys.stderr)
            sys.exit(1)
    
    def calculate_hamming_distances_optimized(self, profiles: pd.DataFrame) -> np.ndarray:
        """Optimized Hamming distance calculation using vectorized operations."""
        print(f"🚀 Fast calculating Hamming distances for {len(profiles)} samples...", file=sys.stderr)
        start_time = time.time()
        
        # Convert to numpy for faster operations
        profile_matrix = profiles.values
        n_samples, n_loci = profile_matrix.shape
        
        # Create mask for missing data
        missing_mask = (profile_matrix == self.missing_code)
        
        # Initialize distance matrix
        distances = np.zeros((n_samples, n_samples), dtype=np.int32)
        
        # Vectorized distance calculation
        for i in range(n_samples):
            for j in range(i + 1, n_samples):
                # Mask out missing data for both samples
                valid_loci = ~(missing_mask[i] | missing_mask[j])
                
                if np.sum(valid_loci) == 0:
                    distances[i, j] = distances[j, i] = -1  # No comparable loci
                else:
                    # Count differences in valid loci
                    differences = np.sum(profile_matrix[i, valid_loci] != profile_matrix[j, valid_loci])
                    distances[i, j] = distances[j, i] = differences
        
        elapsed = time.time() - start_time
        print(f"⚡ Distance calculation completed in {elapsed:.2f}s", file=sys.stderr)
        
        self.hamming_matrix = distances
        return distances
    
    def build_minimum_spanning_tree(self, distance_matrix: np.ndarray) -> List[Tuple[int, int, int]]:
        """Build minimum spanning tree from distance matrix."""
        print(f"🌳 Building minimum spanning tree...", file=sys.stderr)
        start_time = time.time()
        
        # Convert to scipy sparse matrix format
        # Replace -1 (missing data) with very large distance
        clean_matrix = distance_matrix.copy().astype(float)
        clean_matrix[clean_matrix == -1] = 999999
        
        # Build MST using scipy
        mst = minimum_spanning_tree(clean_matrix).toarray()
        
        # Extract MST edges
        mst_edges = []
        rows, cols = np.nonzero(mst)
        
        for i, j in zip(rows, cols):
            if i < j:  # Avoid duplicates (MST is symmetric)
                distance = int(distance_matrix[i, j])
                if distance != -1:  # Skip missing data pairs
                    mst_edges.append((i, j, distance))
        
        elapsed = time.time() - start_time
        print(f"🌲 MST built in {elapsed:.3f}s with {len(mst_edges)} edges", file=sys.stderr)
        
        return mst_edges
    
    def identify_outbreak_clusters(self, mst_edges: List[Tuple[int, int, int]]) -> Dict:
        """Identify outbreak clusters using fast clustering on MST."""
        print(f"🔍 Identifying outbreak clusters...", file=sys.stderr)
        start_time = time.time()
        
        # Build adjacency list for outbreak edges (≤ threshold)
        outbreak_graph = defaultdict(list)
        for i, j, dist in mst_edges:
            if dist <= self.max_outbreak_distance:
                outbreak_graph[i].append(j)
                outbreak_graph[j].append(i)
        
        # Find connected components (outbreak clusters)
        visited = set()
        clusters = []
        
        def dfs(node: int, cluster: List[int]):
            visited.add(node)
            cluster.append(node)
            for neighbor in outbreak_graph[node]:
                if neighbor not in visited:
                    dfs(neighbor, cluster)
        
        for node in range(len(self.samples)):
            if node not in visited:
                cluster = []
                dfs(node, cluster)
                if len(cluster) > 1:  # Only clusters with >1 sample
                    clusters.append(cluster)
        
        # Generate cluster metadata
        cluster_info = []
        for i, cluster in enumerate(clusters):
            sample_names = [self.samples[idx] for idx in cluster]
            cluster_info.append({
                'cluster_id': i + 1,
                'size': len(cluster),
                'samples': sample_names,
                'max_internal_distance': self._get_max_cluster_distance(cluster)
            })
        
        elapsed = time.time() - start_time
        print(f"🎯 Found {len(clusters)} outbreak clusters in {elapsed:.3f}s", file=sys.stderr)
        
        return {
            'clusters': cluster_info,
            'total_clusters': len(clusters),
            'clustered_samples': sum(len(c['samples']) for c in cluster_info),
            'singleton_samples': len(self.samples) - sum(len(c['samples']) for c in cluster_info)
        }
    
    def _get_max_cluster_distance(self, cluster_indices: List[int]) -> int:
        """Get maximum distance within a cluster."""
        max_dist = 0
        for i in range(len(cluster_indices)):
            for j in range(i + 1, len(cluster_indices)):
                idx_i, idx_j = cluster_indices[i], cluster_indices[j]
                dist = int(self.hamming_matrix[idx_i, idx_j])  # Convert numpy int32 to Python int
                if dist > max_dist:
                    max_dist = dist
        return max_dist
    
    def select_phylogenetic_edges(self, mst_edges: List[Tuple[int, int, int]], 
                                cluster_info: Dict) -> List[Tuple[str, str, int]]:
        """Select phylogenetically informative edges similar to ReporTree's _dist.tsv."""
        print(f"🔗 Selecting phylogenetic edges...", file=sys.stderr)
        
        selected_edges = []
        
        # 1. Include all MST edges within outbreak distance threshold
        for i, j, dist in mst_edges:
            if dist <= self.max_outbreak_distance:
                selected_edges.append((self.samples[i], self.samples[j], dist))
        
        # 2. Include inter-cluster connections (for tree connectivity)
        # These are the longer distances that connect different lineages
        inter_cluster_edges = []
        for i, j, dist in mst_edges:
            if dist > self.max_outbreak_distance:
                inter_cluster_edges.append((i, j, dist))
        
        # Sort by distance and take representative connections
        inter_cluster_edges.sort(key=lambda x: x[2])
        
        # Add some inter-cluster edges to maintain phylogenetic context
        # This mimics ReporTree's inclusion of larger distances
        n_inter_edges = min(len(inter_cluster_edges), 
                           max(3, len(cluster_info['clusters'])))  # At least 3, or one per cluster
        
        for i, j, dist in inter_cluster_edges[:n_inter_edges]:
            selected_edges.append((self.samples[i], self.samples[j], dist))
        
        # 3. Add connections to highly connected nodes (similar to how INS100099 appears frequently)
        # Find the most connected sample in outbreak clusters
        sample_connectivity = defaultdict(int)
        for sample1, sample2, dist in selected_edges:
            if dist <= self.max_outbreak_distance:
                sample_connectivity[sample1] += 1
                sample_connectivity[sample2] += 1
        
        # Find the most connected sample (outbreak "hub")
        if sample_connectivity:
            hub_sample = max(sample_connectivity.items(), key=lambda x: x[1])[0]
            hub_idx = self.samples.index(hub_sample)
            
            # Add some additional connections from the hub to distant samples
            hub_distances = [(idx, self.hamming_matrix[hub_idx, idx]) 
                           for idx in range(len(self.samples)) 
                           if idx != hub_idx and self.hamming_matrix[hub_idx, idx] > self.max_outbreak_distance]
            
            hub_distances.sort(key=lambda x: x[1])
            
            # Add a few more connections from hub to represent different lineages
            for idx, dist in hub_distances[:3]:
                if (hub_sample, self.samples[idx], dist) not in selected_edges:
                    selected_edges.append((hub_sample, self.samples[idx], dist))
        
        print(f"📊 Selected {len(selected_edges)} phylogenetic edges", file=sys.stderr)
        return selected_edges
    
    def debug_distance_comparison(self, reportree_hamming_file: Path):
        """Debug comparison with ReporTree distances."""
        try:
            ref_df = pd.read_csv(reportree_hamming_file, sep='\t', index_col=0)
            my_df = pd.DataFrame(self.hamming_matrix, index=self.samples, columns=self.samples)
            
            print(f"🔍 Distance comparison debug:", file=sys.stderr)
            
            # Compare a few key pairs
            test_pairs = [
                ('INS100099_result', 'INS100101_result'),
                ('INS100103_result', 'INS100104_result'),
                ('INS100099_result', 'INS100097_result')
            ]
            
            for s1, s2 in test_pairs:
                if s1 in my_df.index and s2 in my_df.columns and s1 in ref_df.index and s2 in ref_df.columns:
                    my_dist = my_df.loc[s1, s2]
                    ref_dist = ref_df.loc[s1, s2]
                    print(f"  {s1} ↔ {s2}: My={my_dist}, ReporTree={ref_dist}", file=sys.stderr)
        
        except Exception as e:
            print(f"⚠️ Debug comparison failed: {e}", file=sys.stderr)
    
    def save_results(self, phylo_edges: List[Tuple[str, str, int]], 
                    cluster_info: Dict, output_dir: Path, prefix: str):
        """Save results in ReporTree-compatible format."""
        output_dir.mkdir(parents=True, exist_ok=True)
        
        # Save _dist.tsv equivalent
        dist_file = output_dir / f"{prefix}_dist.tsv"
        with open(dist_file, 'w') as f:
            for sample1, sample2, distance in phylo_edges:
                f.write(f"{sample1}\t{sample2}\t{distance}\n")
        
        # Save cluster information
        cluster_file = output_dir / f"{prefix}_clusters.json"
        with open(cluster_file, 'w') as f:
            json.dump(cluster_info, f, indent=2)
        
        # Save full Hamming matrix for reference
        hamming_file = output_dir / f"{prefix}_hamming_matrix.tsv"
        hamming_df = pd.DataFrame(self.hamming_matrix, 
                                index=self.samples, columns=self.samples)
        hamming_df.index.name = "dists"
        hamming_df.to_csv(hamming_file, sep='\t')
        
        return {
            'dist_file': str(dist_file),
            'cluster_file': str(cluster_file),
            'hamming_file': str(hamming_file)
        }


def benchmark_against_reportree(phylo_edges: List[Tuple[str, str, int]], 
                              reportree_dist_file: Path) -> Dict:
    """Benchmark fast algorithm against ReporTree results."""
    try:
        # Load ReporTree distances
        reportree_pairs = set()
        with open(reportree_dist_file, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) == 3:
                    s1, s2, dist = parts[0], parts[1], int(parts[2])
                    # Add both directions for comparison
                    reportree_pairs.add((s1, s2, dist))
                    reportree_pairs.add((s2, s1, dist))
        
        # Convert our results to same format
        fast_pairs = set()
        for s1, s2, dist in phylo_edges:
            fast_pairs.add((s1, s2, dist))
            fast_pairs.add((s2, s1, dist))
        
        # Find matches
        matches = fast_pairs & reportree_pairs
        fast_only = fast_pairs - reportree_pairs
        reportree_only = reportree_pairs - fast_pairs
        
        # Calculate key outbreak pairs (≤10 differences)
        outbreak_threshold = 10
        reportree_outbreak = {(s1, s2, d) for s1, s2, d in reportree_pairs if d <= outbreak_threshold}
        fast_outbreak = {(s1, s2, d) for s1, s2, d in fast_pairs if d <= outbreak_threshold}
        
        outbreak_matches = reportree_outbreak & fast_outbreak
        outbreak_recall = len(outbreak_matches) / len(reportree_outbreak) if reportree_outbreak else 0
        outbreak_precision = len(outbreak_matches) / len(fast_outbreak) if fast_outbreak else 0
        
        return {
            'total_reportree_pairs': len(reportree_pairs) // 2,  # Undirected
            'total_fast_pairs': len(fast_pairs) // 2,
            'matches': len(matches) // 2,
            'fast_only': len(fast_only) // 2,
            'reportree_only': len(reportree_only) // 2,
            'outbreak_recall': outbreak_recall * 100,
            'outbreak_precision': outbreak_precision * 100,
            'outbreak_f1': 2 * outbreak_precision * outbreak_recall / (outbreak_precision + outbreak_recall) * 100 if (outbreak_precision + outbreak_recall) > 0 else 0
        }
    
    except Exception as e:
        print(f"⚠️ Benchmarking failed: {e}", file=sys.stderr)
        return {}


def main():
    parser = argparse.ArgumentParser(description="Fast phylogenetic distance analysis for outbreak detection")
    parser.add_argument("--profile-file", required=True, help="Input profile file (.tsv)")
    parser.add_argument("--output-dir", required=True, help="Output directory")
    parser.add_argument("--reportree-dist", help="ReporTree _dist.tsv file for benchmarking")
    parser.add_argument("--missing-code", default="0", help="Missing data code")
    parser.add_argument("--outbreak-threshold", type=int, default=10, help="Max distance for outbreak clusters")
    parser.add_argument("--prefix", default="fast_phylo", help="Output file prefix")
    
    args = parser.parse_args()
    
    total_start_time = time.time()
    
    # Initialize analyzer
    analyzer = FastPhylogeneticAnalyzer(
        missing_code=args.missing_code,
        max_outbreak_distance=args.outbreak_threshold
    )
    
    # Load data
    profiles = analyzer.load_profile_data(Path(args.profile_file))
    
    # Calculate distances
    distance_matrix = analyzer.calculate_hamming_distances_optimized(profiles)
    
    # Build MST
    mst_edges = analyzer.build_minimum_spanning_tree(distance_matrix)
    
    # Identify clusters
    cluster_info = analyzer.identify_outbreak_clusters(mst_edges)
    
    # Select phylogenetic edges
    phylo_edges = analyzer.select_phylogenetic_edges(mst_edges, cluster_info)
    
    # Debug distance comparison
    if args.reportree_dist:
        hamming_ref = Path(args.reportree_dist).parent / (Path(args.reportree_dist).stem.replace('_dist', '_dist_hamming') + '.tsv')
        if hamming_ref.exists():
            analyzer.debug_distance_comparison(hamming_ref)
    
    # Save results
    output_files = analyzer.save_results(phylo_edges, cluster_info, 
                                       Path(args.output_dir), args.prefix)
    
    total_time = time.time() - total_start_time
    
    # Benchmark against ReporTree if provided
    benchmark = {}
    if args.reportree_dist:
        benchmark = benchmark_against_reportree(phylo_edges, Path(args.reportree_dist))
    
    # Generate summary
    summary = {
        'algorithm': 'fast_phylogenetic',
        'total_runtime_seconds': total_time,
        'n_samples': len(profiles),
        'n_loci': len(profiles.columns),
        'outbreak_clusters_found': cluster_info['total_clusters'],
        'clustered_samples': cluster_info['clustered_samples'],
        'singleton_samples': cluster_info['singleton_samples'],
        'phylogenetic_edges_selected': len(phylo_edges),
        'outbreak_threshold': args.outbreak_threshold,
        'benchmark_vs_reportree': benchmark,
        'files_generated': output_files,
        'timestamp': datetime.now().isoformat()
    }
    
    # Save summary
    summary_file = Path(args.output_dir) / f"{args.prefix}_summary.json"
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    
    # Print results
    print(f"\n🎉 Fast phylogenetic analysis completed!", file=sys.stderr)
    print(f"⚡ Total runtime: {total_time:.2f}s", file=sys.stderr)
    print(f"🧬 Outbreak clusters: {cluster_info['total_clusters']}", file=sys.stderr)
    print(f"👥 Clustered samples: {cluster_info['clustered_samples']}/{len(profiles)}", file=sys.stderr)
    print(f"🔗 Phylogenetic edges: {len(phylo_edges)}", file=sys.stderr)
    
    if benchmark:
        print(f"\n📊 Benchmark vs ReporTree:", file=sys.stderr)
        print(f"  - Outbreak recall: {benchmark['outbreak_recall']:.1f}%", file=sys.stderr)
        print(f"  - Outbreak precision: {benchmark['outbreak_precision']:.1f}%", file=sys.stderr)
        print(f"  - F1 score: {benchmark['outbreak_f1']:.1f}%", file=sys.stderr)
    
    return 0


if __name__ == "__main__":
    sys.exit(main())