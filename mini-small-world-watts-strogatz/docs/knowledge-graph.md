# Knowledge Graph ? Small-World Watts-Strogatz Model

## L1: Definitions

| # | Concept | C Implementation | Lean Formalization |
|---|---------|-----------------|-------------------|
| 1 | Simple undirected graph G=(V,E) | `adj_matrix_t`, `adj_list_t` (graph_core.h) | `SimpleGraph n` (small_world.lean) |
| 2 | Degree k_v = |N(v)| | `adj_matrix_degree`, `adj_list_degree` | `degree` (small_world.lean) |
| 3 | Edge count m = |E| | `adj_matrix_count_edges`, `adj_list_count_edges` | `edgeCount` (small_world.lean) |
| 4 | Ring lattice C(n,k) | `ring_lattice_create` (ws_model.c) | `ringLattice` (small_world.lean) |
| 5 | Watts-Strogatz model WS(n,k,p) | `ws_generate`, `ws_params_t` (ws_model.h) | ? (stochastic) |
| 6 | Rewiring probability p | `ws_params_t.p` | ? |
| 7 | Local clustering C_v = 2e_v/(k_v(k_v-1)) | `local_clustering_coefficient_vertex` (network_metrics.c) | `localClusteringCoeff` (small_world.lean) |
| 8 | Global clustering (WS mean) C = (1/n)?C_v | `global_clustering_ws_mean` (network_metrics.c) | `globalClusteringCoeff` (small_world.lean) |
| 9 | Characteristic path length L | `compute_path_length_stats` (small_world.c) | ? |
| 10 | Small-world coefficient ? | `small_world_sigma` (small_world.c) | `SmallWorldSigma` (small_world.lean) |

## L2: Core Concepts

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Small-world phenomenon | `small_world_analyze` (small_world.c) |
| 2 | Six degrees of separation | Path length analysis via BFS |
| 3 | Network diameter | `network_diameter_bfs` (small_world.c) |
| 4 | Transitivity (triangle-based clustering) | `global_clustering_triangle_count` (network_metrics.c) |
| 5 | Degree distribution | `degree_dist_t`, `degree_dist_from_seq` (graph_core.c) |
| 6 | Network efficiency | `network_efficiency` (small_world.c) |
| 7 | Omega small-world measure | `small_world_omega` (small_world.c) |
| 8 | Degree assortativity | `degree_assortativity` (network_metrics.c) |
| 9 | Centrality (betweenness, closeness, eigenvector, PageRank) | `betweenness_centrality`, `closeness_centrality`, `eigenvector_centrality`, `pagerank` |

## L3: Mathematical Structures

| # | Structure | Type Definition |
|---|-----------|----------------|
| 1 | Adjacency matrix A ? {0,1}^{n?n} | `adj_matrix_t` (graph_core.h) |
| 2 | Adjacency list (neighbor sets) | `adj_list_t` (graph_core.h) |
| 3 | Edge list | `edge_list_t` (graph_core.h) |
| 4 | Degree sequence | `degree_seq_t` (graph_core.h) |
| 5 | Degree distribution | `degree_dist_t` (graph_core.h) |
| 6 | Ring distance metric | `ringDist` (small_world.lean) |
| 7 | Walk/path inductive type | `Walk` (small_world.lean) |
| 8 | BFS/DFS traversal trees | `bfs_result_t`, `dfs_result_t` (graph_core.h) |

## L4: Fundamental Laws

| # | Theorem | Implementation |
|---|---------|---------------|
| 1 | Watts-Strogatz main result: C(p) ? C(0), L(p) ? L(0) for small p | `ws_phase_transition_scan` (ws_model.c) |
| 2 | Ring lattice clustering formula: C(0) = 3(k-2)/(4(k-1)) | `ring_lattice_theoretical_clustering` (small_world.c) |
| 3 | Ring lattice path length: L(0) ? n/(2k) | `ring_lattice_theoretical_path_length` (small_world.c) |
| 4 | Handshaking lemma: ? deg(v) = 2m | `handshaking_lemma` (small_world.lean) |
| 5 | Small-world ? > 1 criterion (Humphries & Gurney 2008) | `small_world_sigma` (small_world.c) |
| 6 | Small-world ? ? 0 criterion (Telesford et al. 2011) | `small_world_omega` (small_world.c) |
| 7 | Maximum edges bound: m ? n(n-1)/2 | `max_edges` (small_world.lean) |

## L5: Algorithms/Methods

| # | Algorithm | Complexity | File |
|---|-----------|-----------|------|
| 1 | Ring lattice construction | O(n?k) | ws_model.c |
| 2 | WS rewiring algorithm | O(n?k) | ws_model.c |
| 3 | Local clustering computation | O(k?) per node | network_metrics.c |
| 4 | Triangle counting (node-iterator) | O(m??k?) | network_metrics.c |
| 5 | BFS (shortest paths, unweighted) | O(n+m) | graph_core.c |
| 6 | DFS with discovery/finish times | O(n+m) | graph_core.c |
| 7 | Brandes betweenness centrality | O(n?m) | network_metrics.c |
| 8 | Closeness centrality (BFS-based) | O(n?(n+m)) | network_metrics.c |
| 9 | Eigenvector centrality (power iteration) | O(iter?n?) | network_metrics.c |
| 10 | PageRank (iterative) | O(iter?m) | network_metrics.c |
| 11 | All-pairs shortest paths (BFS-each) | O(n?(n+m)) | small_world.c |
| 12 | Gini coefficient | O(n log n) | graph_core.c |
| 13 | Girvan-Newman community detection | O(k?m?n) | network_metrics.c |
| 14 | Newman-Watts model generation | O(n?k) | ws_model.c |
| 15 | Jacobi eigenvalue algorithm | O(n?) | network_metrics.c |

## L6: Canonical Problems

| # | Problem | Example |
|---|---------|---------|
| 1 | Generate WS small-world network | example_ws_generation.c |
| 2 | Compute clustering spectrum across p | example_clustering.c |
| 3 | Full small-world network analysis | example_small_world_analysis.c |
| 4 | C(20,4) ring lattice degree verification | small_world.lean (`ringLattice_degree_C20_4`) |
| 5 | K_6 edge count verification | small_world.lean (`complete_6_edge_count`) |

## L7: Applications

| # | Application | Reference |
|---|-------------|-----------|
| 1 | Social network analysis (Facebook, Twitter) | Clustering + assortativity |
| 2 | Brain connectivity (C. elegans neural network) | Small-world metrics |
| 3 | Power grid topology | Resilience analysis |
| 4 | Disease spread modeling | Path length + components |
| 5 | Collaboration networks (scientific) | Rich-club + community detection |

## L8: Advanced Topics

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Newman-Watts model (edge addition, no removal) | `newman_watts_generate` (ws_model.c) |
| 2 | Girvan-Newman community detection | `girvan_newman_communities` (network_metrics.c) |
| 3 | Spectral graph properties (Laplacian gap) | `laplacian_spectral_gap`, `algebraic_connectivity` |
| 4 | Network resilience (random failure + targeted attack) | `random_failure_resilience`, `targeted_attack_resilience` |
| 5 | Rich-club phenomenon | `rich_club_coefficient`, `rich_club_normalized` |
| 6 | Modularity optimization | `compute_modularity` |
| 7 | Algebraic connectivity (Fiedler eigenvalue) | `algebraic_connectivity` |

## L9: Research Frontiers

| # | Topic | Status |
|---|-------|--------|
| 1 | Time-varying small-world networks | Documented |
| 2 | Multilayer small-world networks | Documented |
| 3 | Small-world in quantum networks | Documented |
| 4 | Machine learning on small-world graphs | Documented |
| 5 | Higher-order small-world (simplicial complexes) | Documented |
