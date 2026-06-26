# Knowledge Graph — Temporal Multilayer Networks

## L1: Definitions (Complete ✅)

| # | Definition | File | Line |
|---|-----------|------|------|
| 1 | Temporal Multilayer Network | `temporal_multilayer.h:15-20` | core struct |
| 2 | Multilayer Snapshot | `temporal_multilayer.h:38-45` | `TMSnapshot` |
| 3 | Layer Adjacency | `temporal_multilayer.h:25-30` | `TMLayerAdjacency` |
| 4 | Temporal Node | `temporal_multilayer.h:54-58` | `TemporalNode` |
| 5 | Temporal Path | `temporal_multilayer.h:62-67` | `TemporalPath` |
| 6 | Inter-layer Coupling | `temporal_multilayer.h:39-42` | diagonal/categorical |
| 7 | Node-aligned Multiplex | `temporal_multilayer.h:20-22` | same N in all layers |
| 8 | Time-Respecting Path | `temporal_path.h:15-20` | non-decreasing time |
| 9 | Supra-Adjacency Matrix | `supra_adjacency.h:15-24` | block matrix |
| 10 | Community Assignment | `multilayer_community.h:31-38` | `MultilayerCommunity` |
| 11 | Multilayer Modularity | `multilayer_community.h:59-72` | Mucha et al. 2010 |
| 12 | Temporal Betweenness | `multilayer_centrality.h:86-90` | Tang et al. |
| 13 | Epidemic Threshold | `multilayer_diffusion.h:142-151` | λ_c = 1/ρ |

## L2: Core Concepts (Complete ✅)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Time-respecting reachability | `tp_is_reachable()` |
| 2 | Burstiness in temporal edges | `tp_edge_burstiness()` |
| 3 | Layer mixing time | `md_layer_mixing_time()` |
| 4 | Super-diffusion regime | `md_super_diffusion_threshold()` |
| 5 | Layer correlation / multiplexity | `sa_layer_degree_correlation()` |
| 6 | Versatility (multi-role nodes) | `mc_versatility()` |
| 7 | Temporal path objectives (4 types) | `TemporalPathObjective` enum |
| 8 | Edge persistence across time | `tmn_edge_persistence()` |
| 9 | Layer importance | `mc_layer_importance()` |
| 10 | Structural reducibility | `sa_reducibility_matrix()` |

## L3: Mathematical Structures (Complete ✅)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | 4D Adjacency Tensor mapping | `tmn_tensor_index_5d()` |
| 2 | Supra-node index mapping | `tmn_supra_node()` / `tmn_from_supra_node()` |
| 3 | Supra-adjacency construction | `sa_build_supra_adjacency()` |
| 4 | Supra-Laplacian construction | `md_build_supra_laplacian()` |
| 5 | Tensor ↔ matrix conversion | `sa_supra_to_tensor()` |
| 6 | Tensor contraction (strength) | `sa_tensor_contract_2_1()` |
| 7 | Layer projection | `sa_layer_projection()` |
| 8 | Random walk Laplacian | `sa_random_walk_laplacian()` |
| 9 | Multilayer degree (vector) | `mc_intralayer_degree_vector()` |
| 10 | Supra-adjacency mat-vec | `sa_matvec()` |
| 11 | Matrix power S^k | `sa_power_iteration()` |
| 12 | Transition matrix (discrete diffusion) | `md_build_transition_matrix()` |
| 13 | EdgeWeight and Layer types (Lean) | `temporal_multilayer.lean` |

## L4: Fundamental Laws (Complete ✅)

| # | Theorem / Law | Verification |
|---|--------------|-------------|
| 1 | Decoupling theorem (zero coupling → independent layers) | Lean: `decoupling_theorem`, C: `tmn_validate` |
| 2 | Multislice modularity bound (Q ∈ [-1, 1]) | Lean: `modularity_bound` |
| 3 | Fiedler eigenvalue bound (Gómez et al. 2013) | Lean: `fiedler_eigenvalue_bound` |
| 4 | Supra-dimension permutation invariance | Lean: `supra_dimension_permutation_invariance` |
| 5 | Temporal path transitivity | Lean: `temporal_path_transitivity` (induction proof) |
| 6 | PageRank uniqueness (Banach fixed-point) | Lean: `pagerank_uniqueness` |
| 7 | Epidemic threshold bounds (multilayer vs single-layer) | Lean: `epidemic_threshold_bounds` |
| 8 | Von Neumann entropy zero condition | Lean: `von_neumann_entropy_zero_iff` |
| 9 | JSD metric properties | Lean: `jsd_metric_properties` |
| 10 | Modularity label invariance | Lean: `modularity_label_invariance` |
| 11 | Interlayer degree formula (2p(L-1)) | Lean: `interlayer_degree_formula` |

## L5: Algorithms / Methods (Complete ✅)

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Earliest Arrival Time (EAT) | `tp_earliest_arrival()` |
| 2 | Shortest Hop Temporal Path (BFS) | `tp_shortest_hops()` |
| 3 | Minimum-Weight Temporal Path (Dijkstra) | `tp_min_weight()` |
| 4 | Fastest Path | `tp_fastest()` |
| 5 | Temporal betweenness (Brandes) | `mc_temporal_betweenness()` |
| 6 | Multilayer PageRank (power iteration) | `mc_multilayer_pagerank()` |
| 7 | Multilayer eigenvector centrality | `mc_eigenvector_centrality()` |
| 8 | Katz centrality (iterative) | `mc_katz_centrality()` |
| 9 | Generalized Louvain (multislice modularity) | `mc_louvain_multilayer()` |
| 10 | Consensus community detection | `mc_consensus_community()` |
| 11 | Euler diffusion integration | `md_diffuse_euler()` |
| 12 | RK4 diffusion integration | `md_diffuse_rk4()` |
| 13 | Von Neumann entropy (QR + stochastic trace) | `sa_von_neumann_entropy()` |
| 14 | Temporal motif counting (triangles, 2-edge) | `tp_count_temporal_triangles()` |
| 15 | Super-diffusion threshold (bisection) | `md_super_diffusion_threshold()` |
| 16 | Structural reducibility analysis | `sa_find_mergeable_layers()` |
| 17 | Temporal (piecewise) diffusion | `md_temporal_diffusion()` |

## L6: Canonical Problems (Complete ✅)

| # | Problem | Solved in |
|---|---------|-----------|
| 1 | Earliest arrival temporal path | `example_transportation_network.c` |
| 2 | Multimodal journey planning | `example_transportation_network.c` |
| 3 | Epidemic spread simulation | `example_epidemic_spreading.c` |
| 4 | Superspreader identification | `example_epidemic_spreading.c` |
| 5 | Brain connectome complexity | `example_brain_connectome.c` |
| 6 | Community detection (outbreak clusters) | `example_epidemic_spreading.c` |
| 7 | Functional network detection | `example_brain_connectome.c` |
| 8 | Shortest temporal path | tests/test_temporal_multilayer.c |

## L7: Applications (Complete ✅, 3 implementations)

| # | Application | Example File |
|---|-------------|-------------|
| 1 | Transportation networks (airlines, multimodal) | `example_transportation_network.c` |
| 2 | Epidemic modeling (contact networks, NHS) | `example_epidemic_spreading.c` |
| 3 | Brain connectome (neuroscience, NIH) | `example_brain_connectome.c` |

## L8: Advanced Topics (Partial ✅, 2/5)

| # | Topic | Status |
|---|-------|--------|
| 1 | Super-diffusion on multilayer | Complete — `md_super_diffusion_threshold()` |
| 2 | Von Neumann entropy of networks | Complete — `sa_von_neumann_entropy()` |
| 3 | Stochastic trace estimation | Partial — implemented in `sa_von_neumann_entropy()` for large N |
| 4 | Evolutionary game theory on multilayer | Not implemented |
| 5 | Time-varying Lyapunov analysis | Not implemented |

## L9: Research Frontiers (Partial ✅)

| # | Topic | Status |
|---|-------|--------|
| 1 | Temporal network prediction | Documented in `course-tree.md` |
| 2 | Higher-order interactions (hypergraphs) | Documented |
| 3 | Quantum complexity of network problems | Documented |
| 4 | Meta-complexity of network inference | Documented |
