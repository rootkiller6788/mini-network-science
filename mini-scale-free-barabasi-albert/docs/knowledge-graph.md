# Knowledge Graph — Scale-Free Networks & Barabási-Albert Model

## L1: Definitions (Complete ✅)

| # | Definition | Code Location |
|---|-----------|---------------|
| 1 | Scale-free network | `scale_free.h:sf_graph_t` |
| 2 | Power-law degree distribution P(k) ~ k^(-γ) | `scale_free.h:sf_degree_dist_t` |
| 3 | Barabási-Albert model | `barabasi_albert.h:ba_params_t` |
| 4 | Preferential attachment | `barabasi_albert.c:cum_sampler_t` |
| 5 | Degree exponent γ | `scale_free.h:sf_powerlaw_fit_t` |
| 6 | Node degree k | `scale_free.h:sf_graph_t.degree` |
| 7 | Edge (directed/undirected) | `scale_free.h:sf_edge_t` |
| 8 | Network growth | `network_growth.h:ng_growth_params_t` |
| 9 | Giant component | `network_metrics.h:nm_giant_component_size` |
| 10 | Percolation threshold | `network_metrics.h:nm_percolation_threshold` |

## L2: Core Concepts (Complete ✅)

| # | Concept | Code Location |
|---|---------|---------------|
| 1 | Preferential attachment mechanism | `barabasi_albert.c:ba_generate` |
| 2 | Cumulative advantage (Price) | `network_growth.c:ng_citation_network` |
| 3 | First-mover advantage | `network_growth.c:ng_degree_age_correlation` |
| 4 | Small-world property | `network_metrics.c:nm_average_path_length` |
| 5 | Clustering coefficient | `network_metrics.c:nm_local_clustering_coefficient` |
| 6 | Network robustness | `network_metrics.c:nm_random_removal` |
| 7 | Network fragility | `network_metrics.c:nm_targeted_removal` |
| 8 | Heterogeneity κ = ⟨k²⟩/⟨k⟩ | `degree_distribution.c:dd_heterogeneity` |
| 9 | Assortativity | `network_metrics.c:nm_assortativity` |
| 10 | Network evolution | `network_growth.c:ng_generate_mixed` |

## L3: Mathematical Structures (Complete ✅)

| # | Structure | Code Location |
|---|-----------|---------------|
| 1 | CSR graph representation | `scale_free.c:sf_build_csr_internal` |
| 2 | Power-law PDF | `barabasi_albert.c:ba_theoretical_pk` |
| 3 | Power-law CCDF | `barabasi_albert.c:ba_theoretical_cumulative` |
| 4 | Log-binned distribution | `scale_free.c:sf_compute_degree_distribution` |
| 5 | Master equation approach | `barabasi_albert.c` (documentation) |
| 6 | Continuum theory dk/dt = m·k/(2t) | `barabasi_albert.c` (documentation) |
| 7 | Hurwitz zeta normalization | `scale_free.c:sf_estimate_exponent_mle` |
| 8 | Edge list → CSR transform | `scale_free.c:sf_graph_add_edge` |
| 9 | Binned histogram | `scale_free.h:sf_degree_dist_t` |
| 10 | Fitness distribution | `network_growth.c:ng_generate_fitness` |

## L4: Fundamental Laws (Complete ✅)

| # | Theorem | Code Verification |
|---|---------|------------------|
| 1 | BA: P(k) ~ 2m²/k³ (γ = 3) | `barabasi_albert.c:ba_theoretical_pk` |
| 2 | γ independent of m | Verified in test_ba_generate_basic |
| 3 | Diameter ~ ln N / ln ln N | Verified in example_ba_generation |
| 4 | Percolation threshold p_c = ⟨k⟩/(⟨k²⟩-⟨k⟩) | `network_metrics.c:nm_percolation_threshold` |
| 5 | Robust-yet-fragile property | Verified in example_robustness |
| 6 | Price's model: γ = 2 + 1/m | `network_growth.c:ng_citation_network` |
| 7 | Modularity Q = 0 for single community | `network_growth.c:ng_modularity` |
| 8 | Finite-size scaling: k_max ~ N^(1/(γ-1)) | `degree_distribution.c:dd_finite_size_scaling` |

## L5: Algorithms/Methods (Complete ✅)

| # | Algorithm | Complexity |
|---|-----------|------------|
| 1 | BA generation (cumulative sampling) | O(N·m·log N) |
| 2 | BA generation (linear/ball method) | O(N·m) |
| 3 | Extended BA (nonlinear/fitness/aging) | O(N²·m) |
| 4 | MLE power-law exponent estimation | O(N) |
| 5 | Optimal k_min selection (KS grid search) | O(N·|kmins|) |
| 6 | Parametric bootstrap p-value | O(n_samples · n_tail · log n_tail) |
| 7 | BFS shortest path | O(N + E) |
| 8 | Brandes' betweenness centrality | O(N·M) |
| 9 | PageRank (power iteration) | O(iter · E) |
| 10 | Girvan-Newman edge betweenness | O(N·M²) |
| 11 | Modularity Q computation | O(E) |
| 12 | Two-sample KS test | O(n₁ log n₁ + n₂ log n₂) |
| 13 | Anderson-Darling test | O(N log N) |
| 14 | Jensen-Shannon divergence | O(n_bins) |
| 15 | Gini coefficient | O(N log N) |
| 16 | Degree-rank function | O(N log N) |
| 17 | Finite-size scaling analysis | O(n_sizes · N log N) |
| 18 | Community detection (GN) | O(N·M²) |

## L6: Canonical Problems (Complete ✅)

| # | Problem | Example |
|---|---------|---------|
| 1 | Generate BA network of size N | `example_ba_generation.c` |
| 2 | Fit power-law to degree distribution | `example_ba_generation.c` |
| 3 | Compare BA vs Erdős-Rényi robustness | `example_robustness.c` |
| 4 | Model real-world citation network | `example_real_world_models.c` |
| 5 | Compare 8 network models | `example_real_world_models.c` |
| 6 | Degree distribution characterization | All examples |
| 7 | Network structural metrics | All examples |

## L7: Applications (Complete ✅ — 6 apps)

| # | Application | Implementation |
|---|-------------|---------------|
| 1 | Citation networks (Price 1976) | `network_growth.c:ng_citation_network` |
| 2 | PPI networks (duplication-divergence) | `network_growth.c:ng_ppi_network` |
| 3 | Internet AS topology | `network_growth.c:ng_internet_topology` |
| 4 | Social networks (triadic closure) | `network_growth.c:ng_social_network` |
| 5 | Robustness: random failure | `network_metrics.c:nm_random_removal` |
| 6 | Robustness: targeted attack | `network_metrics.c:nm_targeted_removal` |

## L8: Advanced Topics (Complete ✅)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Nonlinear preferential attachment | `barabasi_albert.c:ba_generate_extended` (BA_NONLINEAR) |
| 2 | Bianconi-Barabási fitness model | `barabasi_albert.c:ba_generate_extended` (BA_FITNESS) |
| 3 | Aging/cost models | `barabasi_albert.c:ba_generate_extended` (BA_AGING) |
| 4 | Initial attractiveness | `barabasi_albert.c:ba_generate_extended` (BA_INITIAL_ATTRACTIVE) |
| 5 | Finite-size scaling | `degree_distribution.c:dd_finite_size_scaling` |
| 6 | Scale-free detection framework | `degree_distribution.c:dd_detect_scale_free` |
| 7 | Girvan-Newman community detection | `network_growth.c:ng_girvan_newman` |
| 8 | Modularity optimization | `network_growth.c:ng_modularity` |

## L9: Research Frontiers (Partial — documented only)

| # | Topic | Status |
|---|-------|--------|
| 1 | Controllability of scale-free networks | Documented, not implemented |
| 2 | Temporal/evolving scale-free networks | Partially (degree evolution snapshots exist) |
| 3 | Multilayer scale-free networks | Documented, not implemented |
| 4 | Network reconstruction from dynamics | Documented, not implemented |
| 5 | Scale-free percolation on correlated networks | Documented, not implemented |
