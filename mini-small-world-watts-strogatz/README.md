# mini-small-world-watts-strogatz

**Watts-Strogatz Small-World Network Model - Complete Implementation**

Implements the canonical Watts-Strogatz (1998) model for generating
networks that interpolate between regular ring lattices and random
graphs, exhibiting the small-world property: high clustering
coefficient and low average path length.

## Module Status: COMPLETE

- L1-L6: Complete
- L7: Complete (5 application domains)
- L8: Complete (7 advanced topics implemented)
- L9: Partial (5 frontiers documented)

Line Count: include/ + src/ = 3,459 lines (>=3,000)

## Quick Start

```
make          # Build library
make test     # Build and run 17 unit tests
make examples # Build example programs
make clean    # Remove build artifacts
```

## Core Definitions (L1)

| Concept | C Type | Lean Definition |
|---------|--------|----------------|
| Undirected graph G=(V,E) | adj_matrix_t, adj_list_t | SimpleGraph n |
| Degree k_v | adj_matrix_degree | degree |
| Edge count m | adj_matrix_count_edges | edgeCount |
| Ring lattice C(n,k) | ring_lattice_create | ringLattice |
| WS model WS(n,k,p) | ws_generate | - |
| Local clustering C_v | local_clustering_coefficient_vertex | localClusteringCoeff |
| Global clustering C | global_clustering_ws_mean | globalClusteringCoeff |
| Path length L | compute_path_length_stats | - |
| Small-world sigma | small_world_sigma | SmallWorldSigma |

## Core Theorems (L4)

1. Watts-Strogatz Main Result (1998): For small p>0, C(p)~C(0) while L(p)<<L(0)
2. Ring Lattice Clustering: C(0) = 3(k-2) / 4(k-1)
3. Ring Lattice Path Length: L(0) ~ n / (2k) for large n
4. Handshaking Lemma: Sum deg(v) = 2|E|
5. Small-World Criterion: sigma = (C/C_rand)/(L/L_rand) > 1
6. Small-World Measure: omega = L_rand/L - C/C_latt ~ 0

## Nine-School Curriculum Mapping

| School | Coverage |
|--------|----------|
| MIT | Small-world models, network metrics |
| Stanford | WS model, community detection |
| Berkeley | Graph theory, centrality |
| CMU | Random graphs, phase transitions |
| Princeton | Small-world, network science |
| Caltech | Brain connectivity, C. elegans |
| Cambridge | Statistical mechanics of networks |
| Oxford | Spectral methods, resilience |
| ETH | Network dynamics, robustness |

## References

1. Watts & Strogatz, Nature 393, pp. 440-442 (1998)
2. Newman & Watts, Physics Letters A 263, pp. 341-346 (1999)
3. Humphries & Gurney, PLoS ONE 3(4): e0002051 (2008)
4. Newman, "Networks: An Introduction", Oxford (2010)
5. Brandes, J. Math. Sociology 25(2), pp. 163-177 (2001)
