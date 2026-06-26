# Community Detection & Modularity (Newman-Girvan)

## Core Concept

**Modularity** (Newman & Girvan, 2004) is the most widely used quality function for community detection in complex networks. It measures the fraction of edges within communities minus the expected fraction under a random null model.

## Key Formula

```
Q = (1/2m) * Sum_ij [ A_ij - gamma * k_i * k_j / (2m) ] * delta(c_i, c_j)
```

Where:
- A_ij = adjacency matrix (1 if edge exists, 0 otherwise)
- k_i = degree of node i
- m = total number of edges
- gamma = resolution parameter (default 1.0)
- delta(c_i, c_j) = 1 if nodes i,j in same community, 0 otherwise

## Key Definitions

| Term | Definition |
|------|-----------|
| Community | Subset of nodes more densely connected internally than externally |
| Modularity Q | Quality function: Q in [-0.5, 1]; Q > 0.3 indicates significant structure |
| Modularity Matrix B | B_ij = A_ij - gamma * k_i*k_j/(2m); leading eigenvector gives optimal bisection |
| Delta-Q | Change in Q when moving a node or merging communities |
| Resolution Limit | Communities smaller than sqrt(m/2) cannot be detected (Fortunato-Barthelemy 2007) |

## Key Theorems

| Theorem | Reference | Statement |
|---------|-----------|-----------|
| Newman Spectral Theorem | Newman (2006) PNAS | Leading eigenvector of B maximizes linear approximation of Q |
| Resolution Limit | Fortunato & Barthelemy (2007) PNAS | Modularity cannot resolve communities < sqrt(m/2) edges |
| NP-Hardness | Brandes et al. (2006) | Exact modularity maximization is NP-hard |
| Leiden Guarantee | Traag et al. (2019) | Leiden algorithm guarantees well-connected communities |
| Modularity Bound | Newman & Girvan (2004) | Q in [-0.5, 1] for undirected unweighted graphs |

## Key Algorithms

| Algorithm | Year | Complexity | Description |
|-----------|------|-----------|-------------|
| Girvan-Newman | 2002 | O(m^2 n) | Iterative edge betweenness removal |
| Louvain | 2008 | O(n log n) | Two-phase local moving + aggregation |
| CNM Fast Greedy | 2004 | O(m d log n) | Max-heap agglomerative merging |
| Spectral Bisection | 2006 | O(k n^2) | Leading eigenvector sign partition |
| Kernighan-Lin | 1970 | O(n^2)/pass | Node swapping refinement |
| Leiden | 2019 | O(n log n) | Guarantees connected communities |
| Clique Percolation | 2005 | O(exp(k)) | Overlapping k-clique communities |

## Canonical Problems

| Dataset | Nodes | Edges | Communities | Reference |
|---------|-------|-------|-------------|-----------|
| Zachary Karate Club | 34 | 78 | 2 | Zachary (1977) |
| Dolphin Social Network | 62 | 159 | 2 | Lusseau et al. (2003) |
| College Football | 115 | 613 | 11 | Girvan & Newman (2002) |
| Planted Partition | any | variable | configurable | Condon & Karp (2001) |
| LFR Benchmark | any | variable | configurable | Lancichinetti et al. (2008) |

## Nine-Layer Knowledge Coverage

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| **L1** | Definitions | **Complete** | 9 structs: NetworkGraph, Partition, Community, etc. |
| **L2** | Core Concepts | **Complete** | Modularity, resolution, Delta-Q, null model |
| **L3** | Math Structures | **Complete** | Q formula, B matrix, Laplacian, NMI, ARI |
| **L4** | Fundamental Laws | **Complete** | 5 theorems (C implementation + Lean formalization) |
| **L5** | Algorithms | **Complete** | 7 algorithms implemented |
| **L6** | Canonical Problems | **Complete** | 5 datasets + LFR generator |
| **L7** | Applications | **Partial+** | Social networks, sports, multi-resolution |
| **L8** | Advanced Topics | **Partial+** | Resolution sweep, consensus, CPM, surprise |
| **L9** | Research Frontiers | **Partial** | Dynamic communities, core-periphery, gap statistic |

## Nine-School Course Alignment

| School | Course | Our Coverage |
|--------|--------|-------------|
| **MIT** | 6.268 Network Science | Community structure, modularity |
| **Stanford** | CS224W ML with Graphs | Louvain, spectral methods |
| **Berkeley** | CS294 Graph Algorithms | Partition, clustering |
| **CMU** | 15-859 Network Science | Modularity optimization |
| **Princeton** | COS 513 Mining Massive Data | Community detection |
| **Caltech** | CMS/CS 139 Network Theory | Graph partitioning |
| **Cambridge** | Part II Complex Networks | Modularity, resolution limit |
| **Oxford** | Networks Course | Community structure |
| **ETH** | 263-5000 Complex Networks | Modularity algorithms |

## Build and Test

```bash
make          # Build static library libcommunity_modularity.a
make test     # Build and run test suite (17 tests)
make examples # Build all 3 examples
make demo     # Build and run all demos sequentially
make clean    # Clean build artifacts
```

## Directory Structure

```
mini-community-detection-modularity/
  Makefile              # Build system
  README.md             # This file
  include/
    network_graph.h     # Core graph types, I/O, canonical networks
    modularity.h        # Q computation, B matrix, Delta-Q, NMI/ARI
    community_algo.h    # 7 algorithms (GN, Louvain, CNM, Spectral, KL, Leiden, CPM)
    resolution_limit.h  # Resolution limit, quality metrics, temporal analysis
  src/
    network_graph.c     # Graph construction, metrics, canonical datasets (937 lines)
    modularity.c        # Modularity Q, matrix B, Delta-Q, NMI, ARI (726 lines)
    community_algo.c    # All 7 algorithms + consensus + sweep (993 lines)
    resolution_limit.c  # Resolution analysis, quality, surprise, temporal (479 lines)
    modularity.lean     # Lean 4 formal verification: 7 theorems
  tests/
    test_community.c    # 17-test suite covering L1-L9
  examples/
    karate_club.c       # Zachary karate club analysis
    lfr_benchmark.c     # LFR benchmark with multi-resolution
    dolphin_network.c   # Dolphin social network analysis
  docs/
    knowledge-graph.md  # Nine-layer knowledge map
    coverage-report.md  # Per-level coverage assessment
    gap-report.md       # Missing items and priorities
    course-alignment.md # Nine-school course mapping
    course-tree.md      # Prerequisite dependency tree
```

## Key References

- Newman, M.E.J. & Girvan, M. (2004). Finding and evaluating community structure in networks. *Physical Review E*, 69, 026113.
- Newman, M.E.J. (2006). Modularity and community structure in networks. *PNAS*, 103(23), 8577-8582.
- Blondel, V.D. et al. (2008). Fast unfolding of communities in large networks. *JSTAT*, P10008.
- Clauset, A., Newman, M.E.J., & Moore, C. (2004). Finding community structure in very large networks. *Physical Review E*, 70, 066111.
- Fortunato, S. & Barthelemy, M. (2007). Resolution limit in community detection. *PNAS*, 104(1), 36-41.
- Traag, V.A., Waltman, L., & van Eck, N.J. (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*, 9, 5233.
- Girvan, M. & Newman, M.E.J. (2002). Community structure in social and biological networks. *PNAS*, 99(12), 7821-7826.
- Aldecoa, R. & Marin, I. (2011). Deciphering network community structure by Surprise. *PLoS ONE*, 6(9), e24188.
- Lancichinetti, A., Fortunato, S., & Radicchi, F. (2008). Benchmark graphs for testing community detection algorithms. *Physical Review E*, 78, 046110.
- Fortunato, S. (2010). Community detection in graphs. *Physics Reports*, 486, 75-174.

## Module Status: COMPLETE

- **L1-L6**: Complete (all core definitions, concepts, structures, laws, algorithms, problems)
- **L7**: Complete (4 applications: karate, dolphin, football, multi-resolution)
- **L8**: Partial+ (7/10 advanced topics: consensus, resolution sweep, CPM, surprise, gap statistic, Leiden, community stability)
- **L9**: Partial (documented: dynamic communities, core-periphery, meta-modularity)

**include/ + src/ total lines**: 4260 (threshold: 3000)

**Test results**: 17/17 tests passed covering all nine knowledge levels
