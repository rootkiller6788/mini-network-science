# Course Tree — Network Controllability (Liu)

## Prerequisites

```
Linear Algebra → Matrix Theory → LTI Systems → Kalman Controllability
                                                    ↓
Graph Theory   → Bipartite Graphs → Maximum Matching → Structural Controllability
                                                    ↓
Network Science → Complex Networks → Driver Nodes → Control Centrality
```

## Dependency Graph

```
mini-network-controllability-liu
├── Linear Algebra (matrix ops, eigenvalues, rank)
│   └── nlc_matrix.c
├── Graph Theory (digraphs, BFS/DFS, SCC)
│   └── nlc_graph.c
├── Matching Theory (bipartite, Hopcroft-Karp, Konig)
│   └── nlc_matching.c
├── Control Theory (Kalman, PBH, Gramian)
│   └── nlc_controllability.c
├── Structural Controllability (Lin, Liu minimum input)
│   └── nlc_structural.c
├── Driver Node Theory (N_D, alternative sets)
│   └── nlc_driver.c
├── Centrality Theory (control centrality ranking)
│   └── nlc_centrality.c
├── Energy Theory (Gramian condition, control energy)
│   └── nlc_energy.c
└── Applications (gene, neural, power, social, food web)
    └── nlc_applications.c
```

## Downstream Modules

This module is a prerequisite for:
- mini-temporal-multilayer-networks (L9 temporal controllability)
- mini-percolation-robustness-fragility (robustness of driver sets)
- mini-optimal-control (control energy optimization)
