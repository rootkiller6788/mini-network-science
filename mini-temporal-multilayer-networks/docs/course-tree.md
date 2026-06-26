# Course Tree — Temporal Multilayer Networks

## Prerequisite Dependency Tree

```
Graph Theory Fundamentals
  ├── Adjacency matrix, Laplacian
  ├── Degree, centrality
  └── Community detection (Newman-Girvan modularity)
      │
      ├──> mini-temporal-multilayer-networks (THIS MODULE)
      │     ├── L1: Core definitions (TemporalMultilayerNetwork, TMSnapshot)
      │     ├── L2: Time-respecting paths, burstiness, layer mixing
      │     ├── L3: Supra-adjacency, tensor representation, Laplacian
      │     ├── L4: Decoupling theorem, spectral bounds, modularity properties
      │     ├── L5: Temporal paths, PageRank, Louvain, diffusion, entropy
      │     ├── L6: Canonical problems (transport, epidemic, brain)
      │     ├── L7: Applications (transportation, epidemiology, neuroscience)
      │     ├── L8: Super-diffusion, Von Neumann entropy
      │     └── L9: Temporal prediction, higher-order interactions (documented)
      │
      ├──> Future: mini-network-controllability
      └──> Future: mini-hypergraph-networks
```

## Internal Module Dependencies

```
temporal_multilayer.h/.c  (core types, construction, edge ops)
  ├── temporal_path.h/.c       (path finding, motifs, burstiness)
  ├── multilayer_centrality.h/.c (degree, eigenvector, PageRank, betweenness, Katz)
  ├── multilayer_community.h/.c (modularity, Louvain, consensus, NMI)
  ├── multilayer_diffusion.h/.c (supra-Laplacian, Euler/RK4, spectral analysis)
  └── supra_adjacency.h/.c     (supra-adjacency build, tensor ops, VN entropy, reducibility)
```

## Knowledge Flow

1. **Start here**: `temporal_multilayer.h` — understand the core data structures
2. **Build**: `supra_adjacency.h` — learn the algebraic representation
3. **Analyze**: `multilayer_centrality.h` + `temporal_path.h` — compute and traverse
4. **Detect**: `multilayer_community.h` — find structure
5. **Simulate**: `multilayer_diffusion.h` — model dynamics
6. **Formalize**: `temporal_multilayer.lean` — verify theorems

## L9 Research Frontiers (Documented)

| Topic | Status | Key Papers |
|-------|--------|------------|
| Temporal network prediction (link prediction) | Documented | Liben-Nowell & Kleinberg (2007); Holme & Saramäki §4 |
| Higher-order interactions (simplicial complexes) | Documented | Battiston et al. (2020) Physics Reports |
| Hypergraph temporal networks | Documented | Benson et al. (2018) Science |
| Quantum complexity of network problems | Documented | Childs et al. (2017) |
| Meta-complexity of network inference | Documented | Newman (2018) "Network structure from rich but noisy data" |
