# Course Alignment — Temporal Multilayer Networks

## Nine-School Curriculum Mapping

### MIT — 6.268 Network Science
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Multiplex networks | Layer coupling, supra-adjacency | `supra_adjacency.h` |
| Temporal networks | Time-respecting paths, burstiness | `temporal_path.h` |
| Community detection | Multilayer modularity | `multilayer_community.h` |
| Network dynamics | Diffusion, epidemic threshold | `multilayer_diffusion.h` |

### Stanford — CS224W / CS 369
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Spectral clustering | Supra-Laplacian eigenvalues | `multilayer_diffusion.h` |
| Network centrality | Multilayer PageRank, betweenness | `multilayer_centrality.h` |
| Graph neural networks | (documented only) | L9 frontier |

### Berkeley — CS 294 Network Analysis
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Overlapping communities | Consensus community detection | `multilayer_community.h` |
| Dynamic networks | Temporal motif counting | `temporal_path.h` |

### CMU — 15-855 Graduate Complexity
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Algorithmic complexity | Temporal path algorithms | `temporal_path.h` |
| Approximation hardness | Community detection NP-hardness context | `docs/gap-report.md` |

### Princeton — COS 522 / COS 551
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Information theory | Von Neumann entropy | `supra_adjacency.h` |
| Spectral methods | Eigendecomposition, QR algorithm | `supra_adjacency.c` |

### Caltech — CS 151 / CS 154
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Dynamic systems on networks | Continuous-time diffusion (RK4) | `multilayer_diffusion.h` |
| Super-diffusion | Phase transition detection | `md_super_diffusion_threshold()` |

### Cambridge — Part II Network Theory
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Multiplex networks | Kivelä et al. formalism | `temporal_multilayer.h` |
| Temporal motifs | Triad count, 2-edge patterns | `temporal_path.h` |
| Epidemic processes | SIS threshold on multilayer | `multilayer_diffusion.h` |

### Oxford — Complex Networks
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Multilayer formulation | De Domenico et al. tensorial framework | `supra_adjacency.h` |
| Structural reducibility | JSD-based layer merging | `supra_adjacency.h` |
| Versatility | PageRank variance across layers | `multilayer_centrality.h` |

### ETH — 263-5000 Network Science
| Chapter | Topic | Covered In |
|---------|-------|------------|
| Multilayer random walks | Random walk Laplacian, PageRank | `supra_adjacency.h`, `multilayer_centrality.h` |
| Diffusion on multiplex | Continuous/discrete time | `multilayer_diffusion.h` |
| Temporal networks | Path algorithms, latency | `temporal_path.h` |

## Key References Mapped

| Reference | Journal | Year | Implementation |
|-----------|---------|------|----------------|
| Kivelä et al. | J. Complex Networks | 2014 | Core definitions |
| De Domenico et al. | PRX 3, 041022 | 2013 | Tensorial framework |
| De Domenico et al. | Nat. Comm. 6, 6868 | 2015 | Multilayer PageRank |
| Mucha et al. | Science 328, 876 | 2010 | Multislice modularity |
| Gómez et al. | PRL 110, 028701 | 2013 | Super-diffusion |
| Holme & Saramäki | Physics Reports 519 | 2012 | Temporal networks |
| Domenico & Biamonte | PRX 6, 041062 | 2016 | VN entropy |
| De Domenico et al. | Nat. Comm. 6, 6864 | 2015 | Structural reducibility |
