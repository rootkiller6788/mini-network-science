# Mini Network Science

A collection of **from-scratch, zero-dependency C implementations** of network science theory and algorithms. Each module maps to MIT, Stanford, Cornell, and other top-tier university courses, bridging graph-theoretic foundations to epidemic modeling, controllability, and multilayer network analysis through runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|--------|--------|-------------|
| [mini-community-detection-modularity](mini-community-detection-modularity/) | Girvan-Newman, Louvain, CNM, spectral bisection, Leiden algorithm, modularity optimization, resolution limit | Cornell INFO 7470, Stanford CS224W |
| [mini-network-controllability-liu](mini-network-controllability-liu/) | Structural controllability, maximum matching (Hopcroft-Karp), driver nodes, Gramian controllability, control centrality, Kalman rank condition | MIT 6.241J, NEU PHYS 5116 |
| [mini-percolation-robustness-fragility](mini-percolation-robustness-fragility/) | Site/bond percolation, Molloy-Reed criterion, generating functions, Motter-Lai cascading failures, interdependent network fragility, finite-size scaling | Cornell INFO 7470, Bar-Ilan |
| [mini-random-graphs-erdos-renyi](mini-random-graphs-erdos-renyi/) | G(n,p) & G(n,M) models, threshold functions, phase transitions, giant component emergence, graph-theoretic metrics | Cambridge Part III, MIT 6.207 |
| [mini-scale-free-barabasi-albert](mini-scale-free-barabasi-albert/) | Preferential attachment, power-law degree distributions P(k)~k^{-3}, network growth, ultra-small world, degree exponent universality | NEU PHYS 5116, Cornell INFO 7470 |
| [mini-small-world-watts-strogatz](mini-small-world-watts-strogatz/) | Ring lattice rewiring, small-world coefficient σ, clustering coefficient, characteristic path length, small-worldness classification | MIT 6.207, Cornell INFO 7470 |
| [mini-spreading-epidemics-info](mini-spreading-epidemics-info/) | SIR/SIS/SEIR compartmental models, network-based DBMF/HMF epidemics, epidemic thresholds, R0 computation, Gillespie stochastic simulation, vaccination strategies, information cascades, influence maximization (ICM, Linear Threshold) | ETH 363-0541, Imperial College |
| [mini-temporal-multilayer-networks](mini-temporal-multilayer-networks/) | Multilayer networks, supra-adjacency matrix, 4D adjacency tensor, supra-Laplacian diffusion, super-diffusion regime, multiplex centrality, temporal snapshots | Bar-Ilan, NEU PHYS 5116 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes and paper references
- **Grounded in canonical literature** — code directly translates equations from Barabási, Newman, Watts-Strogatz, Pastor-Satorras & Vespignani, Kivelä et al., and other foundational papers

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-community-detection-modularity
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-network-science/
├── mini-community-detection-modularity/   # Community detection via modularity optimization
├── mini-network-controllability-liu/      # Structural controllability (Liu-Slotine-Barabasi 2011)
├── mini-percolation-robustness-fragility/ # Percolation theory and network robustness
├── mini-random-graphs-erdos-renyi/        # Erdős–Rényi random graph models
├── mini-scale-free-barabasi-albert/       # Scale-free networks and preferential attachment
├── mini-small-world-watts-strogatz/       # Small-world model and network metrics
├── mini-spreading-epidemics-info/         # Epidemics, information cascades, and control
└── mini-temporal-multilayer-networks/     # Temporal, multiplex, and multilayer networks
```

## License

MIT
