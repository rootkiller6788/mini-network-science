# mini-spreading-epidemics-info

Epidemic Spreading & Information Cascades on Networks

## Module Status: COMPLETE ✅

- **L1**: Complete — Core definitions, compartment types, epidemic model enumeration
- **L2**: Complete — Epidemic parameters, reproduction number, force of infection
- **L3**: Complete — Network structures (DBMF, HMF, QMF, EBCM, MPA, Percolation)
- **L4**: Complete — Kermack-McKendrick theorem, network threshold, final size equation, branching process
- **L5**: Complete — RK4 ODE solvers (6 models), Gillespie algorithm, agent-based, tau-leaping, master equation
- **L6**: Complete — SIR/SEIR/SIS on networks, influenza/COVID-19/measles/Ebola scenarios
- **L7**: Complete (7 applications) — vaccination, quarantine, distancing, contact tracing, resource allocation, rumor spreading, optimal control
- **L8**: Partial (7/10) — information-disease coupling, optimal control, ICM/LTM, influence maximization, percolation, message-passing
- **L9**: Partial (documented, not implemented) — competing epidemics, digital twin, meta-population, behavioral feedback

**Score**: 16/18 (L1-L7 Complete × 2 = 14, L8-L9 Partial × 1 = 2)

## Core Definitions

| Term | Definition |
|------|-----------|
| R0 | Basic reproduction number: average secondary cases per infected in fully susceptible population |
| Reff | Effective reproduction number: R0 × S/N × (1 - interventions) |
| Herd immunity | Fraction immune needed for Reff < 1: p_c = 1 - 1/R0 |
| Force of infection | Rate at which susceptibles acquire infection: λ = βI/N |
| Generation time | Average interval between infection of infector and infectee |

## Core Theorems

| Theorem | Formula | Reference |
|---------|---------|-----------|
| Kermack-McKendrick | r_∞ = 1 - exp(-R0 × r_∞) | Kermack & McKendrick (1927) |
| Network threshold | λ_c = ⟨k⟩ / ⟨k²⟩ | Pastor-Satorras & Vespignani (2001) |
| Percolation threshold | T_c = ⟨k⟩ / ⟨k(k-1)⟩ | Newman (2002) |
| Herd immunity | p_c = 1 - 1/R0 | Anderson & May (1991) |
| Branching extinction | q = G(q) where G is offspring PGF | Bartlett (1949) |

## Core Algorithms

| Algorithm | Description | Complexity |
|-----------|-------------|------------|
| RK4 ODE | 4th-order Runge-Kutta for compartmental models | O(n_steps) |
| Gillespie | Exact stochastic simulation algorithm | O(n_events × n_steps) |
| Agent-based | Individual-level probabilistic simulation | O(N × t_max/dt) |
| Power iteration | Largest eigenvalue for QMF threshold | O(N² × n_iter) |
| Newton's method | Final size transcendental equation | O(n_iter) |
| Greedy IM | Influence maximization seed selection | O(k × N × n_sims) |

## Canonical Problems

1. SIR on homogeneous population — epidemic peak and final size prediction
2. SIS on scale-free networks — vanishing epidemic threshold
3. SEIR COVID-19-like scenario — latency effects on epidemic timing
4. Measles elimination — high R0 vaccination requirements
5. Rumor spreading — Daley-Kendall and Maki-Thompson models
6. Influence maximization — seed selection for viral marketing
7. Optimal control — Pontryagin-based intervention optimization
8. Information-disease coupling — awareness reducing transmission

## University Course Mapping

| University | Course | Topic |
|------------|--------|-------|
| MIT | IDS.131 Statistics | R0 estimation, stochastic models |
| Stanford | MS&E 337 | Network epidemic models |
| Berkeley | CS278 | Percolation, phase transitions |
| CMU | 15-855 | Algorithmic epidemiology |
| Princeton | COS 522 | Information cascades |
| Caltech | CS 151 | Statistical physics of epidemics |
| Cambridge | Part III | Mean-field approaches |
| Oxford | Advanced | Message-passing, percolation |
| ETH | 263-4650 | Network science applications |

## Build

```bash
make          # Build static library
make test     # Build and run tests
make examples # Build all examples
make demo     # Run all examples
make clean    # Clean build artifacts
```

## File Structure

```
mini-spreading-epidemics-info/
├── Makefile
├── README.md
├── include/
│   ├── seir_core.h              (86 lines)
│   ├── seir_network_models.h    (146 lines)
│   ├── seir_stochastic.h        (124 lines)
│   ├── seir_information.h       (143 lines)
│   └── seir_control.h           (76 lines)
├── src/
│   ├── seir_core.c              (852 lines)
│   ├── seir_network_models.c    (466 lines)
│   ├── seir_stochastic.c        (375 lines)
│   ├── seir_information.c       (373 lines)
│   ├── seir_control.c           (378 lines)
│   └── epidemics.lean           (187 lines)
├── tests/
│   └── test_epidemics.c         (104 lines)
├── examples/
│   ├── example1_sir_simulation.c
│   ├── example2_network_epidemic.c
│   └── example3_vaccination.c
├── docs/
│   ├── knowledge-graph.md
│   ├── coverage-report.md
│   ├── gap-report.md
│   ├── course-alignment.md
│   └── course-tree.md
├── demos/
└── benches/
```

**include/ + src/ (C only)**: 3019 lines ✅

## References

- Kermack & McKendrick (1927) - A contribution to the mathematical theory of epidemics
- Anderson & May (1991) - Infectious Diseases of Humans
- Pastor-Satorras & Vespignani (2001) - Epidemic spreading in scale-free networks
- Newman (2002) - Spread of epidemic disease on networks
- Barrat, Barthelemy & Vespignani (2008) - Dynamical Processes on Complex Networks
- Keeling & Rohani (2008) - Modeling Infectious Diseases in Humans and Animals
- Kiss, Miller & Simon (2017) - Mathematics of Epidemics on Networks
- Daley & Gani (1999) - Epidemic Modelling: An Introduction
- Hethcote (2000) - The Mathematics of Infectious Diseases (SIAM Review)
