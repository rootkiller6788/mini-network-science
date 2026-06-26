# mini-percolation-robustness-fragility

**Percolation Theory, Network Robustness, and Fragility**

## Module Status: COMPLETE ✅

| Level | Name | Status |
|-------|------|--------|
| L1 | Definitions | Complete (16 types) |
| L2 | Core Concepts | Complete (12 concepts) |
| L3 | Math Structures | Complete (12 structures) |
| L4 | Fundamental Laws | Complete (7 theorems) |
| L5 | Algorithms | Complete (15 algorithms) |
| L6 | Canonical Problems | Complete (8 problems) |
| L7 | Applications | Complete (6 applications) |
| L8 | Advanced Topics | Complete (6 topics) |
| L9 | Research Frontiers | Partial (documented) |

**Total Score: 17/18** | **include/ + src/ lines: 4103** ✅

---

## Overview

This module implements percolation theory on complex networks,
focusing on how network connectivity responds to random failures
and targeted attacks. The central question: how many nodes must
be removed before the network falls apart?

Key results:
- **Molloy-Reed criterion**: A giant component exists when kappa = <k^2>/<k> > 2
- **Scale-free robustness**: SF networks are robust to random failures but fragile to attacks
- **Percolation threshold**: p_c = 1/(kappa-1) for uncorrelated networks
- **Cascading failures**: Local overloads can trigger global network collapse

---

## Core Definitions (L1)

| Term | Definition |
|------|-----------|
| Percolation | Random occupation of nodes/edges leading to connectivity transition |
| Giant Component | A connected cluster that spans a finite fraction of the system |
| Percolation Threshold p_c | Critical occupation probability for giant component emergence |
| Molloy-Reed kappa | <k^2>/<k> -- branching factor determining percolation |
| Schneider R-index | Area under S(f) curve -- robustness measure in [0, 0.5] |
| Cascading Failure | Sequential overload propagation after initial failures |
| Explosive Percolation | First-order (discontinuous) transition via Achlioptas process |
| Finite-Size Scaling | How critical behavior depends on system size N |
| Order Parameter P_inf | Probability a random node belongs to the giant component |
| Susceptibility chi | Fluctuation measure diverging at the critical point |
| f_c | Critical fraction of nodes whose removal destroys the giant component |
| Fragility Index | Maximum dS/df -- measures transition sharpness |
| Natural Connectivity | Eigenvalue-based robustness measure (Wu et al. 2010) |
| Bootstrap Percolation | k-core based node removal process |
| Interdependent Networks | Mutually dependent systems with cascading failure |

---

## Core Theorems (L4)

### 1. Molloy-Reed Criterion (1995)
A giant component exists with high probability
if and only if kappa = <k^2>/<k> > 2.

### 2. Percolation Threshold Formula
p_c = 1 / (kappa - 1) = <k> / (<k^2> - <k>)

For scale-free: p_c -> 0 as N -> inf when gamma <= 3.

### 3. Generating Function Fixed-Point Equation
G0(x) = sum_k P(k) x^k
G1(x) = G0'(x) / G0'(1)
Giant component: u = 1 - p + p*G1(u)
S = 1 - G0(u)

### 4. Critical Exponents (Mean-Field Universality)
beta = 1  (order parameter: S ~ |p - p_c|^beta)
gamma = 1 (susceptibility: chi ~ |p - p_c|^{-gamma})
tau = 5/2 (cluster size distribution: n_s ~ s^{-tau})
nu = 1/2 (correlation length)
d_f = 4  (fractal dimension at criticality)

### 5. Robust-yet-Fragile Property (Albert et al. 2000)
Scale-free networks with gamma <= 3:
  f_c(random failure) -> 1 (extremely robust)
  f_c(targeted attack) -> 0 (extremely fragile)

### 6. Motter-Lai Overload Condition
L_i(0) = C_B(i)  (initial load = betweenness)
C_i = (1 + alpha) * L_i(0)  (capacity)
Node i fails if: L_i(t) > C_i

### 7. Binder Cumulant Crossing
U4 = 1 - <S^4> / (3 * <S^2>^2)
Curves for different N cross at p_c (universal).

---

## Core Algorithms (L5)

| Algorithm | Complexity | Purpose |
|-----------|-----------|---------|
| Hoshen-Kopelman | O(N + E*alpha(N)) | Cluster labeling |
| Newman-Ziff | O(N + E*alpha(N)) | Fast percolation curve |
| Brandes Betweenness | O(N*E) | Node centrality for attack ranking |
| Union-Find + Compression | O(alpha(N)) amortized | Efficient cluster merging |
| Generating Function (Horner) | O(max_degree) | G0(x), G1(x) evaluation |
| Fixed-Point Iteration | O(iter * max_degree) | Solve u = 1-p + p*G1(u) |
| Monte Carlo Ensemble | O(trials * (N+E)) | Error estimation |
| Explosive Percolation | O(E * alpha(N)) | Achlioptas process |
| Finite-Size Scaling | O(n_sizes * n_steps * (N+E)) | Critical exponent extraction |
| Motter-Lai Cascade | O(steps * N * E) | Overload propagation |

---

## Canonical Problems (L6)

1. ER graph percolation threshold: p_c = 1/<k>
2. Scale-free vs ER robustness comparison (Albert et al. 2000)
3. Targeted attack cascade on infrastructure-like networks
4. Explosive percolation discontinuous transition
5. Watts threshold cascade: global cascades from local seeds
6. Interdependent network first-order collapse
7. k-core percolation via bootstrap process
8. Random regular graph percolation

---

## Applications (L7)

| Application | Model | Real-World Context |
|-------------|-------|-------------------|
| Power grid resilience | Motter-Lai overload | 2003 Northeast blackout, Ukraine 2015 |
| Internet robustness | Cohen et al. (2000) | AS-level Internet topology |
| Infrastructure aging | Weibull reliability | Aging bridges, pipes, transformers |
| Social contagion | Watts threshold | Viral information / behavior spread |
| Cyber-physical systems | Buldyrev et al. (2010) | Smart grid, SCADA interdependence |
| Epidemic thresholds | Percolation-immunity | SIR model mapping to bond percolation |

---

## Advanced Topics (L8)

- Explosive percolation with product/sum rule
- Interdependent network cascading failure
- Natural connectivity via spectral analysis
- Degree-degree correlations (assortativity)
- Finite-size scaling and Binder cumulant analysis
- Age-dependent Weibull failure modeling

---

## Nine-School Course Mapping

| School | Course | Key Contribution |
|--------|--------|-----------------|
| MIT | 6.268 Network Science | Generating functions, configuration model |
| Stanford | MS&E 337 | Network robustness, cascading behavior |
| Cambridge | Part II Stat. Physics | Percolation theory, critical phenomena |
| Oxford | Complex Systems | Network fragility, phase transitions |
| Bar-Ilan/CEU | Complex Networks (Barabasi) | Scale-free robustness |
| Cornell | CS 6850 (Kleinberg) | Cascading behavior, network effects |
| Boston Univ. | Complex Networks (Cohen/Havlin) | Internet resilience |
| Indiana Univ. | I618 Network Science | Community structure, k-cores |
| ETH Zurich | 263-4650 Complex Networks | Statistical physics of networks |

---

## Building and Testing

```bash
make          # Build test binary and examples
make test     # Build and run all tests (15 tests)
make examples # Build and run all examples (3 examples)
make clean    # Remove build artifacts
```

---

## File Structure

```
mini-percolation-robustness-fragility/
  Makefile
  README.md
  include/
    percolation_core.h         (L1+L3: types and structures)
    network_model.h            (L3: graph models API)
    percolation_algorithms.h   (L5: simulation algorithms)
    robustness_metrics.h       (L2+L5: robustness measures)
    failure_models.h           (L2+L5: cascade models)
    phase_transition.h         (L4+L5: critical phenomena)
    generating_functions.h     (L3+L4: Newman formalism)
  src/
    network_model.c            (635 lines: graph generation)
    percolation_sim.c          (535 lines: core simulation)
    robustness.c               (473 lines: robustness analysis)
    phase_transition.c         (491 lines: critical phenomena)
    failure_models.c           (451 lines: cascade models)
    generating_functions.c     (361 lines: GF formalism)
  tests/
    test_percolation.c         (15 tests, comprehensive)
  examples/
    example_er_percolation.c   (ER percolation transition)
    example_sf_robustness.c     (SF vs ER robustness)
    example_targeted_attack.c   (Cascading failure demo)
  docs/
    knowledge-graph.md
    coverage-report.md
    gap-report.md
    course-alignment.md
    course-tree.md
```

---

## References

1. Stauffer & Aharony (1994) *Introduction to Percolation Theory*
2. Newman (2010) *Networks: An Introduction*, Ch. 16
3. Molloy & Reed (1995) *A Critical Point for Random Graphs*, RSA 6, 161-179
4. Albert, Jeong & Barabasi (2000) *Error and Attack Tolerance of Complex Networks*, Nature 406, 378-382
5. Cohen et al. (2000) *Resilience of the Internet to Random Breakdowns*, PRL 85, 4626-4628
6. Callaway et al. (2000) *Network Robustness and Fragility*, PRL 85, 5468-5471
7. Newman, Strogatz, Watts (2001) *Random Graphs with Arbitrary Degree Distributions*, PRE 64, 026118
8. Motter & Lai (2002) *Cascade-based Attacks on Complex Networks*, PRE 66, 065102
9. Watts (2002) *A Simple Model of Global Cascades on Random Networks*, PNAS 99, 5766-5771
10. Buldyrev et al. (2010) *Catastrophic Cascade of Failures in Interdependent Networks*, Nature 464, 1025-1028
11. Schneider et al. (2011) *Mitigation of Malicious Attacks on Networks*, PNAS 108, 3838-3841
12. Achlioptas, D'Souza & Spencer (2009) *Explosive Percolation in Random Networks*, Science 323, 1453-1455
