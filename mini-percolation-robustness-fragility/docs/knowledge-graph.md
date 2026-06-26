# Knowledge Graph - Percolation Robustness & Fragility

## L1: Definitions
16 core definitions implemented in percolation_core.h:
- percolation_type_t: PERC_SITE, PERC_BOND, PERC_EXPLOSIVE, PERC_BOOTSTRAP, PERC_INTERDEPENDENT
- node_state_t: NODE_OCCUPIED, NODE_VACANT, NODE_REMOVED
- edge_state_t: EDGE_PRESENT, EDGE_ABSENT, EDGE_FAILED
- phase_type_t: PHASE_SUBCRITICAL, PHASE_CRITICAL, PHASE_SUPERCRITICAL
- failure_strategy_t: 6 failure strategies
- robustness_metric_t: 6 robustness measures
- cluster_statistics_t: 9 fields for cluster analysis
- percolation_config_t: full simulation state
- scaling_parameters_t: 10 critical exponent fields
- degree_distribution_t: degree distribution with moments
- generating_function_t: G0(x), G1(x) formalism
- percolation_threshold_t: 5 methods for p_c estimation
- network_graph_t: adjacency list graph representation
- cascade_state_t: Motter-Lai overload state
- robustness_curve_t: S(f) curve with R-index

## L2: Core Concepts (Complete)
12 core concepts implemented:
- Phase transition (continuous and first-order)
- Finite-size scaling and universality
- Random failure robustness
- Targeted attack fragility
- Robust-yet-fragile property of scale-free networks
- Absence of epidemic threshold for SF networks (gamma<=3)
- Cascading overload (Motter-Lai 2002)
- Threshold cascades (Watts 2002)
- Interdependent network failure (Buldyrev 2010)
- Generating function formalism (Newman-Strogatz-Watts 2001)
- Natural connectivity (Wu et al. 2010)
- Age-dependent Weibull failure model

## L3: Mathematical Structures (Complete)
12 mathematical structures fully typed in headers

## L4: Fundamental Laws (Complete)
7 fundamental laws implemented and tested:
- Molloy-Reed Criterion: Giant component iff <k^2>/<k> > 2
- Percolation threshold: p_c = 1/(kappa-1)
- Generating function fixed-point: u = 1-p + p*G1(u), S = 1-G0(u)
- Mean-field critical exponents: beta=1, gamma=1, nu=1/2
- Binder cumulant crossing at p_c
- Scale-free robustness: f_c -> 1 for gamma <= 3
- Fractal dimension d_f = 4 at criticality (mean-field)

## L5: Algorithms/Methods (Complete)
15 algorithms implemented:
- Hoshen-Kopelman cluster labeling
- Newman-Ziff fast percolation
- BFS cluster identification
- Brandes betweenness centrality (O(NE))
- Union-Find with path compression
- Configuration model generation
- Barabasi-Albert preferential attachment
- Generating function via Horner method
- Fixed-point iteration for S(p)
- Monte Carlo ensemble averaging
- Explosive percolation (Achlioptas process)
- Finite-size scaling analysis
- Binder cumulant computation
- Power iteration for eigenvalues
- Motter-Lai cascade simulation

## L6: Canonical Problems (Complete)
8 canonical problems with examples/tests:
- Percolation threshold of ER graphs
- Scale-free vs ER robustness comparison
- Targeted attack cascading failure
- Explosive percolation transition
- k-core / bootstrap percolation
- Random regular graph percolation
- Interdependent network collapse
- Watts threshold cascade

## L7: Applications (Complete, 6 applications)
- Power grid resilience (Motter-Lai)
- Internet AS-level robustness
- Infrastructure aging (Weibull)
- Social contagion (Watts threshold)
- Cyber-physical systems (interdependent networks)
- Epidemic threshold (percolation-immunity mapping)

## L8: Advanced Topics (Partial+, 6 topics)
- Explosive percolation (Complete)
- Interdependent network cascades (Complete)
- Natural connectivity (Complete)
- Assortativity and percolation (Complete)
- Finite-size scaling (Complete)
- Binder cumulant method (Complete)

## L9: Research Frontiers (Partial, documented)
- Multilayer network percolation
- k-core organization and pruning
- Recovery and repair strategies
- Temporal network percolation
- Higher-order percolation

## Reference Courses
| School | Course | Relevance |
|--------|--------|-----------|
| MIT | 6.268 Network Science and Engineering | Percolation on networks |
| Stanford | MS&E 337 Information Networks | Robustness analysis |
| Bar-Ilan/CEU | Complex Networks (Barabasi) | Scale-free robustness |
| Northeastern | PHYS 5116 Network Science | Percolation theory |
| Cambridge | Part II Statistical Physics | Percolation critical phenomena |
| Oxford | Physics of Complex Systems | Network fragility |