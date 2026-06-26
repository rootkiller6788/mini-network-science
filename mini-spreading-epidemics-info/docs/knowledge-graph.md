# Knowledge Graph - mini-spreading-epidemics-info

## L1: Definitions (Complete)
- Compartment enum: S, E, I, R, V, Q, H, D
- EpidemicModel enum: SIR, SIS, SIRS, SEIR, SEIRS, SIVR, MSEIR
- SpreadingMode enum: contact, airborne, vector, fomite, vertical, waterborne, information
- NodeEpidemicState enum: node-level compartment states + aware/alarmed
- EpidemicParams struct: all rate constants (beta, sigma, gamma, alpha, omega, nu, ...)
- ReproductionNumber struct: R0, Reff, herd immunity
- EpidemicState struct: compartment counts at time t
- EpidemicTrajectory struct: time series storage

## L2: Core Concepts (Complete)
- Basic reproduction number R0 = beta/gamma
- Effective reproduction number Reff = R0 * S/N * (1-interventions)
- Herd immunity threshold = 1 - 1/R0
- Mass-action force of infection: lambda = beta*I
- Frequency-dependent FOI: lambda = beta*I/N
- Generation time, serial interval
- Epidemic growth rate (early phase)

## L3: Mathematical Structures (Complete)
- EpidemicNode: individual in contact network
- EpidemicNetwork: graph specialized for disease spread
- CompartmentalModel: ODE container
- DBMFModel: degree-based mean-field
- HMFModel: heterogeneous mean-field
- QMFModel: quenched mean-field
- EBCModel: edge-based compartmental model
- MPAModel: message-passing approach
- PercolationEpidemic: bond percolation mapping

## L4: Fundamental Laws (Complete)
- Kermack-McKendrick threshold theorem (R0 > 1 => epidemic)
- Final size equation: r_inf = 1 - exp(-R0 * r_inf)
- Epidemic threshold on networks: lambda_c = <k>/<k^2> (Pastor-Satorras 2001)
- Bond percolation mapping T_c = <k>/<k(k-1)> (Newman 2002)
- Branching process extinction probability
- Herd immunity theorem

## L5: Algorithms/Methods (Complete)
- RK4 ODE integration for SIR/SIS/SEIR/SIRS/SEIRS/SIVR
- Gillespie algorithm (exact stochastic)
- Agent-based simulation
- Tau-leaping (approximate stochastic)
- Master equation solver
- Moment closure methods
- Power iteration for QMF eigenvalue
- Newton's method for final size transcendental equation
- Poisson/exponential/bernoulli random variates (Xoroshiro128+)

## L6: Canonical Problems (Complete)
- SIR on homogeneous population
- SIS endemic equilibrium
- SEIR with latent period
- Epidemic on Erdos-Renyi networks
- Epidemic on scale-free networks (vanishing threshold)
- Pandemic influenza-like scenario
- COVID-19-like scenario
- Measles elimination threshold

## L7: Applications (Complete)
- Vaccination strategies: random, targeted degree, acquaintance, PageRank
- Quarantine and isolation policies
- Social distancing and lockdown decisions
- Contact tracing network analysis
- Resource allocation across regions
- Combined intervention simulation
- Rumor spreading (Daley-Kendall, Maki-Thompson models)

## L8: Advanced Topics (Partial+)
- Information-disease coupled dynamics (awareness model)
- Optimal control via Pontryagin's maximum principle
- Independent Cascade Model for influence
- Linear Threshold Model for collective behavior
- Influence maximization (greedy algorithm)
- Percolation-based epidemic analysis
- Message-passing approach (tree approximation)

## L9: Research Frontiers (Partial - documented)
- Competing epidemics with cross-immunity
- Non-Markovian transmission
- Behavioral feedback loops
- Digital twin for pandemic response
