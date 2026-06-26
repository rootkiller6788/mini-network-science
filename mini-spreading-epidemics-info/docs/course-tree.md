# Course Tree - mini-spreading-epidemics-info

## Prerequisites
```
Probability Theory
    -> Branching Process (Galton-Watson)
    -> Stochastic Simulation (Gillespie)

Ordinary Differential Equations
    -> Compartmental Models (SIR, SEIR, SIS)
    -> RK4 Numerical Integration
    -> Optimal Control (Pontryagin)

Graph Theory / Network Science
    -> Network Epidemic Models (DBMF, HMF, QMF)
    -> Percolation Theory
    -> Message-Passing Methods
    -> Contact Network Analysis

Epidemiology
    -> R0, Herd Immunity, Final Size
    -> Vaccination Strategies
    -> Quarantine & Social Distancing
    -> Contact Tracing

Information Theory
    -> Rumor Models (DK, MT)
    -> Information-Disease Coupling
    -> Influence Maximization
```

## Dependencies within module
```
seir_core.h -> seir_network_models.h
seir_core.h -> seir_stochastic.h
seir_core.h -> seir_information.h
seir_core.h -> seir_control.h

seir_core.c depends on: seir_core.h
seir_network_models.c depends on: seir_network_models.h, seir_core.h
seir_stochastic.c depends on: seir_stochastic.h, seir_core.h
seir_information.c depends on: seir_information.h, seir_core.h
seir_control.c depends on: seir_control.h, seir_core.h
```
