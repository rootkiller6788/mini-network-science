/*
 * multilayer_diffusion.h — Diffusion and Dynamical Processes
 *                          on Multilayer Networks
 *
 * L2 Core Concept:
 *   Diffusion on a multilayer network is governed by the supra-Laplacian
 *   operator L. The inter-layer coupling parameter D_x controls how fast
 *   the diffusing quantity equilibrates across layers.
 *
 *   Continuous-time diffusion: dx/dt = -L * x
 *   Discrete-time diffusion:   x^{(k+1)} = (I - ε*L) * x^{(k)}
 *
 * L3 Mathematical Structures:
 *   Supra-Laplacian L is a block matrix of dimension L*N:
 *     L = L_intra ⊕ L_inter
 *     L_intra = diag(L^{[1]}, L^{[2]}, ..., L^{[L]})
 *     L_inter = D_x * (coupling Laplacian) ⊗ I_N
 *   where L^{[α]} is the Laplacian of layer α, and D_x is
 *   the inter-layer diffusion coefficient.
 *
 * L4 Fundamental Laws:
 *   - The Fiedler eigenvalue λ_2(L) controls the diffusion speed;
 *     it is bounded by min(λ_2(L^{[α]}), D_x).
 *   - For D_x → 0, layers are decoupled and each diffuses independently.
 *   - For D_x → ∞, layers collapse into a single effective layer
 *     (the "super-diffusion" regime).
 *   - Super-diffusion: when D_x exceeds a threshold, the time scale
 *     of intra-layer diffusion is equalized across all layers.
 *     (Gómez et al., PRL 110, 028701, 2013)
 *
 * L5 Algorithms:
 *   - Euler / Runge-Kutta 4 integration of continuous-time diffusion
 *   - Discrete-time diffusion with matrix exponential approximation
 *   - Eigenvalue computation of supra-Laplacian (Arnoldi/Lanczos)
 *
 * Reference:
 *   De Domenico et al., "Diffusion in multilayer networks",
 *     Physical Review X (2013)
 *   Gómez et al., "Diffusion dynamics on multiplex networks",
 *     Physical Review Letters 110, 028701 (2013)
 *   Solé-Ribalta et al., "Spectral properties of the Laplacian of
 *     multiplex networks", Physical Review E 88, 032807 (2013)
 *
 * Courses: MIT 6.268, Oxford Networks, Cambridge Part II,
 *          ETH 263-5000, Caltech CS 154
 */

#ifndef MULTILAYER_DIFFUSION_H
#define MULTILAYER_DIFFUSION_H

#include "temporal_multilayer.h"

/* ================================================================
 * L3: Supra-Laplacian Construction
 * ================================================================ */

/* Build the supra-Laplacian matrix for snapshot at time t.
 *
 * L_supra has dimension (L*N) × (L*N).
 * For node-aligned multiplex:
 *   L_supra(αi, αj) = L^{[α]}_{ij} + D_x * (L-1) * δ_{ij}
 *   L_supra(αi, βj) = -D_x * δ_{ij}  for α ≠ β
 *
 * D_x: inter-layer diffusion coefficient
 * out_L: pre-allocated (L*N) × (L*N) matrix, row-major */
void md_build_supra_laplacian(const TemporalMultilayerNetwork* net,
                               int t, double D_x, double* out_L);

/* Build the transition matrix for discrete-time diffusion.
 * P = I - ε * L_supra (for sufficiently small ε). */
void md_build_transition_matrix(const TemporalMultilayerNetwork* net,
                                 int t, double D_x, double eps,
                                 double* out_P);

/* ================================================================
 * L5: Continuous-Time Diffusion (dx/dt = -L*x)
 * ================================================================ */

/* Integrate diffusion on multilayer using Forward Euler.
 *
 * x0[L*N]: initial state vector (one entry per supra-node)
 * x_out[L*N]: state after integration
 * t_max: total integration time
 * dt: time step size
 * D_x: inter-layer diffusion coefficient
 *
 * Returns number of steps taken, or -1 on error. */
int md_diffuse_euler(const TemporalMultilayerNetwork* net,
                      int t, const double* x0, double* x_out,
                      double t_max, double dt, double D_x);

/* Integrate using Runge-Kutta 4 (higher accuracy).
 * Same parameters as Euler but with 4th-order integration.
 * Suitable for larger time steps. */
int md_diffuse_rk4(const TemporalMultilayerNetwork* net,
                    int t, const double* x0, double* x_out,
                    double t_max, double dt, double D_x);

/* Compute the steady-state solution of diffusion.
 * The steady state is the uniform vector (conservation of mass).
 * Returns the mean of initial state (the equilibrium value). */
double md_diffuse_steady_state(const TemporalMultilayerNetwork* net,
                                int t, const double* x0,
                                double* x_steady);

/* ================================================================
 * L5: Discrete-Time Diffusion
 * ================================================================ */

/* Discrete-time diffusion: x^{(k+1)} = (I - ε*L) * x^{(k)}
 *
 * x0[L*N]: initial state
 * x_out[L*N]: state after n_steps
 * epsilon: step size (must satisfy 0 < ε < 2/λ_max(L) for stability)
 * Returns 0 on success. */
int md_diffuse_discrete(const TemporalMultilayerNetwork* net,
                         int t, const double* x0, double* x_out,
                         int n_steps, double epsilon, double D_x);

/* ================================================================
 * L4: Spectral Properties
 * ================================================================ */

/* Compute the Fiedler eigenvalue λ_2 (algebraic connectivity)
 * of the supra-Laplacian using power iteration deflation.
 *
 * λ_2 controls the convergence speed of diffusion.
 * Larger λ_2 → faster mixing.
 *
 * Returns λ_2, or -1 on failure. */
double md_fiedler_eigenvalue(const TemporalMultilayerNetwork* net,
                              int t, double D_x,
                              int max_iter, double tol);

/* Compute λ_max (largest eigenvalue) of the supra-Laplacian.
 * Needed for stability conditions (ε < 2/λ_max).
 * Uses power iteration. */
double md_spectral_radius_laplacian(const TemporalMultilayerNetwork* net,
                                     int t, double D_x,
                                     int max_iter, double tol);

/* Compute the spectral gap λ_2 / λ_max.
 * Higher spectral gap → faster and more stable diffusion. */
double md_spectral_gap(const TemporalMultilayerNetwork* net,
                        int t, double D_x,
                        int max_iter, double tol);

/* ================================================================
 * L5: Super-Diffusion Transition
 * ================================================================ */

/* Detect the super-diffusion threshold D_x^*.
 * This is the value of D_x beyond which all layers diffuse
 * at the same time scale (the second eigenvalue of L_supra
 * becomes independent of the individual layer topologies).
 *
 * Uses bisection search on the spectral gap derivative.
 *
 * Returns D_x^*, the approximate threshold. */
double md_super_diffusion_threshold(const TemporalMultilayerNetwork* net,
                                     int t, int max_iter, double tol);

/* Time scale of diffusion in layer α: τ_α = 1/λ_2(L^{[α]}).
 * out_tau[alpha] filled with the diffusion time scale for each layer. */
void md_layer_diffusion_timescales(const TemporalMultilayerNetwork* net,
                                    int t, double* out_tau);

/* ================================================================
 * L2: Layer Mixing Metrics
 * ================================================================ */

/* Layer mixing time: time for inter-layer concentration difference
 * to drop below threshold (fraction of initial). */
double md_layer_mixing_time(const TemporalMultilayerNetwork* net,
                             int t, double D_x, double threshold);

/* Inter-layer coherence: correlation between state vectors
 * in layers α and β at equilibrium.
 * coh[α*L + β] = corr(x_α, x_β) after diffusion. */
void md_layer_coherence(const TemporalMultilayerNetwork* net,
                         int t, double D_x, double* coh);

/* ================================================================
 * L5: Temporal Diffusion (Time-Varying Network)
 * ================================================================ */

/* Piecewise diffusion on a temporal multilayer network:
 * At each time slice t, diffuse for dt with the supra-Laplacian
 * of snapshot t, then advance to t+1.
 *
 * x0[L*N]: initial state at t=0
 * x_out[L*N]: final state after traversing all snapshots */
int md_temporal_diffusion(const TemporalMultilayerNetwork* net,
                           const double* x0, double* x_out,
                           double dt_per_step, double D_x);

/* ================================================================
 * L2: Epidemic Threshold on Multilayer
 * ================================================================ */

/* Compute the SIS epidemic threshold on a multilayer network
 * at time t using the spectral approach.
 *
 * λ_c = 1 / ρ(A_supra) where ρ is the spectral radius of the
 * supra-adjacency matrix.
 *
 * For multiplex with coupling p:
 *   λ_c(p) depends on p continuously and λ_c(0) = min_α 1/ρ(L^{[α]}).
 *
 * Returns the epidemic threshold λ_c. */
double md_epidemic_threshold(const TemporalMultilayerNetwork* net,
                              int t);

#endif /* MULTILAYER_DIFFUSION_H */
