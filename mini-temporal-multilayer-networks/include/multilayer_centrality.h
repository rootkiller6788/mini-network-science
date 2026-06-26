/*
 * multilayer_centrality.h — Centrality Measures on Multilayer Networks
 *
 * L2 Core Concepts:
 *   Centrality in multilayer networks generalizes single-layer measures
 *   by incorporating both intra-layer and inter-layer walks. The key insight
 *   is that a random walker may switch layers via coupling edges, so
 *   centrality flows across the entire multilayer structure.
 *
 * L3 Mathematical Structures:
 *   - Multilayer degree centrality: vector-valued, accounts for layer activity
 *   - Multilayer eigenvector centrality: leading eigenvector of supra-adjacency
 *   - Multilayer PageRank: teleportation across layers (De Domenico et al.)
 *   - Multilayer betweenness: geodesics through the supra-graph
 *   - Multilayer Katz centrality: (I - α*A_supra)^{-1} * 1
 *   - Temporal centrality: time-aware walk counts
 *
 * L4 Fundamental Law:
 *   - The multilayer PageRank operator is a stochastic block matrix on
 *     the supra-graph. Its second eigenvalue determines convergence rate.
 *   - Inter-layer coupling strength p controls the "layer mixing rate":
 *     for p → 0, centrality is layer-decoupled; for p → ∞, all layers
 *     collapse into one.
 *
 * Reference:
 *   De Domenico et al., "Ranking in interconnected multilayer networks
 *     reveals versatile nodes", Nature Communications 6, 6868 (2015)
 *   Solá et al., "Eigenvector centrality in multiplex networks",
 *     Chaos 23, 033131 (2013)
 *   Halu et al., "Multiplex PageRank", PLoS ONE 8(10), e78293 (2013)
 *   Taylor et al., "Eigenvector-based centrality measures for temporal
 *     networks", Multiscale Model. Simul. 15(1), 537-574 (2017)
 *
 * Courses: MIT 6.268, Oxford Networks, Cambridge Part II,
 *          Berkeley CS 294 (Network Analysis)
 */

#ifndef MULTILAYER_CENTRALITY_H
#define MULTILAYER_CENTRALITY_H

#include "temporal_multilayer.h"

/* ================================================================
 * L3: Multilayer Degree Centrality
 * ================================================================ */

/* Compute intra-layer degree of node i in each layer at time t.
 * out_deg[alpha] = degree of i within layer α. */
void mc_intralayer_degree_vector(const TemporalMultilayerNetwork* net,
                                  int t, int i, double* out_deg);

/* Multilayer degree (overlapping degree): sum across all layers
 * of intra-layer degrees, weighted by coupling strength.
 * D_i(t) = Σ_{α,β} A_{αβ}^{ii}(t) + Σ_{α,j≠i} A_{αα}^{ij}(t)
 *
 * For node-aligned multiplex with diagonal coupling:
 * D_i^{multi}(t) = Σ_α k_i^{[α]}(t) + 2 * p * (L - 1)
 * where p is inter-layer coupling strength. */
double mc_multilayer_degree(const TemporalMultilayerNetwork* net,
                            int t, int i);

/* Multilayer degree centralities for all nodes at time t.
 * out_deg[i] filled with multilayer degree for each node.
 * Also computes inter-layer contribution separately in out_inter[i]. */
void mc_all_multilayer_degrees(const TemporalMultilayerNetwork* net,
                               int t, double* out_deg, double* out_inter);

/* ================================================================
 * L3: Multilayer Eigenvector Centrality
 * ================================================================ */

/* Compute multilayer eigenvector centrality via power iteration
 * on the supra-adjacency matrix at time t.
 *
 * Supra-adjacency has dimension (L*N) × (L*N):
 *   S_{αi, βj} = M_{αβ}^{ij} where M is the multilayer adjacency.
 *
 * eig_centrality[alpha*N + i] = eigenvector entry for node i in layer α.
 * max_iter: maximum power iterations, tol: convergence tolerance.
 *
 * Returns number of iterations used, or -1 if failed to converge. */
int mc_eigenvector_centrality(const TemporalMultilayerNetwork* net,
                               int t, double* eig_centrality,
                               int max_iter, double tol);

/* Compute marginal eigenvector centrality per node (aggregate over layers).
 * marg_centrality[i] = Σ_α eig[α,i] (normalized).
 * This measures node importance ignoring the specific layer. */
void mc_marginal_eigenvector_centrality(const TemporalMultilayerNetwork* net,
                                         int t, double* marg_centrality,
                                         int max_iter, double tol);

/* ================================================================
 * L5: Multilayer PageRank (Random Walker on Multilayer)
 * ================================================================ */

/* Compute multilayer PageRank at time t using the De Domenico formalism.
 *
 * Transition tensor R_{βj}^{αi} = probability of moving from (α,i) to (β,j).
 * R mixes intra-layer transitions with inter-layer jumps.
 * Damping factor d ∈ [0,1) controls teleportation.
 *
 * pagerank[α*N + i] = PageRank of node i in layer α.
 *
 * Algorithm: Power iteration on (L*N)×(L*N) transition matrix.
 * Complexity: O(max_iter * L^2 * N^2). */
int mc_multilayer_pagerank(const TemporalMultilayerNetwork* net,
                           int t, double* pagerank,
                           double d, int max_iter, double tol);

/* Marginal multilayer PageRank aggregated across layers.
 * marg_pr[i] = Σ_α pagerank[α,i] */
void mc_marginal_pagerank(const TemporalMultilayerNetwork* net,
                          int t, double* marg_pr,
                          double d, int max_iter, double tol);

/* Versatility: variance of a node's PageRank across layers.
 * versatility[i] = Var_α[pagerank(α,i)].
 * High versatility = node occupies different roles in different layers.
 * (De Domenico et al., Nature Communications 2015) */
void mc_versatility(const TemporalMultilayerNetwork* net,
                    int t, double* versatility,
                    double d, int max_iter, double tol);

/* ================================================================
 * L5: Multilayer Betweenness Centrality
 * ================================================================ */

/* Compute multilayer betweenness centrality.
 * Uses Brandes' algorithm on the supra-graph.
 * A supra-node pair shortest path may traverse intra-layer, inter-layer,
 * and temporal edges.
 *
 * betweenness[alpha*N + i] = fraction of supra-node shortest paths
 * that pass through (α,i).
 *
 * Complexity: O(L*N * (L*N * log(L*N))) using Dijkstra per source.
 * Use sampling for large networks (n_samples > 0). */
int mc_multilayer_betweenness(const TemporalMultilayerNetwork* net,
                               int t, double* betweenness,
                               int n_samples);

/* Temporal betweenness: accounts for time-respecting paths.
 * A node is central if many fastest temporal journeys pass through it.
 * (Tang et al., PRE 2011) */
int mc_temporal_betweenness(const TemporalMultilayerNetwork* net,
                             double* betweenness,
                             int n_samples);

/* ================================================================
 * L3: Multilayer Katz Centrality
 * ================================================================ */

/* Katz centrality: x = α * A_supra * x + β * 1
 * Solved as x = β * (I - α*A_supra)^{-1} * 1.
 * α must be < 1/λ_max(A_supra) for convergence.
 *
 * Uses iterative method: x^{(k+1)} = α*A_supra*x^{(k)} + β*1.
 *
 * katz[α*N + i] filled with Katz centrality values. */
int mc_katz_centrality(const TemporalMultilayerNetwork* net,
                        int t, double* katz,
                        double alpha, double beta,
                        int max_iter, double tol);

/* ================================================================
 * L2: Layer Centrality (which layers are most important?)
 * ================================================================ */

/* Layer importance score: sum of edge weights in layer α
 * relative to the total across all layers at time t. */
double mc_layer_importance(const TemporalMultilayerNetwork* net,
                           int t, int alpha);

/* Layer coupling strength: ||C_{αβ}||_F / sqrt(N) for α≠β.
 * Measures how strongly layer α is coupled to layer β. */
double mc_interlayer_coupling_strength(const TemporalMultilayerNetwork* net,
                                        int t, int alpha, int beta);

/* ================================================================
 * L5: Temporal Centrality Aggregation
 * ================================================================ */

/* Time-averaged multilayer degree: mean of mc_multilayer_degree across t.
 * out_deg[i] = (1/T) Σ_t D_i^{multi}(t) */
void mc_time_averaged_degree(const TemporalMultilayerNetwork* net,
                             double* out_deg);

/* Burstiness-weighted centrality: weights each time step by
 * the global edge burstiness, emphasizing temporally concentrated activity.
 * out_cent[i] = Σ_t burstiness(t) * centrality_i(t) / Σ_t burstiness(t) */
void mc_burstiness_weighted_centrality(const TemporalMultilayerNetwork* net,
                                        double* out_cent,
                                        double d, int max_iter, double tol);

#endif /* MULTILAYER_CENTRALITY_H */
