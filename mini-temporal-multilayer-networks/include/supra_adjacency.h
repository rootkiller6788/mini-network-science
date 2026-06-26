/*
 * supra_adjacency.h — Supra-Adjacency Matrix and Tensor Representations
 *
 * L3 Mathematical Structures:
 *   The supra-adjacency matrix is the fundamental algebraic representation
 *   of a multilayer network. For L layers of N nodes each, it is a
 *   block matrix of dimension (L*N) × (L*N):
 *
 *       S = [ A^{[1]}     C^{12}    ...    C^{1L}    ]
 *           [ C^{21}      A^{[2]}   ...    C^{2L}    ]
 *           [   ...         ...     ...      ...     ]
 *           [ C^{L1}      C^{L2}    ...    A^{[L]}   ]
 *
 *   where A^{[α]} ∈ R^{N×N} is the intra-layer adjacency for layer α,
 *   and C^{αβ} ∈ R^{N×N} is the inter-layer coupling (α≠β).
 *
 *   For node-aligned diagonal coupling: C^{αβ} = p * I_N for adjacent α,β.
 *   For categorical coupling: C^{αβ} arbitrary N×N matrix.
 *
 * L2 Core Concept:
 *   The supra-adjacency enables standard single-layer algorithms
 *   (PageRank, community detection, spectral clustering) to be applied
 *   to multilayer networks by working on the flattened representation.
 *   This is the "aggregation-and-flatten" paradigm.
 *
 * L4 Fundamental Laws:
 *   - Von Neumann entropy of the multilayer network:
 *     S = -Tr(ρ log ρ) where ρ = L_supra / Tr(L_supra).
 *     This measures the "mixedness" of the multilayer structure.
 *   - The eigenvalue spectrum of the supra-adjacency for multiplex
 *     networks decomposes into inter-layer modes and intra-layer modes.
 *   - Structural reducibility: a multilayer network can be reduced
 *     (some layers merged) if the Jensen-Shannon distance between
 *     their Laplacian eigenvalue distributions is below threshold.
 *
 * L7 Application:
 *   - Transportation networks: layers = airlines, nodes = airports
 *   - Brain connectomes: layers = functional/structural, nodes = brain regions
 *   - Social networks: layers = communication channels
 *
 * Reference:
 *   De Domenico et al., PRX 3, 041022 (2013)
 *   Cozzo et al., "Structure of triadic relations in multiplex networks"
 *     New Journal of Physics 17, 073029 (2015)
 *   De Domenico et al., "Structural reducibility of multilayer networks"
 *     Nature Communications 6, 6864 (2015)
 *   Domenico & Biamonte, "Spectral Entropies as Information-Theoretic Tools
 *     for Complex Network Comparison", Physical Review X 6, 041062 (2016)
 *
 * Courses: MIT 6.268, Oxford Networks, Cambridge Part II,
 *          ETH 263-5000, Berkeley CS 294
 */

#ifndef SUPRA_ADJACENCY_H
#define SUPRA_ADJACENCY_H

#include "temporal_multilayer.h"

/* ================================================================
 * L3: Supra-Adjacency Matrix Construction
 * ================================================================ */

/* Build the full supra-adjacency matrix for snapshot at time t.
 *
 * out_S: pre-allocated (L*N) × (L*N) double array, row-major.
 * Element S[(α*N + i)*(L*N) + (β*N + j)] stores A_{βj}^{αi}.
 *
 * Returns 0 on success. */
int sa_build_supra_adjacency(const TemporalMultilayerNetwork* net,
                              int t, double* out_S);

/* Build the supra-adjacency as a dense (L*N)×(L*N) matrix from
 * explicit intra-layer and inter-layer components.
 * Useful for constructing supra-adjacency from scratch. */
void sa_build_from_components(int L, int N,
                               const double* intra_layer_adjs, /* L * N*N */
                               const double* inter_layer_coupling, /* L*L * N*N */
                               double* out_S);

/* ================================================================
 * L3: Supra-Adjacency Operations
 * ================================================================ */

/* Matrix-vector multiplication with the supra-adjacency.
 * y = S * x, where x,y ∈ R^{L*N}.
 * Avoids explicitly building the full matrix for sparse networks
 * by iterating over non-zero intra-layer and inter-layer entries. */
void sa_matvec(const TemporalMultilayerNetwork* net, int t,
               const double* x, double* y);

/* Supra-adjacency square: compute out = S^2 (for walk counting).
 * Entry (αi, βj) of S^2 counts walks of length 2 from (α,i) to (β,j). */
void sa_square(const TemporalMultilayerNetwork* net, int t, double* out_S2);

/* Supra-adjacency power iteration: compute S^k * v_0.
 * Used in eigenvector centrality and PageRank.
 * v_out = S^k * v_in (k iterations, normalized after each). */
void sa_power_iteration(const TemporalMultilayerNetwork* net, int t,
                         const double* v_in, double* v_out,
                         int k, int normalize);

/* ================================================================
 * L3: Tensorial (4D) Operations
 * ================================================================ */

/* Convert supra-adjacency to 4D tensor A_{αiβj}.
 * out_tensor[((α*N + i)*L + β)*N + j] = S[(α*N+i)*(L*N) + (β*N+j)].
 * This makes the layer indices explicit for tensor operations. */
void sa_supra_to_tensor(const double* S, int L, int N, double* out_tensor);

/* Tensor contraction: sum over layer β, node j of A_{αiβj}.
 * out[α*N + i] = Σ_{β,j} A_{αiβj}.
 * This gives the "strength" (weighted degree) of each supra-node. */
void sa_tensor_contract_2_1(const double* tensor, int L, int N,
                             double* out);

/* Layer-to-layer projection: sum over nodes i,j of A_{αiβj}.
 * out[α*L + β] = Σ_{i,j} A_{αiβj}.
 * This gives the total coupling weight between layers α and β. */
void sa_layer_projection(const TemporalMultilayerNetwork* net, int t,
                          double* out_proj);

/* ================================================================
 * L4: Von Neumann Entropy
 * ================================================================ */

/* Compute the Von Neumann entropy of the supra-Laplacian.
 *
 * S = - Σ_i λ̃_i log λ̃_i
 * where λ̃_i = λ_i / Σ_j λ_j are normalized eigenvalues of L_supra.
 *
 * This entropy quantifies the structural complexity of the multilayer.
 * Higher S → more heterogeneous eigenvalue distribution → more complex.
 *
 * Uses full eigendecomposition (QR algorithm) for moderate-sized matrices.
 * For L*N > 500, uses stochastic trace estimation instead.
 *
 * Returns S ≥ 0, or -1 on error. */
double sa_von_neumann_entropy(const TemporalMultilayerNetwork* net,
                               int t);

/* Jensen-Shannon distance between the Laplacian spectra of
 * two snapshots. Measures how different the structural organization
 * is at different times.
 *
 * JSD ∈ [0, 1]; 0 = identical, 1 = maximally different. */
double sa_spectral_js_distance(const TemporalMultilayerNetwork* net,
                                int t1, int t2);

/* Jensen-Shannon distance between two layers within the same snapshot. */
double sa_layer_js_distance(const TemporalMultilayerNetwork* net,
                             int t, int alpha, int beta);

/* ================================================================
 * L5: Structural Reducibility (De Domenico et al. 2015)
 * ================================================================ */

/* Compute the structural reducibility matrix:
 * dist[α*L + β] = JSD(L^{[α]}, L^{[β]}) for all layer pairs.
 * This measures how "similar" layers are in spectral structure.
 * Layers with low JSD can potentially be merged without loss. */
void sa_reducibility_matrix(const TemporalMultilayerNetwork* net,
                             int t, double* dist_matrix);

/* Find mergeable layer pairs: those with JSD below threshold.
 * mergeable[α*L + β] = 1 if JSD(α,β) < threshold, 0 otherwise.
 * Returns number of mergeable pairs. */
int sa_find_mergeable_layers(const TemporalMultilayerNetwork* net,
                              int t, double threshold,
                              int* mergeable);

/* Von Neumann entropy reduction if layers α and β are merged.
 * ΔS = S(merged) - S(original). Negative ΔS means merging loses information.
 * Returns ΔS. */
double sa_merge_entropy_change(const TemporalMultilayerNetwork* net,
                                int t, int alpha, int beta);

/* ================================================================
 * L3: Supra-Laplacian for Coupled Dynamics
 * ================================================================ */

/* Build the supra-Laplacian with general coupling.
 * Different from the diffusion Laplacian: this includes
 * layer-biased coupling strengths.
 *
 * coupling_strengths[α*L + β]: coupling between α and β.
 * out_L: pre-allocated (L*N)×(L*N) matrix. */
void sa_build_supra_laplacian(const TemporalMultilayerNetwork* net,
                               int t, const double* coupling_strengths,
                               double* out_L);

/* Compute the degree matrix of the supra-adjacency.
 * D_{αi} = Σ_{β,j} S_{αi, βj}. */
void sa_supra_degree_matrix(const TemporalMultilayerNetwork* net,
                             int t, double* out_D);

/* Normalize the supra-adjacency to the random walk Laplacian:
 * L_rw = I - D^{-1} * S.
 * out_Lrw: pre-allocated (L*N)×(L*N) matrix. */
void sa_random_walk_laplacian(const TemporalMultilayerNetwork* net,
                               int t, double* out_Lrw);

/* ================================================================
 * L3: Eigenvalue Decomposition Utilities
 * ================================================================ */

/* Compute the top k eigenvalues of the supra-adjacency using
 * the Arnoldi iteration (restarted Lanczos).
 *
 * eigenvalues[k]: top eigenvalues in descending order
 * eigenvectors[k * (L*N)]: corresponding eigenvectors (row-major)
 *
 * Returns number of converged eigenvalues, or -1 on error. */
int sa_top_eigenvalues(const TemporalMultilayerNetwork* net,
                        int t, int k, double* eigenvalues,
                        double* eigenvectors, int max_iter, double tol);

/* Trace of the supra-adjacency (= total edge weight incl. coupling) */
double sa_trace(const TemporalMultilayerNetwork* net, int t);

/* Frobenius norm of the supra-adjacency */
double sa_frobenius_norm(const TemporalMultilayerNetwork* net, int t);

/* ================================================================
 * L2: Layer Correlation and Multiplexity
 * ================================================================ */

/* Edge overlap matrix between layers at time t:
 * overlap[α*L + β] = Jaccard index of edge sets in layers α and β.
 * Measures how redundant the layers are. */
void sa_layer_edge_overlap_matrix(const TemporalMultilayerNetwork* net,
                                   int t, double* overlap);

/* Global multiplexity index: average edge overlap across all layer pairs.
 * M ∈ [0, 1]; M=0 = layers share no edges, M=1 = identical edge sets. */
double sa_global_multiplexity(const TemporalMultilayerNetwork* net, int t);

/* Degree correlation between layers α and β:
 * Pearson correlation of node degrees k_i^{[α]} and k_i^{[β]}.
 * Positive correlation → hubs in one layer are hubs in the other. */
double sa_layer_degree_correlation(const TemporalMultilayerNetwork* net,
                                    int t, int alpha, int beta);

#endif /* SUPRA_ADJACENCY_H */
