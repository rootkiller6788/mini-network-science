/*
 * multilayer_community.h — Community Detection in Multilayer Networks
 *
 * L5 Algorithms:
 *   - Multilayer Modularity (Mucha et al., Science 2010) for one-slice
 *   - Generalized Louvain algorithm for multilayer modularity maximization
 *   - Multislice modularity for temporal community detection
 *   - Consensus community detection across layers
 *   - Infomap on multilayer: map equation with layer transitions
 *   - Layer-edge community detection (identifying cross-layer communities)
 *
 * L2 Core Concept:
 *   A community in a multilayer network is a group of (node,layer) pairs
 *   that are more densely connected to each other than expected by chance.
 *   The multislice modularity Q_multislice generalizes the Newman-Girvan
 *   modularity to allow inter-layer coupling to align communities.
 *
 * L6 Canonical Problem:
 *   Given a temporal multilayer network, find community assignments
 *   g_{iα}(t) that maximize the multislice modularity Q.
 *   The coupling parameter ω controls the temporal/layer smoothness:
 *     ω → 0: communities free to change between layers/times
 *     ω → ∞: communities forced to be identical across layers/times
 *
 * L4 Fundamental Law:
 *   - Resolution limit in multilayer modularity: the interlayer coupling
 *     parameter ω introduces an effective resolution scale.
 *   - For ω small, communities are sliced independently; for ω large,
 *     the resolution combines layers.
 *
 * Reference:
 *   Mucha et al., "Community structure in time-dependent, multiscale,
 *     and multiplex networks", Science 328, 876-878 (2010)
 *   De Domenico et al., "Identifying modular flows on multilayer networks
 *     reveals highly overlapping organization in interconnected systems"
 *     Physical Review X 5, 011027 (2015)
 *   Pilosof et al., "The multilayer nature of ecological networks"
 *     Nature Ecology & Evolution 1, 0101 (2017)
 *
 * Courses: MIT 6.268, Oxford Networks, Cambridge Part II,
 *          ETH 263-5000 (Network Science)
 */

#ifndef MULTILAYER_COMMUNITY_H
#define MULTILAYER_COMMUNITY_H

#include "temporal_multilayer.h"

/* ================================================================
 * L1: Community Assignment Data Types
 * ================================================================ */

/* Community assignment for a multilayer network.
 * For each snapshot t, layer α, node i: community ID g[t][α][i].
 * Layout: g[t * L * N + α * N + i]  (time-major, then layer, then node) */
typedef struct {
    int*  assignments;  /* flat array of size T * L * N */
    int   T, L, N;     /* dimensions */
    int   n_communities; /* total number of distinct community IDs */
    double modularity;   /* the modularity Q associated with this assignment */
} MultilayerCommunity;

/* Create an empty community assignment */
MultilayerCommunity* mc_create_community(int T, int L, int N);

/* Free a community assignment */
void mc_destroy_community(MultilayerCommunity* comm);

/* Get community ID of node i in layer α at time t */
int mc_get_community(const MultilayerCommunity* comm,
                     int t, int alpha, int i);

/* Set community ID */
void mc_set_community(MultilayerCommunity* comm,
                      int t, int alpha, int i, int community_id);

/* Count distinct communities */
int mc_count_communities(const MultilayerCommunity* comm);

/* ================================================================
 * L5: Multilayer Modularity
 * ================================================================ */

/* Compute the multislice modularity Q for a given community assignment.
 *
 * Q = (1/2μ) Σ_{ijαβ} [ (A_{ij}^α - γ*P_{ij}^α)*δ_{αβ}
 *                        + ω * δ_{ij} * δ(g_{iα}, g_{iβ}) ]
 *       * δ(g_{iα}, g_{jβ})
 *
 * Where:
 *   A_{ij}^α = intra-layer adjacency weight in layer α
 *   P_{ij}^α = expected weight (k_i^α * k_j^α) / (2*m_α) for Newman-Girvan null
 *   γ = resolution parameter (default 1.0)
 *   ω = inter-layer coupling strength
 *   δ_{αβ} = 1 if α==β (intra-layer term)
 *   δ_{ij}   = 1 if i==j   (inter-layer term for node-aligned coupling)
 *   μ = total edge weight including both intra- and inter-layer contributions
 *
 * This is the Mucha et al. (Science 2010) formulation. */
double mc_multislice_modularity(const TemporalMultilayerNetwork* net,
                                const MultilayerCommunity* comm,
                                double gamma, double omega);

/* Compute modularity for a single time slice (standard Newman-Girvan).
 * Useful for comparing static vs temporal community detection. */
double mc_single_slice_modularity(const TemporalMultilayerNetwork* net,
                                  int t,
                                  const MultilayerCommunity* comm,
                                  double gamma);

/* ================================================================
 * L5: Generalized Louvain for Multilayer Networks
 * ================================================================ */

/* Run the Louvain algorithm on the multislice modularity.
 * Two-phase iteration:
 *   Phase 1: local move — assign each (t,α,i) to community that max ΔQ.
 *   Phase 2: aggregation — build new multilayer network from communities.
 * Repeat until no improvement.
 *
 * omega: inter-layer coupling strength
 * gamma: resolution parameter
 * max_passes: maximum number of Louvain passes
 *
 * Returns the final MultilayerCommunity with modularity filled. */
MultilayerCommunity* mc_louvain_multilayer(
    const TemporalMultilayerNetwork* net,
    double omega, double gamma, int max_passes);

/* Single-pass modularity maximization (greedy local moves only).
 * Faster than full Louvain but may miss hierarchical structure.
 * Useful as initialization for other methods. */
MultilayerCommunity* mc_greedy_assign(
    const TemporalMultilayerNetwork* net,
    double omega, double gamma);

/* ================================================================
 * L5: Temporal Community Tracking
 * ================================================================ */

/* Compute community similarity (Normalized Mutual Information) between
 * time slices t1 and t2, averaged over layers.
 * NMI ∈ [0,1]; 1 = identical partition, 0 = independent. */
double mc_community_nmi(const MultilayerCommunity* comm,
                        int t1, int t2);

/* Compute the "community loyalty" of node i: fraction of layers
 * in which i remains in the same community (across all times).
 * loyalty[i] ∈ [0,1]. */
void mc_node_community_loyalty(const MultilayerCommunity* comm,
                               double* loyalty);

/* Track community evolution: for each community at time t,
 * find the best-matching community at time t+1 by Jaccard overlap.
 * mapping[t*n_communities + c] = matched community at t+1, or -1. */
void mc_community_evolution(const MultilayerCommunity* comm,
                            int** mapping, int* n_comm_per_time);

/* ================================================================
 * L5: Layer-Consensus Community Detection
 * ================================================================ */

/* Consensus clustering across layers:
 * Compute community assignments independently per layer,
 * then find a consensus partition that maximizes average NMI
 * with per-layer partitions.
 *
 * Uses the Lancichinetti-Fortunato consensus method generalized
 * to multilayer. */
MultilayerCommunity* mc_consensus_community(
    const TemporalMultilayerNetwork* net,
    double gamma, int n_iterations);

/* ================================================================
 * L2: Community Structural Metrics
 * ================================================================ */

/* Mean community size (number of supra-nodes per community) */
double mc_mean_community_size(const MultilayerCommunity* comm);

/* Community size distribution: histogram of community sizes.
 * sizes_out filled with sorted community sizes.
 * max_sizes limits output array. Returns actual count filled. */
int mc_community_size_distribution(const MultilayerCommunity* comm,
                                   int* sizes_out, int max_sizes);

/* Number of communities per time slice */
void mc_communities_per_slice(const MultilayerCommunity* comm,
                              int* n_per_slice);

#endif /* MULTILAYER_COMMUNITY_H */
