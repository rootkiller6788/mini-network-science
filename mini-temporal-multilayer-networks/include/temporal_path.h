/*
 * temporal_path.h — Temporal Path Algorithms for Multilayer Networks
 *
 * L5 Algorithms:
 *   - Earliest Arrival Time (EAT): BFS-like reachability through time
 *   - Fastest Path: minimize journey duration (arrival - departure)
 *   - Shortest Temporal Path: minimize hop count
 *   - Minimum-Weight Temporal Path: minimize cumulative edge weight
 *   - Temporal Betweenness Centrality via Brandes' algorithm adapted for time
 *   - Latency-constrained reachability analysis
 *
 * L2 Core Concept:
 *   A time-respecting path requires edges to be traversed in non-decreasing
 *   time order. If edge (u,v) is active during [t_start, t_end], traversal
 *   may begin at any t ∈ [t_start, t_end] but must be non-decreasing.
 *
 * L4 Fundamental Laws:
 *   - The temporal shortest path problem is NOT a metric (no triangle inequality
 *     due to time ordering constraints - it violates symmetry in directed forms)
 *   - Reachability in temporal networks has bursty percolation properties
 *     distinct from static network percolation
 *
 * Reference:
 *   Holme & Saramäki, Physics Reports 519, 97-125 (2012) §3.4
 *   Pan & Saramäki, Phys. Rev. E 84, 016105 (2011) — temporal paths
 *   Tang et al., Phys. Rev. E 83, 046103 (2011) — temporal centrality
 *   Casteigts et al., ACM Comp. Surv. 45, 1-35 (2012) — time-varying graphs
 *
 * Courses: MIT 6.268, Oxford Networks, Cambridge Part II, ETH 263-5000
 */

#ifndef TEMPORAL_PATH_H
#define TEMPORAL_PATH_H

#include "temporal_multilayer.h"

/* ================================================================
 * L5: Reachability
 * ================================================================ */

/* Check if node j in layer β is reachable from node i in layer α,
 * starting at time t_start or later. Uses BFS through time.
 *
 * Returns 1 if reachable, 0 otherwise.
 * If path_out is non-NULL, stores one discovered temporal path. */
int tp_is_reachable(const TemporalMultilayerNetwork* net,
                    int t_start, int alpha, int i,
                    int beta, int j,
                    TemporalPath* path_out);

/* Find the set of nodes reachable from source (alpha, i) starting at t_start.
 * reachable[N] is filled with 1 if node k is reachable in any layer.
 * earliest_time[N] records the earliest arrival time for each node.
 * Returns number of reachable nodes. */
int tp_reachable_set(const TemporalMultilayerNetwork* net,
                     int t_start, int alpha, int i,
                     int* reachable, double* earliest_time);

/* ================================================================
 * L5: Optimal Temporal Paths
 * ================================================================ */

/* Earliest Arrival Path: from (alpha,i) starting at t_start,
 * find the path to (beta,j) that arrives at the earliest possible time.
 *
 * Algorithm: Dijkstra-like label-setting, where the "distance" is
 * the arrival time (monotonic by construction).
 *
 * Returns 0 on success, -1 if unreachable. */
int tp_earliest_arrival(const TemporalMultilayerNetwork* net,
                        int t_start, int alpha, int i,
                        int beta, int j,
                        TemporalPath* path_out);

/* Fastest Path: minimize journey duration (arrival_time - t_start).
 * Uses earliest-arrival as subroutine, then backtracks for the
 * latest-departure path that achieves the earliest arrival.
 *
 * Returns 0 on success, -1 if unreachable. */
int tp_fastest(const TemporalMultilayerNetwork* net,
               int t_start, int alpha, int i,
               int beta, int j,
               TemporalPath* path_out);

/* Shortest Temporal Path: minimize number of hops (edges traversed).
 * Uses BFS through the time-layered graph, considering only edges
 * that respect temporal ordering.
 *
 * Returns hop count on success (≥0), -1 if unreachable. */
int tp_shortest_hops(const TemporalMultilayerNetwork* net,
                     int t_start, int alpha, int i,
                     int beta, int j,
                     TemporalPath* path_out);

/* Minimum-Weight Temporal Path: minimize sum of edge weights.
 * Edge weight = 1/w (inverse strength) as cost, or raw weight as cost.
 * cost_mode: 0 = unit cost, 1 = inverse weight, 2 = raw weight.
 *
 * Algorithm: Label-correcting on time-expanded graph with non-negative costs.
 * Complexity: O(T*L*N^2 + T*L^2*N) using Dijkstra.
 *
 * Returns 0 on success, -1 if unreachable. */
int tp_min_weight(const TemporalMultilayerNetwork* net,
                  int t_start, int alpha, int i,
                  int beta, int j,
                  int cost_mode,
                  TemporalPath* path_out);

/* ================================================================
 * L5: Latency and Delay Analysis
 * ================================================================ */

/* Compute temporal distance (minimum journey duration) from source to
 * all nodes. distances[N] is filled with the minimum duration in time units.
 * Unreachable nodes get INFINITY.
 *
 * Layers are aggregated: the distance to node j is min over all layers
 * of earliest arrival. */
void tp_temporal_distances(const TemporalMultilayerNetwork* net,
                           int t_start, int alpha, int i,
                           double* distances);

/* Average temporal distance from source to all reachable nodes.
 * Returns -1 if no nodes are reachable. */
double tp_avg_temporal_distance(const TemporalMultilayerNetwork* net,
                                int t_start, int alpha, int i);

/* Latency-constrained reachability:
 * Find all nodes reachable within max_delay time units from t_start.
 * reachable[N] filled with 1/0.
 * Returns count of reachable nodes. */
int tp_latency_limited_reachability(const TemporalMultilayerNetwork* net,
                                    int t_start, int alpha, int i,
                                    double max_delay,
                                    int* reachable);

/* ================================================================
 * L5: Temporal Path Statistics
 * ================================================================ */

/* Compute the distribution of temporal path lengths from source
 * to all reachable nodes. histogram[bins] where bin k counts
 * nodes reachable in k hops. max_bins limits the histogram size.
 * Returns total reachable count. */
int tp_hop_count_distribution(const TemporalMultilayerNetwork* net,
                              int t_start, int alpha, int i,
                              int* histogram, int max_bins);

/* Average number of reachable nodes per starting time.
 * Sample t_start from 0 to T-1, compute mean reachable set size. */
double tp_avg_reachable_size(const TemporalMultilayerNetwork* net,
                             int alpha, int i);

/* ================================================================
 * L2: Burstiness Analysis
 * ================================================================ */

/* Edge burstiness coefficient for a specific edge (i,j) in layer α.
 * Measures deviation from Poisson inter-event times.
 * B = (σ_τ - μ_τ) / (σ_τ + μ_τ), where τ are inter-event times.
 * B = 1: maximally bursty, B = -1: perfectly periodic, B = 0: Poisson. */
double tp_edge_burstiness(const TemporalMultilayerNetwork* net,
                          int alpha, int i, int j);

/* Average burstiness across all edges in layer α */
double tp_layer_burstiness(const TemporalMultilayerNetwork* net, int alpha);

/* ================================================================
 * L5: Temporal Motif Detection
 * ================================================================ */

/* Count the number of Δt-temporal triangles (3-node motifs with
 * edges constrained to occur within Δt of each other) in layer α.
 *
 * A temporal triangle requires three edges among {a,b,c} with
 * |t(e1)-t(e2)| ≤ Δt, |t(e2)-t(e3)| ≤ Δt, |t(e1)-t(e3)| ≤ Δt. */
int tp_count_temporal_triangles(const TemporalMultilayerNetwork* net,
                                int alpha, int delta_t);

/* Count 2-edge temporal motifs (precursor patterns).
 * Type 0: persistence (same edge at t and t+1)
 * Type 1: swap (a→b at t, b→a at t+1, both directed)
 * Type 2: relay (a→b at t, b→c at t+1)
 * Returns count of the specified motif type. */
int tp_count_temporal_2motif(const TemporalMultilayerNetwork* net,
                             int alpha, int motif_type);

#endif /* TEMPORAL_PATH_H */
