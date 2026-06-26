/*
 * temporal_multilayer.h — Core Data Structures for Temporal Multilayer Networks
 *
 * L1 Definitions:
 *   A temporal multilayer network is a sequence of multilayer network snapshots
 *   ordered in time. Each snapshot consists of L layers, each an N-node graph.
 *   Intra-layer edges connect nodes within the same layer at the same time.
 *   Inter-layer edges couple nodes across layers (typically node-aligned).
 *   Temporal edges connect the same node across consecutive time slices.
 *
 * L3 Mathematical Structures:
 *   Represented as a 4D adjacency tensor A_{αβ}^{ij}(t) where:
 *     i, j ∈ {1..N} : node indices
 *     α, β ∈ {1..L} : layer indices
 *     t ∈ {1..T}    : time index
 *   The supra-adjacency matrix flattens (layer, node) pairs.
 *   The Laplacian tensor encodes diffusion dynamics.
 *
 * Key Concepts (L1):
 *   - Node-aligned multiplex: same N nodes in all layers
 *   - Layer-disjoint: different node sets per layer (bipartite couplings)
 *   - Diagonal coupling: inter-layer edges only for same-node, adjacent-layer pairs
 *   - Categorical coupling: inter-layer edges can connect any node-pairs
 *
 * Reference:
 *   Kivelä et al. "Multilayer Networks" J. Complex Networks (2014)
 *   De Domenico et al. "Mathematical formulation of multilayer networks"
 *     Physical Review X 3, 041022 (2013)
 *   Boccaletti et al. "The structure and dynamics of multilayer networks"
 *     Physics Reports 544, 1-122 (2014)
 *   Holme & Saramäki "Temporal networks" Physics Reports 519, 97-125 (2012)
 *
 * Courses: MIT 6.268 (Network Science), Cambridge Part II Network Theory,
 *          Oxford Networks, ETH 263-5000
 */

#ifndef TEMPORAL_MULTILAYER_H
#define TEMPORAL_MULTILAYER_H

#include <stddef.h>
#include <stdint.h>

/* ================================================================
 * L1: Core Type Definitions
 * ================================================================ */

/* A single-layer adjacency matrix at one time slice.
 * Stored as row-major double array indexed [i * N + j].
 * Values represent edge weights w_{ij}^{α}(t) ≥ 0.
 * w = 0 means no edge. */
typedef struct {
    int     N;          /* number of nodes in this layer */
    int     layer_id;   /* layer index α */
    int     t;          /* time index */
    double* adj;        /* N×N adjacency matrix, row-major, weights ∈ [0,∞) */
} TMLayerAdjacency;

/* One multilayer snapshot at time t.
 * Contains L layers, each with its own adjacency.
 * Inter-layer coupling is stored in coupling[α*L+β] as N×N matrices. */
typedef struct {
    int     t;           /* time index (0-based) */
    double  timestamp;   /* physical time (for irregular sampling) */
    int     L;           /* number of layers */
    int     N;           /* number of nodes per layer (node-aligned) */
    TMLayerAdjacency* layers;          /* L layer adjacencies */
    double* coupling;                  /* L*L inter-layer coupling matrices,
                                           each N×N, row-major */
    int     coupling_mode;             /* 0=diagonal, 1=categorical, 2=none */
} TMSnapshot;

/* The full temporal multilayer network.
 * A time-ordered sequence of T snapshots with metadata. */
typedef struct {
    int     T;           /* number of time slices */
    int     L;           /* number of layers (constant across time) */
    int     N;           /* number of nodes (constant, node-aligned) */
    TMSnapshot* snaps;   /* T snapshots, index t=0..T-1 */
    int*    node_labels; /* N optional integer labels for nodes */
    char**  layer_names; /* L optional string names for layers */
} TemporalMultilayerNetwork;

/* ================================================================
 * L1: Temporal Path Definition
 * ================================================================ */

/* A single hop in a temporal path: (node, layer, time) triple */
typedef struct {
    int node;    /* node index */
    int layer;   /* layer index */
    int time;    /* snapshot index */
} TemporalNode;

/* A temporal path: sequence of TemporalNode hops.
 * Edges can be:
 *   - Intra-layer: same layer, same time, different nodes with edge
 *   - Inter-layer: same time, different layers, same node (diagonal coupling)
 *   - Temporal: same layer, same node, consecutive times */
typedef struct {
    TemporalNode* hops;      /* array of nodes visited */
    int           length;    /* number of hops in the path */
    int           capacity;  /* allocated capacity */
    double        total_weight;  /* cumulative edge weight */
} TemporalPath;

/* ================================================================
 * L2: Temporal Path Types
 * ================================================================ */

typedef enum {
    TP_EARLIEST_ARRIVAL,  /* minimize arrival time, given start time */
    TP_FASTEST,           /* minimize total travel duration */
    TP_SHORTEST,          /* minimize number of hops */
    TP_MIN_WEIGHT         /* minimize sum of edge weights */
} TemporalPathObjective;

/* ================================================================
 * L1: Network Construction & Destruction
 * ================================================================ */

/* Allocate a new empty temporal multilayer network.
 * T: number of time slices, L: layers, N: nodes per layer */
TemporalMultilayerNetwork* tmn_create(int T, int L, int N);

/* Free all memory associated with a network */
void tmn_destroy(TemporalMultilayerNetwork* net);

/* Set the name of layer α */
void tmn_set_layer_name(TemporalMultilayerNetwork* net, int alpha,
                        const char* name);

/* Set coupling mode for all snapshots */
void tmn_set_coupling_mode(TemporalMultilayerNetwork* net, int mode);

/* ================================================================
 * L1: Edge Operations
 * ================================================================ */

/* Add intra-layer edge: (i, j) in layer α at time t with weight w */
int tmn_add_intralayer_edge(TemporalMultilayerNetwork* net,
                            int t, int alpha, int i, int j, double w);

/* Add inter-layer edge: node i in layer α → node j in layer β at time t.
 * For node-aligned (diagonal coupling), typically i == j, weight = coupling strength p. */
int tmn_add_interlayer_edge(TemporalMultilayerNetwork* net,
                            int t, int alpha, int beta, int i, int j, double w);

/* Remove an intra-layer edge (set weight to 0) */
int tmn_remove_intralayer_edge(TemporalMultilayerNetwork* net,
                               int t, int alpha, int i, int j);

/* Get edge weight w_{ij}^{α}(t) */
double tmn_get_intralayer_weight(const TemporalMultilayerNetwork* net,
                                 int t, int alpha, int i, int j);

/* Get inter-layer coupling weight */
double tmn_get_interlayer_weight(const TemporalMultilayerNetwork* net,
                                 int t, int alpha, int beta, int i, int j);

/* ================================================================
 * L1: Network Query Operations
 * ================================================================ */

/* Degree of node i in layer α at time t (intra-layer edges only) */
double tmn_intralayer_degree(const TemporalMultilayerNetwork* net,
                             int t, int alpha, int i);

/* Total degree of node i across all layers at time t */
double tmn_aggregate_degree(const TemporalMultilayerNetwork* net,
                            int t, int i);

/* Number of edges in layer α at time t */
int tmn_layer_edge_count(const TemporalMultilayerNetwork* net,
                         int t, int alpha);

/* Total edges across all layers at time t */
int tmn_snapshot_edge_count(const TemporalMultilayerNetwork* net, int t);

/* ================================================================
 * L1: Snapshot Operations
 * ================================================================ */

/* Copy snapshot from src to dst network at time t_dst */
int tmn_copy_snapshot(TemporalMultilayerNetwork* dst, int t_dst,
                      const TemporalMultilayerNetwork* src, int t_src);

/* Aggregate layers in a snapshot into a single weighted adjacency.
 * out_adj: N×N pre-allocated buffer, filled with sum over layers. */
void tmn_aggregate_layers(const TemporalMultilayerNetwork* net, int t,
                          double* out_adj);

/* ================================================================
 * L1: I/O and Utility
 * ================================================================ */

/* Print summary statistics for the network */
void tmn_print_summary(const TemporalMultilayerNetwork* net);

/* Print adjacency for layer α at time t */
void tmn_print_layer(const TemporalMultilayerNetwork* net, int t, int alpha);

/* Validate network invariants (non-negative weights, consistent dimensions) */
int tmn_validate(const TemporalMultilayerNetwork* net);

/* ================================================================
 * L2: Temporal Path Operations
 * ================================================================ */

/* Initialize an empty temporal path */
TemporalPath* tp_create(int capacity);

/* Free a temporal path */
void tp_destroy(TemporalPath* path);

/* Append a hop to the path. Returns 0 on success, -1 if full. */
int tp_append_hop(TemporalPath* path, int node, int layer, int time);

/* Validate that a path respects temporal ordering:
 * time must be non-decreasing, and each hop must be reachable.
 * Returns 1 if valid, 0 otherwise. */
int tp_validate(const TemporalPath* path,
                const TemporalMultilayerNetwork* net);

/* Print a temporal path */
void tp_print(const TemporalPath* path);

/* ================================================================
 * L3: Tensorial Index Mapping
 * ================================================================ */

/* Map (layer α, node i, layer β, node j, time t) to a linear index
 * in the 5D adjacency tensor (for layer-disjoint representation).
 *              A_{βj}^{αi}(t)
 * Layout: time major, then layer pair, then node pair. */
size_t tmn_tensor_index_5d(const TemporalMultilayerNetwork* net,
                           int t, int alpha, int i, int beta, int j);

/* Map (layer, node) pair to flattened supra-node index.
 * supra_node = alpha * N + i */
int tmn_supra_node(const TemporalMultilayerNetwork* net,
                   int alpha, int i);

/* Map supra-node index back to (layer, node) pair */
void tmn_from_supra_node(const TemporalMultilayerNetwork* net,
                         int supra, int* alpha, int* i);

/* ================================================================
 * L3: Network Metrics
 * ================================================================ */

/* Density of layer α across time (average of per-snapshot densities) */
double tmn_layer_temporal_density(const TemporalMultilayerNetwork* net,
                                  int alpha);

/* Edge overlap between layers α and β at time t.
 * Jaccard index on edge sets. */
double tmn_layer_edge_overlap(const TemporalMultilayerNetwork* net,
                              int t, int alpha, int beta);

/* Activity: fraction of possible edges that ever become active
 * in layer α across all time. */
double tmn_layer_activity_rate(const TemporalMultilayerNetwork* net,
                               int alpha);

/* Edge persistence: fraction of edges present at t that are also present at t+1 */
double tmn_edge_persistence(const TemporalMultilayerNetwork* net,
                            int t, int alpha);

#endif /* TEMPORAL_MULTILAYER_H */
