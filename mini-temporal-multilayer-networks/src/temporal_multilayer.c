/*
 * temporal_multilayer.c — Core Implementation of Temporal Multilayer Networks
 *
 * Implements: creation, destruction, edge operations, snapshots,
 *             validation, aggregation, metrics, I/O.
 *
 * Each function maps to at least one knowledge point in L1-L3.
 */

#include "temporal_multilayer.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================
 * L1: Network Construction & Destruction
 * ================================================================ */

TemporalMultilayerNetwork* tmn_create(int T, int L, int N) {
    if (T <= 0 || L <= 0 || N <= 0) return NULL;

    TemporalMultilayerNetwork* net =
        (TemporalMultilayerNetwork*)malloc(sizeof(TemporalMultilayerNetwork));
    if (!net) return NULL;

    net->T = T;
    net->L = L;
    net->N = N;

    /* Allocate snapshot array */
    net->snaps = (TMSnapshot*)calloc((size_t)T, sizeof(TMSnapshot));
    if (!net->snaps) { free(net); return NULL; }

    /* Initialize each snapshot */
    for (int t = 0; t < T; t++) {
        net->snaps[t].t = t;
        net->snaps[t].timestamp = (double)t;
        net->snaps[t].L = L;
        net->snaps[t].N = N;
        net->snaps[t].coupling_mode = 0; /* default: diagonal coupling */

        /* Allocate layers */
        net->snaps[t].layers =
            (TMLayerAdjacency*)calloc((size_t)L, sizeof(TMLayerAdjacency));
        if (!net->snaps[t].layers) {
            /* Rollback: free previous snapshots */
            for (int tp = 0; tp < t; tp++) {
                for (int a = 0; a < L; a++)
                    free(net->snaps[tp].layers[a].adj);
                free(net->snaps[tp].layers);
                free(net->snaps[tp].coupling);
            }
            free(net->snaps);
            free(net);
            return NULL;
        }

        /* Allocate each layer's adjacency */
        for (int a = 0; a < L; a++) {
            net->snaps[t].layers[a].N = N;
            net->snaps[t].layers[a].layer_id = a;
            net->snaps[t].layers[a].t = t;
            net->snaps[t].layers[a].adj =
                (double*)calloc((size_t)(N * N), sizeof(double));
            if (!net->snaps[t].layers[a].adj) {
                for (int ap = 0; ap < a; ap++)
                    free(net->snaps[t].layers[ap].adj);
                free(net->snaps[t].layers);
                free(net->snaps[t].coupling);
                for (int tp = 0; tp < t; tp++) {
                    for (int ap = 0; ap < L; ap++)
                        free(net->snaps[tp].layers[ap].adj);
                    free(net->snaps[tp].layers);
                    free(net->snaps[tp].coupling);
                }
                free(net->snaps);
                free(net);
                return NULL;
            }
        }

        /* Allocate inter-layer coupling (L*L matrices, each N×N) */
        net->snaps[t].coupling =
            (double*)calloc((size_t)(L * L * N * N), sizeof(double));
        if (!net->snaps[t].coupling) {
            for (int a = 0; a < L; a++)
                free(net->snaps[t].layers[a].adj);
            free(net->snaps[t].layers);
            for (int tp = 0; tp < t; tp++) {
                for (int ap = 0; ap < L; ap++)
                    free(net->snaps[tp].layers[ap].adj);
                free(net->snaps[tp].layers);
                free(net->snaps[tp].coupling);
            }
            free(net->snaps);
            free(net);
            return NULL;
        }
    }

    /* Node labels and layer names (optional) */
    net->node_labels = (int*)calloc((size_t)N, sizeof(int));
    net->layer_names = (char**)calloc((size_t)L, sizeof(char*));
    if (!net->node_labels || !net->layer_names) {
        free(net->node_labels);
        free(net->layer_names);
        /* Keep going — these are non-critical */
        net->node_labels = NULL;
        net->layer_names = NULL;
    }

    return net;
}

void tmn_destroy(TemporalMultilayerNetwork* net) {
    if (!net) return;
    for (int t = 0; t < net->T; t++) {
        for (int a = 0; a < net->L; a++) {
            free(net->snaps[t].layers[a].adj);
        }
        free(net->snaps[t].layers);
        free(net->snaps[t].coupling);
    }
    free(net->snaps);
    free(net->node_labels);
    if (net->layer_names) {
        for (int a = 0; a < net->L; a++)
            free(net->layer_names[a]);
        free(net->layer_names);
    }
    free(net);
}

void tmn_set_layer_name(TemporalMultilayerNetwork* net, int alpha,
                        const char* name) {
    if (!net || alpha < 0 || alpha >= net->L || !name) return;
    if (net->layer_names) {
        free(net->layer_names[alpha]);
        net->layer_names[alpha] = (char*)malloc(strlen(name) + 1);
        if (net->layer_names[alpha])
            strcpy(net->layer_names[alpha], name);
    }
}

void tmn_set_coupling_mode(TemporalMultilayerNetwork* net, int mode) {
    if (!net || mode < 0 || mode > 2) return;
    for (int t = 0; t < net->T; t++)
        net->snaps[t].coupling_mode = mode;
}

/* ================================================================
 * L1: Edge Operations
 * ================================================================ */

/* Helper: linear index for intra-layer adjacency */
static inline int _adj_idx(int N, int i, int j) {
    return i * N + j;
}

/* Helper: linear index for inter-layer coupling */
static inline int _cpl_idx(int L, int N, int alpha, int beta, int i, int j) {
    return ((alpha * L + beta) * N + i) * N + j;
}

int tmn_add_intralayer_edge(TemporalMultilayerNetwork* net,
                            int t, int alpha, int i, int j, double w) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L ||
        i < 0 || i >= net->N || j < 0 || j >= net->N ||
        w < 0.0) return -1;

    int idx = _adj_idx(net->N, i, j);
    net->snaps[t].layers[alpha].adj[idx] = w;

    /* For undirected networks, also set the symmetric entry */
    if (i != j) {
        int idx_sym = _adj_idx(net->N, j, i);
        net->snaps[t].layers[alpha].adj[idx_sym] = w;
    }
    return 0;
}

int tmn_add_interlayer_edge(TemporalMultilayerNetwork* net,
                            int t, int alpha, int beta,
                            int i, int j, double w) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L ||
        beta < 0 || beta >= net->L ||
        i < 0 || i >= net->N || j < 0 || j >= net->N ||
        w < 0.0) return -1;

    int idx = _cpl_idx(net->L, net->N, alpha, beta, i, j);
    net->snaps[t].coupling[idx] = w;

    /* Symmetric coupling */
    if (alpha != beta || i != j) {
        int idx_sym = _cpl_idx(net->L, net->N, beta, alpha, j, i);
        net->snaps[t].coupling[idx_sym] = w;
    }
    return 0;
}

int tmn_remove_intralayer_edge(TemporalMultilayerNetwork* net,
                               int t, int alpha, int i, int j) {
    return tmn_add_intralayer_edge(net, t, alpha, i, j, 0.0);
}

double tmn_get_intralayer_weight(const TemporalMultilayerNetwork* net,
                                 int t, int alpha, int i, int j) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L ||
        i < 0 || i >= net->N || j < 0 || j >= net->N)
        return -1.0;

    return net->snaps[t].layers[alpha].adj[_adj_idx(net->N, i, j)];
}

double tmn_get_interlayer_weight(const TemporalMultilayerNetwork* net,
                                 int t, int alpha, int beta, int i, int j) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L ||
        beta < 0 || beta >= net->L ||
        i < 0 || i >= net->N || j < 0 || j >= net->N)
        return -1.0;

    return net->snaps[t].coupling[_cpl_idx(net->L, net->N, alpha, beta, i, j)];
}

/* ================================================================
 * L1: Network Query Operations
 * ================================================================ */

double tmn_intralayer_degree(const TemporalMultilayerNetwork* net,
                             int t, int alpha, int i) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L ||
        i < 0 || i >= net->N) return -1.0;

    double deg = 0.0;
    const double* adj = net->snaps[t].layers[alpha].adj;
    for (int j = 0; j < net->N; j++) {
        if (adj[i * net->N + j] > 0.0) deg += 1.0;
    }
    return deg;
}

double tmn_aggregate_degree(const TemporalMultilayerNetwork* net,
                            int t, int i) {
    if (!net || t < 0 || t >= net->T || i < 0 || i >= net->N) return -1.0;

    double deg = 0.0;
    for (int a = 0; a < net->L; a++) {
        deg += tmn_intralayer_degree(net, t, a, i);
    }
    /* Add inter-layer coupling contributions (diagonal only for simplicity) */
    for (int a = 0; a < net->L; a++) {
        for (int b = a + 1; b < net->L; b++) {
            double cw = tmn_get_interlayer_weight(net, t, a, b, i, i);
            if (cw > 0.0) deg += 2.0; /* both directions */
        }
    }
    return deg;
}

int tmn_layer_edge_count(const TemporalMultilayerNetwork* net,
                         int t, int alpha) {
    if (!net || t < 0 || t >= net->T || alpha < 0 || alpha >= net->L)
        return -1;

    int count = 0;
    const double* adj = net->snaps[t].layers[alpha].adj;
    for (int i = 0; i < net->N; i++) {
        for (int j = i + 1; j < net->N; j++) {
            if (adj[i * net->N + j] > 0.0) count++;
        }
    }
    return count;
}

int tmn_snapshot_edge_count(const TemporalMultilayerNetwork* net, int t) {
    if (!net || t < 0 || t >= net->T) return -1;

    int total = 0;
    for (int a = 0; a < net->L; a++) {
        total += tmn_layer_edge_count(net, t, a);
    }
    return total;
}

/* ================================================================
 * L1: Snapshot Operations
 * ================================================================ */

int tmn_copy_snapshot(TemporalMultilayerNetwork* dst, int t_dst,
                      const TemporalMultilayerNetwork* src, int t_src) {
    if (!dst || !src ||
        t_dst < 0 || t_dst >= dst->T ||
        t_src < 0 || t_src >= src->T ||
        dst->L != src->L || dst->N != src->N)
        return -1;

    /* Copy each layer's adjacency */
    for (int a = 0; a < dst->L; a++) {
        memcpy(dst->snaps[t_dst].layers[a].adj,
               src->snaps[t_src].layers[a].adj,
               (size_t)(dst->N * dst->N) * sizeof(double));
    }

    /* Copy inter-layer coupling */
    memcpy(dst->snaps[t_dst].coupling,
           src->snaps[t_src].coupling,
           (size_t)(dst->L * dst->L * dst->N * dst->N) * sizeof(double));

    return 0;
}

void tmn_aggregate_layers(const TemporalMultilayerNetwork* net, int t,
                          double* out_adj) {
    if (!net || t < 0 || t >= net->T || !out_adj) return;

    int N = net->N;
    memset(out_adj, 0, (size_t)(N * N) * sizeof(double));

    for (int a = 0; a < net->L; a++) {
        const double* layer_adj = net->snaps[t].layers[a].adj;
        for (int idx = 0; idx < N * N; idx++) {
            out_adj[idx] += layer_adj[idx];
        }
    }

    /* Include inter-layer coupling as self-loops (diagonal) */
    for (int a = 0; a < net->L; a++) {
        for (int b = a + 1; b < net->L; b++) {
            for (int i = 0; i < N; i++) {
                double cw = tmn_get_interlayer_weight(net, t, a, b, i, i);
                out_adj[i * N + i] += cw;
            }
        }
    }
}

/* ================================================================
 * L1: I/O and Utility
 * ================================================================ */

void tmn_print_summary(const TemporalMultilayerNetwork* net) {
    if (!net) { printf("NULL network\n"); return; }

    printf("Temporal Multilayer Network Summary\n");
    printf("  Time slices (T): %d\n", net->T);
    printf("  Layers (L):      %d\n", net->L);
    printf("  Nodes per layer: %d\n", net->N);
    printf("  Total supra-nodes: %d\n", net->T * net->L * net->N);

    int total_edges = 0;
    for (int t = 0; t < net->T; t++) {
        total_edges += tmn_snapshot_edge_count(net, t);
    }
    printf("  Total intra-layer edges: %d\n", total_edges);

    if (net->layer_names) {
        printf("  Layers:");
        for (int a = 0; a < net->L; a++) {
            printf(" [%d]%s", a,
                   net->layer_names[a] ? net->layer_names[a] : "");
        }
        printf("\n");
    }
    printf("  Coupling mode: %s\n",
           net->snaps[0].coupling_mode == 0 ? "diagonal" :
           net->snaps[0].coupling_mode == 1 ? "categorical" : "none");
}

void tmn_print_layer(const TemporalMultilayerNetwork* net,
                     int t, int alpha) {
    if (!net || t < 0 || t >= net->T || alpha < 0 || alpha >= net->L) return;

    printf("Layer %d at time %d (N=%d):\n", alpha, t, net->N);
    const double* adj = net->snaps[t].layers[alpha].adj;
    for (int i = 0; i < net->N; i++) {
        for (int j = 0; j < net->N; j++) {
            printf("%4.1f ", adj[i * net->N + j]);
        }
        printf("\n");
    }
}

int tmn_validate(const TemporalMultilayerNetwork* net) {
    if (!net) return 0;
    if (net->T <= 0 || net->L <= 0 || net->N <= 0) return 0;
    if (!net->snaps) return 0;

    for (int t = 0; t < net->T; t++) {
        const TMSnapshot* snap = &net->snaps[t];
        if (snap->L != net->L || snap->N != net->N) return 0;
        if (!snap->layers || !snap->coupling) return 0;

        for (int a = 0; a < net->L; a++) {
            if (!snap->layers[a].adj) return 0;

            /* Check non-negative weights */
            for (int idx = 0; idx < net->N * net->N; idx++) {
                if (snap->layers[a].adj[idx] < 0.0) return 0;
            }

            /* Check symmetry (undirected) */
            for (int i = 0; i < net->N; i++) {
                for (int j = i + 1; j < net->N; j++) {
                    double w_ij = snap->layers[a].adj[i * net->N + j];
                    double w_ji = snap->layers[a].adj[j * net->N + i];
                    if (fabs(w_ij - w_ji) > 1e-12) return 0;
                }
            }
        }
    }
    return 1;
}

/* ================================================================
 * L2: Temporal Path Operations
 * ================================================================ */

TemporalPath* tp_create(int capacity) {
    if (capacity <= 0) capacity = 16;
    TemporalPath* path = (TemporalPath*)malloc(sizeof(TemporalPath));
    if (!path) return NULL;
    path->hops = (TemporalNode*)calloc((size_t)capacity, sizeof(TemporalNode));
    if (!path->hops) { free(path); return NULL; }
    path->length = 0;
    path->capacity = capacity;
    path->total_weight = 0.0;
    return path;
}

void tp_destroy(TemporalPath* path) {
    if (!path) return;
    free(path->hops);
    free(path);
}

int tp_append_hop(TemporalPath* path, int node, int layer, int time) {
    if (!path || path->length >= path->capacity) return -1;

    path->hops[path->length].node  = node;
    path->hops[path->length].layer = layer;
    path->hops[path->length].time  = time;
    path->length++;
    return 0;
}

int tp_validate(const TemporalPath* path,
                const TemporalMultilayerNetwork* net) {
    if (!path || !net || path->length < 1) return 0;

    /* Check times are non-decreasing */
    for (int k = 1; k < path->length; k++) {
        if (path->hops[k].time < path->hops[k - 1].time) return 0;
    }

    /* Check each hop is reachable from the previous */
    for (int k = 1; k < path->length; k++) {
        int t_prev = path->hops[k - 1].time;
        int a_prev = path->hops[k - 1].layer;
        int i_prev = path->hops[k - 1].node;
        int t_curr = path->hops[k].time;
        int a_curr = path->hops[k].layer;
        int j_curr = path->hops[k].node;

        if (t_curr == t_prev) {
            /* Same-time hop: must be intra-layer or inter-layer edge */
            if (a_curr == a_prev) {
                /* Intra-layer: check adjacency */
                double w = tmn_get_intralayer_weight(net, t_curr, a_curr,
                                                      i_prev, j_curr);
                if (w <= 0.0) return 0;
            } else {
                /* Inter-layer coupling */
                double w = tmn_get_interlayer_weight(net, t_curr,
                                                      a_prev, a_curr,
                                                      i_prev, j_curr);
                if (w <= 0.0) return 0;
            }
        } else {
            /* Temporal hop: must be same layer, same node */
            if (a_curr != a_prev || i_prev != j_curr) return 0;
        }
    }
    return 1;
}

void tp_print(const TemporalPath* path) {
    if (!path || path->length == 0) { printf("(empty path)\n"); return; }

    printf("Temporal path (%d hops, weight=%.3f):\n",
           path->length, path->total_weight);
    for (int k = 0; k < path->length; k++) {
        printf("  [t=%d, L=%d, N=%d]", path->hops[k].time,
               path->hops[k].layer, path->hops[k].node);
        if (k < path->length - 1) {
            if (path->hops[k+1].time == path->hops[k].time &&
                path->hops[k+1].layer != path->hops[k].layer)
                printf(" → (inter-layer)");
            else if (path->hops[k+1].time > path->hops[k].time)
                printf(" → (temporal jump t=%d→%d)",
                       path->hops[k].time, path->hops[k+1].time);
            else
                printf(" → (intra-layer)");
        }
        printf("\n");
    }
}

/* ================================================================
 * L3: Tensorial Index Mapping
 * ================================================================ */

size_t tmn_tensor_index_5d(const TemporalMultilayerNetwork* net,
                           int t, int alpha, int i, int beta, int j) {
    /* Layout: time-major, then (alpha,beta) layer pair, then (i,j) node pair */
    size_t idx = (size_t)t;
    idx = idx * (size_t)(net->L) + (size_t)alpha;
    idx = idx * (size_t)(net->N) + (size_t)i;
    idx = idx * (size_t)(net->L) + (size_t)beta;
    idx = idx * (size_t)(net->N) + (size_t)j;
    return idx;
}

int tmn_supra_node(const TemporalMultilayerNetwork* net,
                   int alpha, int i) {
    if (!net || alpha < 0 || alpha >= net->L || i < 0 || i >= net->N)
        return -1;
    return alpha * net->N + i;
}

void tmn_from_supra_node(const TemporalMultilayerNetwork* net,
                         int supra, int* alpha, int* i) {
    if (!net || !alpha || !i || supra < 0 || supra >= net->L * net->N) {
        if (alpha) *alpha = -1;
        if (i) *i = -1;
        return;
    }
    *alpha = supra / net->N;
    *i = supra % net->N;
}

/* ================================================================
 * L3: Network Metrics
 * ================================================================ */

double tmn_layer_temporal_density(const TemporalMultilayerNetwork* net,
                                  int alpha) {
    if (!net || alpha < 0 || alpha >= net->L || net->T == 0) return -1.0;

    int N = net->N;
    double max_edges_per_snap = (double)(N * (N - 1)) / 2.0;
    double total_density = 0.0;

    for (int t = 0; t < net->T; t++) {
        int edges = tmn_layer_edge_count(net, t, alpha);
        total_density += (max_edges_per_snap > 0)
                         ? (double)edges / max_edges_per_snap : 0.0;
    }
    return total_density / (double)net->T;
}

double tmn_layer_edge_overlap(const TemporalMultilayerNetwork* net,
                              int t, int alpha, int beta) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L || beta < 0 || beta >= net->L)
        return -1.0;

    int N = net->N;
    int intersect = 0, union_edges = 0;

    const double* adj_a = net->snaps[t].layers[alpha].adj;
    const double* adj_b = net->snaps[t].layers[beta].adj;

    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            int a_has = (adj_a[i * N + j] > 0.0) ? 1 : 0;
            int b_has = (adj_b[i * N + j] > 0.0) ? 1 : 0;
            if (a_has && b_has) intersect++;
            if (a_has || b_has) union_edges++;
        }
    }
    return (union_edges > 0) ? (double)intersect / (double)union_edges : 0.0;
}

double tmn_layer_activity_rate(const TemporalMultilayerNetwork* net,
                               int alpha) {
    if (!net || alpha < 0 || alpha >= net->L) return -1.0;

    int N = net->N;
    int max_possible = N * (N - 1) / 2;
    int* ever_active = (int*)calloc((size_t)max_possible, sizeof(int));
    if (!ever_active) return -1.0;

    /* Index edges consistently */
    for (int t = 0; t < net->T; t++) {
        const double* adj = net->snaps[t].layers[alpha].adj;
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                if (adj[i * N + j] > 0.0) {
                    /* Canonical edge index */
                    int eidx = i * (N - 1) - i * (i - 1) / 2 + (j - i - 1);
                    if (eidx >= 0 && eidx < max_possible)
                        ever_active[eidx] = 1;
                }
            }
        }
    }

    int active_count = 0;
    for (int e = 0; e < max_possible; e++) {
        if (ever_active[e]) active_count++;
    }
    free(ever_active);

    return (double)active_count / (double)max_possible;
}

double tmn_edge_persistence(const TemporalMultilayerNetwork* net,
                            int t, int alpha) {
    if (!net || t < 0 || t >= net->T - 1 || alpha < 0 || alpha >= net->L)
        return -1.0;

    int N = net->N;
    int both_present = 0, present_at_t = 0;

    const double* adj_t   = net->snaps[t].layers[alpha].adj;
    const double* adj_tp1 = net->snaps[t + 1].layers[alpha].adj;

    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            int idx = i * N + j;
            if (adj_t[idx] > 0.0) {
                present_at_t++;
                if (adj_tp1[idx] > 0.0) both_present++;
            }
        }
    }
    return (present_at_t > 0) ? (double)both_present / (double)present_at_t : 0.0;
}
