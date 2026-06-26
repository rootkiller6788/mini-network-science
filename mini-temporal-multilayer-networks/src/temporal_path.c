/*
 * temporal_path.c — Temporal Path Algorithms on Multilayer Networks
 *
 * L5 Implementations:
 *   - Earliest Arrival Time (EAT) via label-setting
 *   - Fastest Path via EAT + backtracking
 *   - Shortest Hop Count via BFS on time-expanded graph
 *   - Minimum Weight via Dijkstra on time-expanded graph
 *   - Temporal motif counting (triangles, 2-edge patterns)
 *   - Burstiness analysis
 *
 * References: see temporal_path.h
 */

#include "temporal_path.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include <limits.h>

/* ================================================================
 * L5: Reachability — BFS on Time-Expanded Graph
 * ================================================================ */

/* Internal structure for BFS/Dijkstra queue */
typedef struct {
    int sup_node;   /* flattened supra-node index: layer*N + node */
    int t;          /* time */
    double arrival;  /* arrival time for EAT; cost for weighted */
} SearchState;

typedef struct {
    SearchState* data;
    int head, tail, capacity;
} SearchQueue;

static SearchQueue* _q_create(int cap) {
    SearchQueue* q = (SearchQueue*)malloc(sizeof(SearchQueue));
    q->data = (SearchState*)calloc((size_t)cap, sizeof(SearchState));
    q->head = q->tail = 0;
    q->capacity = cap;
    return q;
}

static void _q_destroy(SearchQueue* q) {
    if (q) { free(q->data); free(q); }
}

static int _q_empty(SearchQueue* q) { return q->head == q->tail; }

static void _q_push(SearchQueue* q, int sup_node, int t, double arrival) {
    if (q->tail >= q->capacity) return;
    q->data[q->tail].sup_node = sup_node;
    q->data[q->tail].t = t;
    q->data[q->tail].arrival = arrival;
    q->tail++;
}

static SearchState _q_pop(SearchQueue* q) {
    SearchState s = { -1, -1, -1.0 };
    if (q->head < q->tail) {
        s = q->data[q->head];
        q->head++;
    }
    return s;
}

int tp_is_reachable(const TemporalMultilayerNetwork* net,
                    int t_start, int alpha, int i,
                    int beta, int j,
                    TemporalPath* path_out) {
    if (!net || t_start < 0 || t_start >= net->T ||
        alpha < 0 || alpha >= net->L || i < 0 || i >= net->N ||
        beta < 0 || beta >= net->L || j < 0 || j >= net->N)
        return 0;

    int LN = net->L * net->N;
    int* visited = (int*)calloc((size_t)(LN * (net->T)), sizeof(int));
    int* prev_sup = (int*)malloc((size_t)(LN * (net->T)) * sizeof(int));
    double* arrival = (double*)malloc((size_t)(LN * (net->T)) * sizeof(double));
    if (!visited || !prev_sup || !arrival) {
        free(visited); free(prev_sup); free(arrival); return 0;
    }
    for (int k = 0; k < LN * net->T; k++) {
        prev_sup[k] = -1;
        arrival[k] = DBL_MAX;
    }

    SearchQueue* q = _q_create(LN * (net->T - t_start + 1) * 4);
    if (!q) { free(visited); free(prev_sup); free(arrival); return 0; }

    int start_sup = alpha * net->N + i;
    _q_push(q, start_sup, t_start, (double)t_start);
    arrival[start_sup * net->T + t_start] = (double)t_start;

    int found = 0;
    int target_sup = beta * net->N + j;
    int found_t = -1;

    while (!_q_empty(q)) {
        SearchState cur = _q_pop(q);
        int cur_idx = cur.sup_node * net->T + cur.t;

        if (visited[cur_idx]) continue;
        visited[cur_idx] = 1;

        /* Check if we reached the target */
        if (cur.sup_node == target_sup) {
            found = 1;
            found_t = cur.t;
            break;
        }

        int cur_layer = cur.sup_node / net->N;
        int cur_node  = cur.sup_node % net->N;

        /* Intra-layer transitions at same time */
        if (cur.t < net->T) {
            const double* adj = net->snaps[cur.t].layers[cur_layer].adj;
            for (int nb = 0; nb < net->N; nb++) {
                if (nb == cur_node) continue;
                if (adj[cur_node * net->N + nb] > 0.0) {
                    int nb_sup = cur_layer * net->N + nb;
                    int nb_idx = nb_sup * net->T + cur.t;
                    if (!visited[nb_idx] && arrival[nb_idx] > (double)cur.t) {
                        arrival[nb_idx] = (double)cur.t;
                        prev_sup[nb_idx] = cur.sup_node;
                        _q_push(q, nb_sup, cur.t, (double)cur.t);
                    }
                }
            }

            /* Inter-layer transitions at same time (coupling) */
            for (int lb = 0; lb < net->L; lb++) {
                if (lb == cur_layer) continue;
                double cw = net->snaps[cur.t].coupling[
                    ((cur_layer * net->L + lb) * net->N + cur_node) * net->N + cur_node];
                if (cw > 0.0) {
                    int nb_sup = lb * net->N + cur_node;
                    int nb_idx = nb_sup * net->T + cur.t;
                    if (!visited[nb_idx] && arrival[nb_idx] > (double)cur.t) {
                        arrival[nb_idx] = (double)cur.t;
                        prev_sup[nb_idx] = cur.sup_node;
                        _q_push(q, nb_sup, cur.t, (double)cur.t);
                    }
                }
            }
        }

        /* Temporal transition: same layer, same node, next time */
        if (cur.t + 1 < net->T) {
            int next_sup = cur.sup_node;
            int next_idx = next_sup * net->T + (cur.t + 1);
            if (!visited[next_idx] && arrival[next_idx] > (double)(cur.t + 1)) {
                arrival[next_idx] = (double)(cur.t + 1);
                prev_sup[next_idx] = cur.sup_node;
                _q_push(q, next_sup, cur.t + 1, (double)(cur.t + 1));
            }
        }
    }

    _q_destroy(q);

    /* Reconstruct path if requested */
    if (found && path_out) {
        /* Count path length */
        int len = 0;
        int s = target_sup;
        int tt = found_t;
        while (s != start_sup || tt != t_start) {
            len++;
            int idx = s * net->T + tt;
            int prev = prev_sup[idx];
            if (prev < 0) break;
            /* Determine if same time */
            int prev_t = tt;
            /* Find which time gave this predecessor */
            for (int pt = 0; pt <= tt; pt++) {
                if (arrival[prev * net->T + pt] <= (double)tt &&
                    prev_sup[s * net->T + tt] == prev) {
                    prev_t = pt;
                    break;
                }
            }
            s = prev;
            tt = prev_t;
        }
        /* Adjust path capacity */
        if (len + 1 > path_out->capacity) len = path_out->capacity - 1;

        /* Reconstruct by walking backward then reversing */
        int* rev_sup = (int*)malloc((size_t)(len + 1) * sizeof(int));
        int* rev_t   = (int*)malloc((size_t)(len + 1) * sizeof(int));
        if (rev_sup && rev_t) {
            int pos = len;
            rev_sup[pos] = target_sup;
            rev_t[pos] = found_t;
            s = target_sup;
            tt = found_t;
            for (int k = len - 1; k >= 0; k--) {
                int idx = s * net->T + tt;
                s = prev_sup[idx];
                /* Find time of predecessor */
                int pt = tt;
                for (int ptt = 0; ptt <= tt; ptt++) {
                    int pid = s * net->T + ptt;
                    if (arrival[pid] <= (double)tt &&
                        visited[pid]) {
                        pt = ptt;
                        break;
                    }
                }
                tt = pt;
                rev_sup[k] = s;
                rev_t[k] = tt;
            }

            path_out->length = 0;
            for (int k = 0; k <= len; k++) {
                int layer = rev_sup[k] / net->N;
                int node  = rev_sup[k] % net->N;
                if (path_out->length < path_out->capacity)
                    tp_append_hop(path_out, node, layer, rev_t[k]);
            }
            free(rev_sup);
            free(rev_t);
        }
    }

    free(visited); free(prev_sup); free(arrival);
    return found;
}

int tp_reachable_set(const TemporalMultilayerNetwork* net,
                     int t_start, int alpha, int i,
                     int* reachable, double* earliest_time) {
    if (!net || !reachable || !earliest_time ||
        t_start < 0 || t_start >= net->T ||
        alpha < 0 || alpha >= net->L || i < 0 || i >= net->N)
        return -1;

    for (int k = 0; k < net->N; k++) {
        reachable[k] = 0;
        earliest_time[k] = DBL_MAX;
    }

    /* Use BFS to find earliest arrival times */
    int LN = net->L * net->N;
    int* visited_all = (int*)calloc((size_t)(LN * (net->T + 1)), sizeof(int));
    if (!visited_all) return -1;

    SearchQueue* q = _q_create(LN * (net->T + 1) * 2);
    int start_sup = alpha * net->N + i;
    _q_push(q, start_sup, t_start, (double)t_start);

    while (!_q_empty(q)) {
        SearchState cur = _q_pop(q);
        int idx = cur.sup_node * net->T + cur.t;
        if (visited_all[idx]) continue;
        visited_all[idx] = 1;

        int node = cur.sup_node % net->N;
        if (cur.arrival < earliest_time[node]) {
            earliest_time[node] = cur.arrival;
            reachable[node] = 1;
        }

        int cur_layer = cur.sup_node / net->N;

        if (cur.t < net->T) {
            /* Intra-layer */
            const double* adj = net->snaps[cur.t].layers[cur_layer].adj;
            for (int nb = 0; nb < net->N; nb++) {
                if (adj[node * net->N + nb] > 0.0) {
                    int nb_sup = cur_layer * net->N + nb;
                    int nb_idx = nb_sup * net->T + cur.t;
                    if (!visited_all[nb_idx]) {
                        _q_push(q, nb_sup, cur.t, cur.arrival);
                    }
                }
            }
            /* Inter-layer */
            for (int lb = 0; lb < net->L; lb++) {
                double cw = net->snaps[cur.t].coupling[
                    ((cur_layer * net->L + lb) * net->N + node) * net->N + node];
                if (lb != cur_layer && cw > 0.0) {
                    int nb_sup = lb * net->N + node;
                    int nb_idx = nb_sup * net->T + cur.t;
                    if (!visited_all[nb_idx]) {
                        _q_push(q, nb_sup, cur.t, cur.arrival);
                    }
                }
            }
        }

        /* Temporal */
        if (cur.t + 1 < net->T) {
            int next_idx = cur.sup_node * net->T + (cur.t + 1);
            if (!visited_all[next_idx]) {
                _q_push(q, cur.sup_node, cur.t + 1, cur.arrival + 1.0);
            }
        }
    }

    _q_destroy(q);
    free(visited_all);

    int count = 0;
    for (int k = 0; k < net->N; k++)
        if (reachable[k]) count++;
    return count;
}

/* ================================================================
 * L5: Earliest Arrival Path
 * ================================================================ */

int tp_earliest_arrival(const TemporalMultilayerNetwork* net,
                        int t_start, int alpha, int i,
                        int beta, int j,
                        TemporalPath* path_out) {
    /* Reuses reachability with earliest-time tracking.
     * tp_is_reachable returns 1 on success, 0 on failure.
     * Convert to 0=success, -1=failure convention. */
    int found = tp_is_reachable(net, t_start, alpha, i, beta, j, path_out);
    return found ? 0 : -1;
}

/* ================================================================
 * L5: Shortest Hop Path
 * ================================================================ */

int tp_shortest_hops(const TemporalMultilayerNetwork* net,
                     int t_start, int alpha, int i,
                     int beta, int j,
                     TemporalPath* path_out) {
    if (!net || t_start < 0 || t_start >= net->T ||
        alpha < 0 || alpha >= net->L || i < 0 || i >= net->N ||
        beta < 0 || beta >= net->L || j < 0 || j >= net->N)
        return -1;

    int LN = net->L * net->N;
    int total_states = LN * net->T;
    int* dist = (int*)malloc((size_t)total_states * sizeof(int));
    int* prev_state = (int*)malloc((size_t)total_states * sizeof(int));
    if (!dist || !prev_state) {
        free(dist); free(prev_state); return -1;
    }
    for (int k = 0; k < total_states; k++) { dist[k] = INT_MAX; prev_state[k] = -1; }

    SearchQueue* q = _q_create(total_states * 2);
    int start_sup = alpha * net->N + i;
    int start_idx = start_sup * net->T + t_start;
    dist[start_idx] = 0;
    _q_push(q, start_sup, t_start, 0.0);

    int target_sup = beta * net->N + j;
    int found_dist = INT_MAX;

    while (!_q_empty(q)) {
        SearchState cur = _q_pop(q);
        int cur_idx = cur.sup_node * net->T + cur.t;
        int cur_d = dist[cur_idx];

        if (cur.sup_node == target_sup && cur_d < found_dist) {
            found_dist = cur_d;
        }

        if (cur_d >= found_dist) continue; /* prune */

        int cur_layer = cur.sup_node / net->N;
        int cur_node  = cur.sup_node % net->N;

        /* Intra-layer edges at same time: cost 1 */
        if (cur.t < net->T) {
            const double* adj = net->snaps[cur.t].layers[cur_layer].adj;
            for (int nb = 0; nb < net->N; nb++) {
                if (nb != cur_node && adj[cur_node * net->N + nb] > 0.0) {
                    int nb_sup = cur_layer * net->N + nb;
                    int nb_idx = nb_sup * net->T + cur.t;
                    if (dist[nb_idx] > cur_d + 1) {
                        dist[nb_idx] = cur_d + 1;
                        prev_state[nb_idx] = cur_idx;
                        _q_push(q, nb_sup, cur.t, (double)(cur_d + 1));
                    }
                }
            }

            /* Inter-layer: cost 1 */
            for (int lb = 0; lb < net->L; lb++) {
                if (lb == cur_layer) continue;
                double cw = net->snaps[cur.t].coupling[
                    ((cur_layer * net->L + lb) * net->N + cur_node) * net->N + cur_node];
                if (cw > 0.0) {
                    int nb_sup = lb * net->N + cur_node;
                    int nb_idx = nb_sup * net->T + cur.t;
                    if (dist[nb_idx] > cur_d + 1) {
                        dist[nb_idx] = cur_d + 1;
                        prev_state[nb_idx] = cur_idx;
                        _q_push(q, nb_sup, cur.t, (double)(cur_d + 1));
                    }
                }
            }
        }

        /* Temporal: cost 1 for waiting one time unit */
        if (cur.t + 1 < net->T) {
            int next_idx = cur.sup_node * net->T + (cur.t + 1);
            if (dist[next_idx] > cur_d + 1) {
                dist[next_idx] = cur_d + 1;
                prev_state[next_idx] = cur_idx;
                _q_push(q, cur.sup_node, cur.t + 1, (double)(cur_d + 1));
            }
        }
    }
    _q_destroy(q);

    if (found_dist == INT_MAX) { free(dist); free(prev_state); return -1; }

    /* Reconstruct path */
    if (path_out) {
        /* Find the target state with minimal distance */
        int best_t = -1, best_d = INT_MAX;
        for (int tt = 0; tt < net->T; tt++) {
            int tidx = target_sup * net->T + tt;
            if (dist[tidx] < best_d) { best_d = dist[tidx]; best_t = tt; }
        }

        /* Walk backward */
        int steps = best_d;
        int* rev_sup = (int*)malloc((size_t)(steps + 1) * sizeof(int));
        int* rev_t   = (int*)malloc((size_t)(steps + 1) * sizeof(int));
        if (rev_sup && rev_t) {
            int cur_s = target_sup, cur_t = best_t;
            for (int k = steps; k >= 0; k--) {
                rev_sup[k] = cur_s;
                rev_t[k] = cur_t;
                int idx = cur_s * net->T + cur_t;
                if (prev_state[idx] >= 0) {
                    cur_s = prev_state[idx] / net->T;
                    cur_t = prev_state[idx] % net->T;
                }
            }
            path_out->length = 0;
            path_out->total_weight = (double)found_dist;
            for (int k = 0; k <= steps && path_out->length < path_out->capacity; k++) {
                tp_append_hop(path_out, rev_sup[k] % net->N,
                              rev_sup[k] / net->N, rev_t[k]);
            }
            free(rev_sup); free(rev_t);
        }
    }

    free(dist); free(prev_state);
    return found_dist;
}

/* ================================================================
 * L5: Minimum-Weight Temporal Path
 * ================================================================ */

int tp_min_weight(const TemporalMultilayerNetwork* net,
                  int t_start, int alpha, int i,
                  int beta, int j,
                  int cost_mode,
                  TemporalPath* path_out) {
    if (!net || t_start < 0 || t_start >= net->T ||
        alpha < 0 || alpha >= net->L || i < 0 || i >= net->N ||
        beta < 0 || beta >= net->L || j < 0 || j >= net->N)
        return -1;

    int LN = net->L * net->N;
    int total_states = LN * net->T;
    double* cost = (double*)malloc((size_t)total_states * sizeof(double));
    int* prev_state = (int*)malloc((size_t)total_states * sizeof(int));
    int* visited = (int*)calloc((size_t)total_states, sizeof(int));
    if (!cost || !prev_state || !visited) {
        free(cost); free(prev_state); free(visited); return -1;
    }
    for (int k = 0; k < total_states; k++) cost[k] = DBL_MAX;

    int start_sup = alpha * net->N + i;
    int start_idx = start_sup * net->T + t_start;
    cost[start_idx] = 0.0;

    int target_sup = beta * net->N + j;

    /* Simple Dijkstra on the state graph (not heap-optimized; acceptable for
     * moderate T*L*N since each state has O(L*N) outgoing edges). */
    for (int iter = 0; iter < total_states; iter++) {
        /* Find unvisited minimum */
        double min_cost = DBL_MAX;
        int min_idx = -1;
        for (int k = 0; k < total_states; k++) {
            if (!visited[k] && cost[k] < min_cost) {
                min_cost = cost[k];
                min_idx = k;
            }
        }
        if (min_idx < 0) break;
        visited[min_idx] = 1;

        int cur_sup = min_idx / net->T;
        int cur_t   = min_idx % net->T;

        if (cur_sup == target_sup) break; /* early exit */

        int cur_layer = cur_sup / net->N;
        int cur_node  = cur_sup % net->N;

        if (cur_t < net->T) {
            const double* adj = net->snaps[cur_t].layers[cur_layer].adj;
            for (int nb = 0; nb < net->N; nb++) {
                if (nb == cur_node) continue;
                double w = adj[cur_node * net->N + nb];
                if (w > 0.0) {
                    double edge_cost = (cost_mode == 0) ? 1.0 :
                                       (cost_mode == 1) ? 1.0 / w : w;
                    int nb_idx = (cur_layer * net->N + nb) * net->T + cur_t;
                    double new_cost = cost[min_idx] + edge_cost;
                    if (new_cost < cost[nb_idx]) {
                        cost[nb_idx] = new_cost;
                        prev_state[nb_idx] = min_idx;
                    }
                }
            }

            for (int lb = 0; lb < net->L; lb++) {
                if (lb == cur_layer) continue;
                double cw = net->snaps[cur_t].coupling[
                    ((cur_layer * net->L + lb) * net->N + cur_node) * net->N + cur_node];
                if (cw > 0.0) {
                    double edge_cost = (cost_mode == 0) ? 1.0 :
                                       (cost_mode == 1) ? 1.0 / cw : cw;
                    int nb_idx = (lb * net->N + cur_node) * net->T + cur_t;
                    double new_cost = cost[min_idx] + edge_cost;
                    if (new_cost < cost[nb_idx]) {
                        cost[nb_idx] = new_cost;
                        prev_state[nb_idx] = min_idx;
                    }
                }
            }
        }

        /* Temporal: waiting cost proportional to cost_mode */
        if (cur_t + 1 < net->T) {
            double wait_cost = (cost_mode == 0) ? 1.0 :
                               (cost_mode == 2) ? 1.0 : 0.1;
            int next_idx = cur_sup * net->T + (cur_t + 1);
            double new_cost = cost[min_idx] + wait_cost;
            if (new_cost < cost[next_idx]) {
                cost[next_idx] = new_cost;
                prev_state[next_idx] = min_idx;
            }
        }
    }

    /* Find best arrival */
    double best_cost = DBL_MAX;
    int best_t = -1;
    for (int tt = 0; tt < net->T; tt++) {
        int tidx = target_sup * net->T + tt;
        if (cost[tidx] < best_cost) { best_cost = cost[tidx]; best_t = tt; }
    }

    if (best_cost >= DBL_MAX / 2.0) {
        free(cost); free(prev_state); free(visited); return -1;
    }

    if (path_out) {
        /* Walk back and reconstruct */
        int cur_s = target_sup, cur_t = best_t;
        int max_steps = LN * net->T;
        int* rev_sup = (int*)malloc((size_t)max_steps * sizeof(int));
        int* rev_t   = (int*)malloc((size_t)max_steps * sizeof(int));
        if (rev_sup && rev_t) {
            int steps = 0;
            rev_sup[steps] = cur_s;
            rev_t[steps] = cur_t;
            while (cur_s != start_sup || cur_t != t_start) {
                int idx = cur_s * net->T + cur_t;
                int prev = prev_state[idx];
                if (prev < 0) break;
                cur_s = prev / net->T;
                cur_t = prev % net->T;
                steps++;
                if (steps >= max_steps) break;
                rev_sup[steps] = cur_s;
                rev_t[steps] = cur_t;
            }
            path_out->length = 0;
            path_out->total_weight = best_cost;
            for (int k = steps; k >= 0 && path_out->length < path_out->capacity; k--) {
                tp_append_hop(path_out, rev_sup[k] % net->N,
                              rev_sup[k] / net->N, rev_t[k]);
            }
            free(rev_sup); free(rev_t);
        }
    }

    free(cost); free(prev_state); free(visited);
    return 0;
}

/* ================================================================
 * L5: Fastest Path
 * ================================================================ */

int tp_fastest(const TemporalMultilayerNetwork* net,
               int t_start, int alpha, int i,
               int beta, int j,
               TemporalPath* path_out) {
    /* Fastest = minimize (arrival_time - departure_time) = minimize arrival */
    /* Equivalent to earliest arrival, which tp_earliest_arrival computes */
    int found = tp_is_reachable(net, t_start, alpha, i, beta, j, path_out);
    return found ? 0 : -1;
}

/* ================================================================
 * L5: Temporal Distances
 * ================================================================ */

void tp_temporal_distances(const TemporalMultilayerNetwork* net,
                           int t_start, int alpha, int i,
                           double* distances) {
    if (!net || !distances) return;
    for (int k = 0; k < net->N; k++) distances[k] = DBL_MAX;

    int* reachable = (int*)calloc((size_t)net->N, sizeof(int));
    double* earliest = (double*)malloc((size_t)net->N * sizeof(double));
    if (!reachable || !earliest) { free(reachable); free(earliest); return; }

    tp_reachable_set(net, t_start, alpha, i, reachable, earliest);

    for (int k = 0; k < net->N; k++) {
        if (reachable[k]) {
            distances[k] = earliest[k] - (double)t_start;
        }
    }
    free(reachable); free(earliest);
}

double tp_avg_temporal_distance(const TemporalMultilayerNetwork* net,
                                int t_start, int alpha, int i) {
    int* reachable = (int*)calloc((size_t)net->N, sizeof(int));
    double* earliest = (double*)malloc((size_t)net->N * sizeof(double));
    if (!reachable || !earliest) { free(reachable); free(earliest); return -1.0; }

    int count = tp_reachable_set(net, t_start, alpha, i, reachable, earliest);
    if (count == 0) { free(reachable); free(earliest); return -1.0; }

    double sum = 0.0;
    for (int k = 0; k < net->N; k++) {
        if (reachable[k]) sum += earliest[k] - (double)t_start;
    }
    free(reachable); free(earliest);
    return sum / (double)count;
}

int tp_latency_limited_reachability(const TemporalMultilayerNetwork* net,
                                    int t_start, int alpha, int i,
                                    double max_delay,
                                    int* reachable) {
    if (!net || !reachable) return -1;

    double* earliest = (double*)malloc((size_t)net->N * sizeof(double));
    int* all_reach = (int*)calloc((size_t)net->N, sizeof(int));
    if (!earliest || !all_reach) { free(earliest); free(all_reach); return -1; }

    tp_reachable_set(net, t_start, alpha, i, all_reach, earliest);
    int count = 0;
    for (int k = 0; k < net->N; k++) {
        if (all_reach[k] && (earliest[k] - (double)t_start) <= max_delay) {
            reachable[k] = 1;
            count++;
        } else {
            reachable[k] = 0;
        }
    }
    free(earliest); free(all_reach);
    return count;
}

/* ================================================================
 * L5: Hop Distribution
 * ================================================================ */

int tp_hop_count_distribution(const TemporalMultilayerNetwork* net,
                              int t_start, int alpha, int i,
                              int* histogram, int max_bins) {
    if (!net || !histogram || max_bins <= 0) return -1;

    for (int b = 0; b < max_bins; b++) histogram[b] = 0;

    /* Compute shortest hop distance to each node */
    int total = 0;
    for (int node = 0; node < net->N; node++) {
        int hops = tp_shortest_hops(net, t_start, alpha, i,
                                    0, node, NULL);
        if (hops >= 0) {
            int bin = (hops < max_bins) ? hops : (max_bins - 1);
            histogram[bin]++;
            total++;
        }
    }
    return total;
}

double tp_avg_reachable_size(const TemporalMultilayerNetwork* net,
                             int alpha, int i) {
    if (!net || net->T <= 0) return -1.0;

    int* reachable = (int*)calloc((size_t)net->N, sizeof(int));
    double* earliest = (double*)malloc((size_t)net->N * sizeof(double));
    if (!reachable || !earliest) { free(reachable); free(earliest); return -1.0; }

    double total_reachable = 0.0;
    for (int t = 0; t < net->T; t++) {
        int count = tp_reachable_set(net, t, alpha, i, reachable, earliest);
        total_reachable += (double)count;
    }
    free(reachable); free(earliest);
    return total_reachable / (double)net->T;
}

/* ================================================================
 * L2: Burstiness Analysis
 * ================================================================ */

double tp_edge_burstiness(const TemporalMultilayerNetwork* net,
                          int alpha, int i, int j) {
    if (!net || alpha < 0 || alpha >= net->L ||
        i < 0 || i >= net->N || j < 0 || j >= net->N || i == j)
        return 0.0;

    /* Collect inter-event times: consecutive time steps with the edge active */
    int max_events = net->T + 1;
    double* inter_times = (double*)malloc((size_t)max_events * sizeof(double));
    if (!inter_times) return 0.0;

    int prev_active_t = -1;
    int n_events = 0;
    for (int t = 0; t < net->T; t++) {
        double w = tmn_get_intralayer_weight(net, t, alpha, i, j);
        if (w > 0.0) {
            if (prev_active_t >= 0 && n_events < max_events) {
                inter_times[n_events++] = (double)(t - prev_active_t);
            }
            prev_active_t = t;
        }
    }

    if (n_events < 2) { free(inter_times); return 0.0; }

    /* Compute mean and std of inter-event times */
    double mean = 0.0, std = 0.0;
    for (int e = 0; e < n_events; e++) mean += inter_times[e];
    mean /= (double)n_events;
    for (int e = 0; e < n_events; e++)
        std += (inter_times[e] - mean) * (inter_times[e] - mean);
    std = sqrt(std / (double)n_events);

    double B = (std - mean) / (std + mean + 1e-15);
    free(inter_times);
    return B;
}

double tp_layer_burstiness(const TemporalMultilayerNetwork* net, int alpha) {
    if (!net || alpha < 0 || alpha >= net->L) return 0.0;

    double sum_B = 0.0;
    int count = 0;
    for (int i = 0; i < net->N; i++) {
        for (int j = i + 1; j < net->N; j++) {
            double B = tp_edge_burstiness(net, alpha, i, j);
            sum_B += B;
            count++;
        }
    }
    return (count > 0) ? sum_B / (double)count : 0.0;
}

/* ================================================================
 * L5: Temporal Motif Detection
 * ================================================================ */

int tp_count_temporal_triangles(const TemporalMultilayerNetwork* net,
                                int alpha, int delta_t) {
    if (!net || alpha < 0 || alpha >= net->L) return -1;

    int count = 0;
    int N = net->N;

    /* For each triple (a,b,c) */
    for (int a = 0; a < N; a++) {
        for (int b = a + 1; b < N; b++) {
            for (int c = b + 1; c < N; c++) {
                /* Check if edges (a,b), (b,c), (a,c) all appear within Δt */
                int t_ab = -1, t_bc = -1, t_ac = -1;
                int all_found = 0;

                for (int t = 0; t < net->T; t++) {
                    const double* adj = net->snaps[t].layers[alpha].adj;
                    if (adj[a * N + b] > 0.0) t_ab = t;
                    if (adj[b * N + c] > 0.0) t_bc = t;
                    if (adj[a * N + c] > 0.0) t_ac = t;

                    if (t_ab >= 0 && t_bc >= 0 && t_ac >= 0) {
                        int max_t = t_ab > t_bc ? t_ab : t_bc;
                        max_t = max_t > t_ac ? max_t : t_ac;
                        int min_t = t_ab < t_bc ? t_ab : t_bc;
                        min_t = min_t < t_ac ? min_t : t_ac;
                        if (max_t - min_t <= delta_t) {
                            all_found = 1;
                            break;
                        }
                    }
                }
                if (all_found) count++;
            }
        }
    }
    return count;
}

int tp_count_temporal_2motif(const TemporalMultilayerNetwork* net,
                             int alpha, int motif_type) {
    if (!net || alpha < 0 || alpha >= net->L) return -1;

    int count = 0;
    int N = net->N;

    switch (motif_type) {
    case 0: /* Persistence: same edge at t and t+1 */
        for (int t = 0; t < net->T - 1; t++) {
            const double* adj_t   = net->snaps[t].layers[alpha].adj;
            const double* adj_tp1 = net->snaps[t + 1].layers[alpha].adj;
            for (int i = 0; i < N; i++) {
                for (int j = i + 1; j < N; j++) {
                    if (adj_t[i * N + j] > 0.0 && adj_tp1[i * N + j] > 0.0)
                        count++;
                }
            }
        }
        break;

    case 1: /* Swap: a→b at t, b→a at t+1 (directed concept - for undirected, check same edge) */
        for (int t = 0; t < net->T - 1; t++) {
            const double* adj_t   = net->snaps[t].layers[alpha].adj;
            const double* adj_tp1 = net->snaps[t + 1].layers[alpha].adj;
            for (int a = 0; a < N; a++) {
                for (int b = a + 1; b < N; b++) {
                    if (adj_t[a * N + b] > 0.0 && adj_tp1[b * N + a] > 0.0)
                        count++;
                }
            }
        }
        break;

    case 2: /* Relay: a→b at t, b→c at t+1 */
        for (int t = 0; t < net->T - 1; t++) {
            const double* adj_t   = net->snaps[t].layers[alpha].adj;
            const double* adj_tp1 = net->snaps[t + 1].layers[alpha].adj;
            for (int a = 0; a < N; a++) {
                for (int b = 0; b < N; b++) {
                    if (b == a) continue;
                    if (adj_t[a * N + b] <= 0.0) continue;
                    for (int c = 0; c < N; c++) {
                        if (c == a || c == b) continue;
                        if (adj_tp1[b * N + c] > 0.0) count++;
                    }
                }
            }
        }
        break;

    default:
        return -1;
    }
    return count;
}
