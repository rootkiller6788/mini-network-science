/**
 * @file community_algo.c
 * @brief Community detection algorithms: Girvan-Newman, Louvain, CNM, spectral.
 *
 * Implements L5: Five major modularity-based community detection algorithms.
 * L6: Validated on canonical problems.
 * L8: Leiden algorithm, consensus clustering, multi-resolution sweep.
 *
 * References:
 *   - Girvan & Newman (2002). PNAS, 99(12), 7821-7826.
 *   - Blondel et al. (2008). JSTAT, P10008.
 *   - Clauset, Newman, Moore (2004). PRE, 70, 066111.
 *   - Newman (2006). PNAS, 103(23), 8577-8582.
 *   - Traag, Waltman, van Eck (2019). Scientific Reports, 9, 5233.
 *   - Kernighan & Lin (1970). Bell System Technical Journal, 49(2), 291-307.
 */

#include "community_algo.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned int _prng_seed = 8675309;
static void _prng_srand(unsigned int s) { _prng_seed = s; }
static unsigned int _prng_rand(void) { _prng_seed = _prng_seed * 1664525U + 1013904223U; return _prng_seed; }
static double _prng_uniform(void) { return (double)(_prng_rand() & 0x7FFFFFFFU) / 2147483648.0; }


/* =====================================================================
 * Algorithm 1: Girvan-Newman Edge Betweenness (2002)
 * ===================================================================== */

void algo_edge_betweenness(const NetworkGraph *g, double *betweenness) {
    if (!g || !betweenness) return;
    int32_t n = g->node_count;
    int32_t m = g->edge_count;
    for (int32_t i = 0; i < 2 * m; i++) betweenness[i] = 0.0;

    for (int32_t s = 0; s < n; s++) {
        int32_t stack[NET_MAX_NODES];
        int32_t stack_size = 0;
        int32_t dist[NET_MAX_NODES];
        double sigma[NET_MAX_NODES];
        double delta[NET_MAX_NODES];
        int32_t predecessors[NET_MAX_NODES][NET_MAX_DEGREE];
        int32_t pred_count[NET_MAX_NODES];
        int32_t queue[NET_MAX_NODES];
        int32_t qh = 0, qt = 0;

        for (int32_t i = 0; i < n; i++) {
            dist[i] = -1;
            sigma[i] = 0.0;
            delta[i] = 0.0;
            pred_count[i] = 0;
        }
        dist[s] = 0;
        sigma[s] = 1.0;
        queue[qt++] = s;

        while (qh < qt) {
            int32_t v = queue[qh++];
            stack[stack_size++] = v;
            for (int32_t idx = g->adj.head[v]; idx != -1;
                 idx = g->adj.edges[idx].next) {
                int32_t w = g->adj.edges[idx].target;
                if (dist[w] < 0) {
                    dist[w] = dist[v] + 1;
                    queue[qt++] = w;
                }
                if (dist[w] == dist[v] + 1) {
                    sigma[w] += sigma[v];
                    if (pred_count[w] < NET_MAX_DEGREE)
                        predecessors[w][pred_count[w]++] = v;
                }
            }
        }

        while (stack_size > 0) {
            int32_t w = stack[--stack_size];
            for (int32_t p = 0; p < pred_count[w]; p++) {
                int32_t v = predecessors[w][p];
                double c = sigma[v] / sigma[w] * (1.0 + delta[w]);
                delta[v] += c;
            }
            if (w != s) {
                for (int32_t p = 0; p < pred_count[w]; p++) {
                    int32_t pred = predecessors[w][p];
                    for (int32_t idx = g->adj.head[pred]; idx != -1;
                         idx = g->adj.edges[idx].next) {
                        if (g->adj.edges[idx].target == w) {
                            betweenness[idx] += delta[w];
                            break;
                        }
                    }
                }
            }
        }
    }
    for (int32_t i = 0; i < 2 * m; i++) betweenness[i] *= 0.5;
}

Partition *algo_girvan_newman(const NetworkGraph *g, int32_t max_splits) {
    if (!g || g->node_count == 0) return NULL;
    NetworkGraph *wg = net_copy(g);
    if (!wg) return NULL;
    int32_t n = g->node_count;
    int32_t m_orig = g->edge_count;

    Partition *best_part = part_create(n);
    if (!best_part) { net_free(wg); return NULL; }
    for (int32_t u = 0; u < n; u++) best_part->assignment[u] = 0;
    best_part->community_count = 1;
    best_part->community_size[0] = n;
    best_part->modularity = mod_compute_q(g, best_part, 1.0);

    int32_t split_count = 0;
    int32_t max_remove = max_splits > 0 ? max_splits : m_orig;

    while (split_count < max_remove && wg->edge_count > 0) {
        double *btw = (double *)calloc((size_t)(2 * m_orig), sizeof(double));
        if (!btw) break;
        algo_edge_betweenness(wg, btw);

        double max_btw = -1.0;
        int32_t max_u = -1, max_v = -1;
        for (int32_t u = 0; u < wg->node_count; u++) {
            for (int32_t idx = wg->adj.head[u]; idx != -1;
                 idx = wg->adj.edges[idx].next) {
                int32_t v = wg->adj.edges[idx].target;
                if (u < v && btw[idx] > max_btw) {
                    max_btw = btw[idx]; max_u = u; max_v = v;
                }
            }
        }
        free(btw);
        if (max_u < 0) break;

        net_remove_edge(wg, max_u, max_v);
        split_count++;

        Partition curr_part;
        int32_t ncomp = net_connected_components(wg, &curr_part);
        if (ncomp > 1) {
            curr_part.modularity = mod_compute_q(g, &curr_part, 1.0);
            if (curr_part.modularity > best_part->modularity) {
                memcpy(best_part->assignment, curr_part.assignment,
                       sizeof(int32_t) * n);
                best_part->community_count = ncomp;
                best_part->modularity = curr_part.modularity;
                memcpy(best_part->community_size, curr_part.community_size,
                       sizeof(int32_t) * NET_MAX_COMMUNITIES);
            }
        }
    }
    net_free(wg);
    return best_part;
}

/* =====================================================================
 * Algorithm 2: Louvain (Blondel et al. 2008)
 * ===================================================================== */

int32_t algo_louvain_move_phase(const NetworkGraph *g, int32_t *assign,
                                 int32_t *ncomm, double gamma, int32_t max_iter) {
    if (!g || !assign || !ncomm) return -1;
    int32_t n = g->node_count;
    double twom = g->total_weight;
    if (twom < 1e-15) return 0;

    double *sigma_tot = (double *)calloc((size_t)NET_MAX_COMMUNITIES, sizeof(double));
    double *sigma_in  = (double *)calloc((size_t)NET_MAX_COMMUNITIES, sizeof(double));
    if (!sigma_tot || !sigma_in) { free(sigma_tot); free(sigma_in); return -1; }

    for (int32_t u = 0; u < n; u++) {
        int32_t c = assign[u];
        if (c >= 0 && c < NET_MAX_COMMUNITIES) sigma_tot[c] += g->weighted_degree[u];
    }
    int32_t total_moves = 0;

    for (int32_t iter = 0; iter < max_iter; iter++) {
        int32_t moves = 0;
        int32_t *order = (int32_t *)malloc((size_t)n * sizeof(int32_t));
        if (!order) break;
        for (int32_t i = 0; i < n; i++) order[i] = i;
        for (int32_t i = n - 1; i > 0; i--) {
            int32_t j = (int32_t)(_prng_uniform() * (i + 1));
            int32_t tmp = order[i]; order[i] = order[j]; order[j] = tmp;
        }

        for (int32_t o = 0; o < n; o++) {
            int32_t u = order[o];
            int32_t cu = assign[u];
            double ku = g->weighted_degree[u];
            int32_t best_comm = cu;
            double best_dq = 0.0;
            bool visited[NET_MAX_COMMUNITIES];
            memset(visited, 0, sizeof(visited));

            for (int32_t idx = g->adj.head[u]; idx != -1;
                 idx = g->adj.edges[idx].next) {
                int32_t v = g->adj.edges[idx].target;
                int32_t cv = assign[v];
                if (cv == cu || cv >= NET_MAX_COMMUNITIES || visited[cv]) continue;
                visited[cv] = true;

                double k_u_cv = 0.0;
                for (int32_t idx2 = g->adj.head[u]; idx2 != -1;
                     idx2 = g->adj.edges[idx2].next) {
                    int32_t w = g->adj.edges[idx2].target;
                    if (assign[w] == cv) k_u_cv += g->adj.edges[idx2].weight;
                }
                double dq_add = k_u_cv / twom - gamma * sigma_tot[cv] * ku / (twom * twom);

                double k_u_cu = 0.0;
                for (int32_t idx2 = g->adj.head[u]; idx2 != -1;
                     idx2 = g->adj.edges[idx2].next) {
                    int32_t w = g->adj.edges[idx2].target;
                    if (assign[w] == cu) k_u_cu += g->adj.edges[idx2].weight;
                }
                double dq_remove = -k_u_cu / twom + gamma * sigma_tot[cu] * ku / (twom * twom)
                                   - gamma * ku * ku / (twom * twom);

                double dq = dq_add + dq_remove;
                if (dq > best_dq) { best_dq = dq; best_comm = cv; }
            }

            if (best_comm != cu && best_dq > 1e-12) {
                if (cu >= 0 && cu < NET_MAX_COMMUNITIES) sigma_tot[cu] -= ku;
                sigma_tot[best_comm] += ku;
                assign[u] = best_comm;
                moves++;
            }
        }
        free(order);
        total_moves += moves;
        if (moves == 0) break;
    }

    bool active[NET_MAX_COMMUNITIES];
    memset(active, 0, sizeof(active));
    int32_t k = 0;
    for (int32_t u = 0; u < n; u++) {
        int32_t c = assign[u];
        if (c >= 0 && c < NET_MAX_COMMUNITIES && !active[c]) { active[c] = true; k++; }
    }
    *ncomm = k;
    free(sigma_tot); free(sigma_in);
    return total_moves;
}

Partition *algo_louvain(const NetworkGraph *g, double gamma) {
    if (!g || g->node_count == 0) return NULL;
    int32_t n = g->node_count;
    int32_t *assign = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    if (!assign) return NULL;
    for (int32_t u = 0; u < n; u++) assign[u] = u;
    int32_t ncomm = n;
    algo_louvain_move_phase(g, assign, &ncomm, gamma, 100);

    Partition *p = part_create(n);
    memcpy(p->assignment, assign, n * sizeof(int32_t));
    p->community_count = ncomm;
    part_relabel(p, n);
    p->modularity = mod_compute_q(g, p, gamma);
    memset(p->community_size, 0, sizeof(int32_t) * NET_MAX_COMMUNITIES);
    for (int32_t u = 0; u < n; u++) {
        int32_t c = p->assignment[u];
        if (c >= 0 && c < NET_MAX_COMMUNITIES) p->community_size[c]++;
    }
    free(assign);
    return p;
}

NetworkGraph *algo_aggregate_graph(const NetworkGraph *g, const int32_t *assign,
                                    int32_t ncomm) {
    if (!g || !assign || ncomm <= 0) return NULL;
    NetworkGraph *agg = net_create("aggregated", ncomm);
    if (!agg) return NULL;
    for (int32_t u = 0; u < g->node_count; u++) {
        int32_t cu = assign[u];
        if (cu >= ncomm) continue;
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            int32_t cv = assign[v];
            if (cv >= ncomm || cu == cv) continue;
            double existing = net_edge_weight(agg, cu, cv);
            if (existing > 0) net_remove_edge(agg, cu, cv);
            net_add_edge(agg, cu, cv, existing + g->adj.edges[idx].weight);
        }
    }
    agg->node_count = ncomm;
    return agg;
}

/* =====================================================================
 * Algorithm 3: CNM Fast Greedy (Clauset-Newman-Moore 2004)
 * ===================================================================== */

typedef struct { double dq; int32_t i; int32_t j; } DQHeapEntry;
typedef struct { DQHeapEntry *entries; int32_t size; int32_t capacity; } MaxHeap;

static MaxHeap *_heap_create(int32_t cap) {
    MaxHeap *h = (MaxHeap *)calloc(1, sizeof(MaxHeap));
    if (!h) return NULL;
    h->entries = (DQHeapEntry *)calloc((size_t)cap, sizeof(DQHeapEntry));
    h->capacity = cap; h->size = 0;
    return h;
}
static void _heap_free(MaxHeap *h) { if (h) { free(h->entries); free(h); } }
static void _heap_push(MaxHeap *h, double dq, int32_t i, int32_t j) {
    if (!h || h->size >= h->capacity) return;
    int32_t pos = h->size++;
    while (pos > 0) {
        int32_t parent = (pos - 1) / 2;
        if (h->entries[parent].dq >= dq) break;
        h->entries[pos] = h->entries[parent];
        pos = parent;
    }
    h->entries[pos].dq = dq; h->entries[pos].i = i; h->entries[pos].j = j;
}
static DQHeapEntry _heap_pop(MaxHeap *h) {
    DQHeapEntry result = {0, -1, -1};
    if (!h || h->size == 0) return result;
    result = h->entries[0]; h->size--;
    DQHeapEntry last = h->entries[h->size];
    int32_t pos = 0;
    for (;;) {
        int32_t child = 2 * pos + 1;
        if (child >= h->size) break;
        if (child + 1 < h->size && h->entries[child + 1].dq > h->entries[child].dq) child++;
        if (last.dq >= h->entries[child].dq) break;
        h->entries[pos] = h->entries[child];
        pos = child;
    }
    h->entries[pos] = last;
    return result;
}

Partition *algo_cnm_fast_greedy(const NetworkGraph *g, double gamma) {
    if (!g || g->node_count < 2) return NULL;
    int32_t n = g->node_count;
    double twom = g->total_weight;
    int32_t *comm_of_node = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    Community *comms = (Community *)calloc((size_t)n, sizeof(Community));
    if (!comm_of_node || !comms) { free(comm_of_node); free(comms); return NULL; }

    for (int32_t u = 0; u < n; u++) {
        comm_of_node[u] = u; comms[u].id = u; comms[u].size = 1; comms[u].members[0] = u;
    }

    MaxHeap *heap = _heap_create(NET_MAX_EDGES);
    if (!heap) { free(comm_of_node); free(comms); return NULL; }

    for (int32_t u = 0; u < n; u++) {
        for (int32_t idx = g->adj.head[u]; idx != -1; idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            if (u < v) {
                double dq = 2.0 * (g->adj.edges[idx].weight / twom
                           - gamma * g->weighted_degree[u] * g->weighted_degree[v] / (twom * twom));
                _heap_push(heap, dq, u, v);
            }
        }
    }

    Partition *best_part = part_create(n);
    if (!best_part) { _heap_free(heap); free(comm_of_node); free(comms); return NULL; }
    for (int32_t u = 0; u < n; u++) best_part->assignment[u] = u;
    best_part->community_count = n;
    best_part->modularity = mod_compute_q(g, best_part, gamma);

    bool *alive = (bool *)calloc((size_t)n, sizeof(bool));
    for (int32_t i = 0; i < n; i++) alive[i] = true;
    int32_t n_alive = n;

    while (n_alive > 1 && heap->size > 0) {
        DQHeapEntry top = _heap_pop(heap);
        if (top.i < 0 || !alive[top.i] || !alive[top.j]) continue;
        alive[top.j] = false; n_alive--;
        for (int32_t k = 0; k < comms[top.j].size; k++) {
            int32_t node = comms[top.j].members[k];
            comm_of_node[node] = top.i;
            comms[top.i].members[comms[top.i].size++] = node;
        }
        double q = mod_compute_q_from_assign(g, comm_of_node, n_alive, gamma);
        if (q > best_part->modularity) {
            memcpy(best_part->assignment, comm_of_node, n * sizeof(int32_t));
            best_part->community_count = n_alive; best_part->modularity = q;
        }
        for (int32_t k = 0; k < n; k++) {
            if (!alive[k] || k == top.i) continue;
            double new_dq = mod_delta_q_merge(g, &comms[top.i], &comms[k], gamma);
            _heap_push(heap, new_dq, top.i, k);
        }
    }

    memset(best_part->community_size, 0, sizeof(int32_t) * NET_MAX_COMMUNITIES);
    for (int32_t u = 0; u < n; u++) {
        int32_t c = best_part->assignment[u];
        if (c >= 0 && c < NET_MAX_COMMUNITIES) best_part->community_size[c]++;
    }
    _heap_free(heap); free(comm_of_node); free(comms); free(alive);
    return best_part;
}

Dendrogram *algo_greedy_dendrogram(const NetworkGraph *g, double gamma) {
    if (!g || g->node_count < 2) return NULL;
    int32_t n = g->node_count;
    Dendrogram *dg = (Dendrogram *)calloc(1, sizeof(Dendrogram));
    if (!dg) return NULL;
    for (int32_t i = 0; i < n; i++) {
        dg->nodes[i].left = -1; dg->nodes[i].right = -1; dg->nodes[i].parent = -1;
        dg->nodes[i].height = 0.0; dg->nodes[i].leaf_count = 1;
        dg->nodes[i].comm.id = i; dg->nodes[i].comm.size = 1;
        dg->nodes[i].comm.members[0] = i;
    }
    dg->node_count = n; dg->leaf_count = n;

    bool merged[NET_MAX_NODES];
    memset(merged, 0, sizeof(merged));
    int32_t next_id = n;
    for (int32_t step = 0; step < n - 1 && next_id < 2 * NET_MAX_NODES - 1; step++) {
        double best_dq = -1e10;
        int32_t best_i = -1, best_j = -1;
        for (int32_t i = 0; i < next_id; i++) {
            if (merged[i]) continue;
            for (int32_t j = i + 1; j < next_id; j++) {
                if (merged[j]) continue;
                double dq = mod_delta_q_merge(g, &dg->nodes[i].comm, &dg->nodes[j].comm, gamma);
                if (dq > best_dq) { best_dq = dq; best_i = i; best_j = j; }
            }
        }
        if (best_i < 0) break;
        dg->nodes[next_id].left = best_i; dg->nodes[next_id].right = best_j;
        dg->nodes[next_id].height = best_dq > 0 ? best_dq : 0.0;
        dg->nodes[next_id].leaf_count = dg->nodes[best_i].leaf_count + dg->nodes[best_j].leaf_count;
        dg->nodes[next_id].comm.id = next_id;
        int32_t sz1 = dg->nodes[best_i].comm.size, sz2 = dg->nodes[best_j].comm.size;
        memcpy(dg->nodes[next_id].comm.members, dg->nodes[best_i].comm.members, sz1 * sizeof(int32_t));
        memcpy(dg->nodes[next_id].comm.members + sz1, dg->nodes[best_j].comm.members, sz2 * sizeof(int32_t));
        dg->nodes[next_id].comm.size = sz1 + sz2;
        dg->nodes[best_i].parent = next_id; dg->nodes[best_j].parent = next_id;
        merged[best_i] = true; merged[best_j] = true;
        next_id++; dg->node_count = next_id;
    }
    return dg;
}

/* =====================================================================
 * Algorithm 4: Spectral Modularity Optimization (Newman 2006)
 * ===================================================================== */

EigenPair *algo_leading_eigenpair(const NetworkGraph *g, double gamma,
                                   double tol, int32_t max_iter) {
    if (!g || g->node_count == 0) return NULL;
    int32_t n = g->node_count;
    EigenPair *ep = ep_create(n);
    if (!ep) return NULL;
    double *v_old = (double *)calloc((size_t)n, sizeof(double));
    double *v_new = (double *)calloc((size_t)n, sizeof(double));
    if (!v_old || !v_new) { ep_free(ep); free(v_old); free(v_new); return NULL; }
    double twom = g->total_weight;

    _prng_srand(12345);
    for (int32_t i = 0; i < n; i++) ep->eigenvector[i] = _prng_uniform() - 0.5;
    dm_normalize(ep->eigenvector, n);

    for (int32_t iter = 0; iter < max_iter; iter++) {
        memcpy(v_old, ep->eigenvector, n * sizeof(double));
        double sum_kv = 0.0;
        for (int32_t j = 0; j < n; j++) sum_kv += g->weighted_degree[j] * v_old[j];
        for (int32_t i = 0; i < n; i++) {
            v_new[i] = 0.0;
            for (int32_t idx = g->adj.head[i]; idx != -1;
                 idx = g->adj.edges[idx].next) {
                v_new[i] += g->adj.edges[idx].weight * v_old[g->adj.edges[idx].target];
            }
            v_new[i] -= gamma * g->weighted_degree[i] / twom * sum_kv;
        }
        dm_normalize(v_new, n);
        double diff = 0.0;
        for (int32_t i = 0; i < n; i++) {
            double d = v_new[i] - ep->eigenvector[i];
            diff += d * d;
            ep->eigenvector[i] = v_new[i];
        }
        if (sqrt(diff) < tol) break;
    }

    double sum_kv2 = 0.0;
    for (int32_t j = 0; j < n; j++) sum_kv2 += g->weighted_degree[j] * ep->eigenvector[j];
    double bv[NET_MAX_NODES];
    for (int32_t i = 0; i < n; i++) {
        bv[i] = 0.0;
        for (int32_t idx = g->adj.head[i]; idx != -1;
             idx = g->adj.edges[idx].next) {
            bv[i] += g->adj.edges[idx].weight * ep->eigenvector[g->adj.edges[idx].target];
        }
        bv[i] -= gamma * g->weighted_degree[i] / twom * sum_kv2;
    }
    ep->eigenvalue = dm_dot(ep->eigenvector, bv, n);
    free(v_old); free(v_new);
    return ep;
}

bool algo_spectral_bisect(const NetworkGraph *g, Partition *p,
                           const bool *comm_mask, double gamma) {
    if (!g || !p || !comm_mask) return false;
    int32_t n = g->node_count;
    int32_t n_sub = 0;
    int32_t mapping[NET_MAX_NODES];
    for (int32_t u = 0; u < n; u++) if (comm_mask[u]) mapping[n_sub++] = u;
    if (n_sub < 2) return false;

    double vec[NET_MAX_NODES];
    _prng_srand(54321);
    for (int32_t i = 0; i < n_sub; i++) vec[i] = _prng_uniform() - 0.5;
    dm_normalize(vec, n_sub);
    double twom = g->total_weight;

    for (int32_t iter = 0; iter < 50; iter++) {
        double newvec[NET_MAX_NODES];
        memset(newvec, 0, sizeof(double) * NET_MAX_NODES);
        for (int32_t i = 0; i < n_sub; i++) {
            int32_t ui = mapping[i];
            for (int32_t idx = g->adj.head[ui]; idx != -1;
                 idx = g->adj.edges[idx].next) {
                int32_t v = g->adj.edges[idx].target;
                for (int32_t j = 0; j < n_sub; j++) {
                    if (mapping[j] == v) { newvec[i] += g->adj.edges[idx].weight * vec[j]; break; }
                }
            }
            double sum_kv = 0.0;
            for (int32_t j = 0; j < n_sub; j++) sum_kv += g->weighted_degree[mapping[j]] * vec[j];
            newvec[i] -= gamma * g->weighted_degree[ui] / twom * sum_kv;
        }
        dm_normalize(newvec, n_sub);
        memcpy(vec, newvec, n_sub * sizeof(double));
    }

    int32_t old_comm = p->assignment[mapping[0]];
    int32_t new_comm = p->community_count;
    for (int32_t i = 0; i < n_sub; i++) {
        if (vec[i] >= 0.0) p->assignment[mapping[i]] = new_comm;
    }
    p->community_count++;
    return true;
}

Partition *algo_spectral_modularity(const NetworkGraph *g, double gamma,
                                      int32_t max_depth) {
    if (!g || g->node_count < 2) return NULL;
    int32_t n = g->node_count;
    Partition *p = part_create(n);
    if (!p) return NULL;
    for (int32_t u = 0; u < n; u++) p->assignment[u] = 0;
    p->community_count = 1;
    p->community_size[0] = n;
    double best_q = mod_compute_q(g, p, gamma);

    for (int32_t depth = 0; depth < max_depth; depth++) {
        int32_t k = p->community_count;
        bool improved = false;
        for (int32_t c = 0; c < k; c++) {
            bool mask[NET_MAX_NODES];
            memset(mask, 0, sizeof(mask));
            for (int32_t u = 0; u < n; u++)
                if (p->assignment[u] == c) mask[u] = true;
            Partition try_part = *p;
            if (algo_spectral_bisect(g, &try_part, mask, gamma)) {
                double new_q = mod_compute_q(g, &try_part, gamma);
                if (new_q > best_q) { best_q = new_q; *p = try_part; improved = true; }
            }
        }
        if (!improved) break;
    }
    p->modularity = best_q;
    part_relabel(p, n);
    memset(p->community_size, 0, sizeof(int32_t) * NET_MAX_COMMUNITIES);
    for (int32_t u = 0; u < n; u++) {
        int32_t c = p->assignment[u];
        if (c >= 0 && c < NET_MAX_COMMUNITIES) p->community_size[c]++;
    }
    return p;
}

/* =====================================================================
 * Algorithm 5: Kernighan-Lin Refinement (1970)
 * ===================================================================== */

double algo_kernighan_lin_refine(const NetworkGraph *g, Partition *p,
                                  int32_t max_swaps) {
    if (!g || !p || g->node_count < 2) return 0.0;
    int32_t n = g->node_count;
    double total_gain = 0.0;
    double twom = g->total_weight;
    for (int32_t pass = 0; pass < max_swaps; pass++) {
        double pass_gain = 0.0;
        for (int32_t c1 = 0; c1 < p->community_count; c1++) {
            for (int32_t c2 = c1 + 1; c2 < p->community_count; c2++) {
                double best_swap_gain = 0.0;
                int32_t best_u = -1, best_v = -1;
                for (int32_t u = 0; u < n; u++) {
                    if (p->assignment[u] != c1) continue;
                    double ext_c2 = 0.0, int_c1 = 0.0;
                    for (int32_t idx = g->adj.head[u]; idx != -1;
                         idx = g->adj.edges[idx].next) {
                        int32_t w = g->adj.edges[idx].target;
                        if (p->assignment[w] == c2) ext_c2 += g->adj.edges[idx].weight;
                        if (p->assignment[w] == c1) int_c1 += g->adj.edges[idx].weight;
                    }
                    double du = ext_c2 - int_c1;
                    for (int32_t v = 0; v < n; v++) {
                        if (p->assignment[v] != c2) continue;
                        double ext_c1 = 0.0, int_c2 = 0.0;
                        for (int32_t idx = g->adj.head[v]; idx != -1;
                             idx = g->adj.edges[idx].next) {
                            int32_t w = g->adj.edges[idx].target;
                            if (p->assignment[w] == c1) ext_c1 += g->adj.edges[idx].weight;
                            if (p->assignment[w] == c2) int_c2 += g->adj.edges[idx].weight;
                        }
                        double dv = ext_c1 - int_c2;
                        double edge_uv = net_edge_weight(g, u, v);
                        double gain = du + dv - 2.0 * edge_uv;
                        if (gain > best_swap_gain) {
                            best_swap_gain = gain; best_u = u; best_v = v;
                        }
                    }
                }
                if (best_u >= 0 && best_v >= 0 && best_swap_gain > 0) {
                    p->assignment[best_u] = c2; p->assignment[best_v] = c1;
                    pass_gain += best_swap_gain / twom;
                }
            }
        }
        total_gain += pass_gain;
        if (pass_gain < 1e-12) break;
    }
    p->modularity = mod_compute_q(g, p, 1.0);
    return total_gain;
}

/* =====================================================================
 * L8: Leiden Algorithm (Traag, Waltman, van Eck 2019)
 * ===================================================================== */

Partition *algo_leiden(const NetworkGraph *g, double gamma) {
    if (!g || g->node_count == 0) return NULL;
    int32_t n = g->node_count;
    int32_t *assign = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    if (!assign) return NULL;
    for (int32_t u = 0; u < n; u++) assign[u] = u;
    int32_t ncomm = n;
    algo_louvain_move_phase(g, assign, &ncomm, gamma, 100);
    Partition refined;
    memcpy(refined.assignment, assign, n * sizeof(int32_t));
    refined.community_count = ncomm;
    bool processed[NET_MAX_COMMUNITIES];
    memset(processed, 0, sizeof(processed));
    int32_t new_ncomm = ncomm;
    for (int32_t u = 0; u < n; u++) {
        int32_t cu = assign[u];
        if (cu >= NET_MAX_COMMUNITIES || processed[cu]) continue;
        processed[cu] = true;
        bool in_comm[NET_MAX_NODES];
        memset(in_comm, 0, sizeof(in_comm));
        for (int32_t v = 0; v < n; v++)
            if (assign[v] == cu) in_comm[v] = true;
        bool visited[NET_MAX_NODES];
        memset(visited, 0, sizeof(visited));
        bool first_component = true;
        for (int32_t start = 0; start < n; start++) {
            if (!in_comm[start] || visited[start]) continue;
            int32_t queue[NET_MAX_NODES];
            int32_t qh = 0, qt = 0;
            queue[qt++] = start; visited[start] = true;
            while (qh < qt) {
                int32_t w = queue[qh++];
                for (int32_t idx = g->adj.head[w]; idx != -1;
                     idx = g->adj.edges[idx].next) {
                    int32_t z = g->adj.edges[idx].target;
                    if (in_comm[z] && !visited[z]) {
                        visited[z] = true; queue[qt++] = z;
                    }
                }
            }
            if (!first_component) {
                for (int32_t i = 0; i < qt; i++)
                    refined.assignment[queue[i]] = new_ncomm;
                new_ncomm++;
            }
            first_component = false;
        }
    }
    refined.community_count = new_ncomm;
    part_relabel(&refined, n);
    Partition *result = part_create(n);
    memcpy(result->assignment, refined.assignment, n * sizeof(int32_t));
    result->community_count = refined.community_count;
    result->modularity = mod_compute_q(g, result, gamma);
    memset(result->community_size, 0, sizeof(int32_t) * NET_MAX_COMMUNITIES);
    for (int32_t u = 0; u < n; u++) {
        int32_t c = result->assignment[u];
        if (c >= 0 && c < NET_MAX_COMMUNITIES) result->community_size[c]++;
    }
    free(assign);
    return result;
}

/* =====================================================================
 * Multi-resolution sweep (L8)
 * ===================================================================== */

double *algo_resolution_sweep(const NetworkGraph *g, double gamma_min,
                               double gamma_max, int32_t n_steps,
                               int32_t *sizes, double *qvals) {
    if (!g || n_steps < 1) return NULL;
    double *gammas = (double *)malloc((size_t)n_steps * sizeof(double));
    if (!gammas) return NULL;
    double log_min = log10(gamma_min);
    double log_max = log10(gamma_max);
    double step = (n_steps > 1) ? (log_max - log_min) / (n_steps - 1) : 0.0;
    for (int32_t i = 0; i < n_steps; i++) {
        double gamma = pow(10.0, log_min + i * step);
        gammas[i] = gamma;
        Partition *p = algo_louvain(g, gamma);
        if (p) { sizes[i] = p->community_count; qvals[i] = p->modularity; part_free(p); }
        else { sizes[i] = 0; qvals[i] = 0.0; }
    }
    return gammas;
}

double *algo_community_stability(const NetworkGraph *g,
                                  const double *gamma_vals,
                                  Partition **partitions, int32_t n_levels) {
    if (!g || !partitions || n_levels < 1) return NULL;
    int32_t n = g->node_count;
    double *stability = (double *)calloc((size_t)n, sizeof(double));
    int32_t *count = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    if (!stability || !count) { free(stability); free(count); return NULL; }
    for (int32_t i = 0; i < n_levels - 1; i++) {
        for (int32_t u = 0; u < n; u++) {
            if (partitions[i]->assignment[u] == partitions[i + 1]->assignment[u])
                stability[u] += 1.0;
            count[u]++;
        }
    }
    for (int32_t u = 0; u < n; u++)
        if (count[u] > 0) stability[u] /= count[u];
    free(count);
    return stability;
}

/* =====================================================================
 * Consensus clustering (L8)
 * ===================================================================== */

Partition *algo_consensus_clustering(const NetworkGraph *g, double gamma,
                                      int32_t n_runs) {
    if (!g || n_runs < 1) return NULL;
    int32_t n = g->node_count;
    double *coassoc = (double *)calloc((size_t)(n * n), sizeof(double));
    if (!coassoc) return NULL;
    for (int32_t run = 0; run < n_runs; run++) {
        _prng_srand((unsigned int)(12345 + run * 7));
        Partition *p = algo_louvain(g, gamma);
        if (!p) continue;
        for (int32_t u = 0; u < n; u++)
            for (int32_t v = u + 1; v < n; v++)
                if (p->assignment[u] == p->assignment[v]) {
                    coassoc[u * n + v] += 1.0; coassoc[v * n + u] += 1.0;
                }
        part_free(p);
    }
    for (int32_t i = 0; i < n * n; i++) coassoc[i] /= n_runs;
    Partition *result = part_create(n);
    if (!result) { free(coassoc); return NULL; }
    bool assigned[NET_MAX_NODES];
    memset(assigned, 0, sizeof(assigned));
    int32_t comm_id = 0;
    for (int32_t u = 0; u < n; u++) {
        if (assigned[u]) continue;
        result->assignment[u] = comm_id; assigned[u] = true;
        int32_t queue[NET_MAX_NODES];
        int32_t qh = 0, qt = 0;
        queue[qt++] = u;
        while (qh < qt) {
            int32_t w = queue[qh++];
            for (int32_t v = 0; v < n; v++) {
                if (!assigned[v] && coassoc[w * n + v] > 0.5) {
                    assigned[v] = true; result->assignment[v] = comm_id; queue[qt++] = v;
                }
            }
        }
        comm_id++;
    }
    result->community_count = comm_id;
    result->modularity = mod_compute_q(g, result, gamma);
    for (int32_t u = 0; u < n; u++) result->community_size[result->assignment[u]]++;
    free(coassoc);
    return result;
}

/* =====================================================================
 * Overlapping communities: Clique Percolation Method (L8)
 * ===================================================================== */

int32_t algo_clique_percolation(const NetworkGraph *g, int32_t k,
                                 Community *communities, int32_t max_comms) {
    if (!g || k != 3 || !communities) return 0;
    int32_t n = g->node_count;
    typedef struct { int32_t n1, n2, n3; } Triplet;
    Triplet *triangles = (Triplet *)malloc((size_t)NET_MAX_EDGES * sizeof(Triplet));
    int32_t n_tri = 0;
    if (!triangles) return 0;

    for (int32_t u = 0; u < n; u++) {
        int32_t neighbors[NET_MAX_DEGREE];
        int32_t nc = 0;
        for (int32_t idx = g->adj.head[u]; idx != -1; idx = g->adj.edges[idx].next)
            if (nc < NET_MAX_DEGREE) neighbors[nc++] = g->adj.edges[idx].target;
        for (int32_t i = 0; i < nc; i++)
            for (int32_t j = i + 1; j < nc; j++)
                if (net_has_edge(g, neighbors[i], neighbors[j]))
                    if (u < neighbors[i] && u < neighbors[j] && n_tri < NET_MAX_EDGES) {
                        triangles[n_tri].n1 = u;
                        triangles[n_tri].n2 = neighbors[i];
                        triangles[n_tri].n3 = neighbors[j];
                        n_tri++;
                    }
    }

    bool *tri_adj = (bool *)calloc((size_t)(n_tri * n_tri), sizeof(bool));
    for (int32_t i = 0; i < n_tri; i++) {
        for (int32_t j = i + 1; j < n_tri; j++) {
            int32_t shared = 0;
            if (triangles[j].n1 == triangles[i].n1 || triangles[j].n1 == triangles[i].n2
                || triangles[j].n1 == triangles[i].n3) shared++;
            if (triangles[j].n2 == triangles[i].n1 || triangles[j].n2 == triangles[i].n2
                || triangles[j].n2 == triangles[i].n3) shared++;
            if (triangles[j].n3 == triangles[i].n1 || triangles[j].n3 == triangles[i].n2
                || triangles[j].n3 == triangles[i].n3) shared++;
            if (shared >= 2) { tri_adj[i * n_tri + j] = true; tri_adj[j * n_tri + i] = true; }
        }
    }

    bool visited_tri[NET_MAX_EDGES];
    memset(visited_tri, 0, sizeof(visited_tri));
    int32_t n_comms = 0;

    for (int32_t ti = 0; ti < n_tri && n_comms < max_comms; ti++) {
        if (visited_tri[ti]) continue;
        int32_t queue[NET_MAX_EDGES];
        int32_t qh = 0, qt = 0;
        queue[qt++] = ti; visited_tri[ti] = true;
        bool in_comm[NET_MAX_NODES];
        memset(in_comm, 0, sizeof(in_comm));
        int32_t comm_size = 0;

        while (qh < qt) {
            int32_t cur = queue[qh++];
            if (!in_comm[triangles[cur].n1]) {
                in_comm[triangles[cur].n1] = true;
                communities[n_comms].members[comm_size++] = triangles[cur].n1;
            }
            if (!in_comm[triangles[cur].n2]) {
                in_comm[triangles[cur].n2] = true;
                communities[n_comms].members[comm_size++] = triangles[cur].n2;
            }
            if (!in_comm[triangles[cur].n3]) {
                in_comm[triangles[cur].n3] = true;
                communities[n_comms].members[comm_size++] = triangles[cur].n3;
            }
            for (int32_t tj = 0; tj < n_tri; tj++)
                if (!visited_tri[tj] && tri_adj[cur * n_tri + tj]) {
                    visited_tri[tj] = true; queue[qt++] = tj;
                }
        }
        communities[n_comms].size = comm_size;
        communities[n_comms].id = n_comms;
        n_comms++;
    }

    free(triangles); free(tri_adj);
    return n_comms;
}

/* =====================================================================
 * Algorithm comparison utilities
 * ===================================================================== */

double algo_variation_of_information(const Partition *p1, const Partition *p2,
                                      int32_t n) {
    if (!p1 || !p2 || n <= 0) return 0.0;
    double h1 = 0.0, h2 = 0.0;
    for (int32_t c = 0; c < p1->community_count; c++) {
        double p = (double)p1->community_size[c] / n;
        if (p > 0) h1 -= p * log(p);
    }
    for (int32_t c = 0; c < p2->community_count; c++) {
        double p = (double)p2->community_size[c] / n;
        if (p > 0) h2 -= p * log(p);
    }
    int32_t k1 = p1->community_count;
    int32_t k2 = p2->community_count;
    int32_t (*conf)[NET_MAX_COMMUNITIES] =
        (int32_t(*)[NET_MAX_COMMUNITIES])calloc((size_t)(k1 * NET_MAX_COMMUNITIES), sizeof(int32_t));
    if (!conf) return h1 + h2;
    double mi = 0.0;
    for (int32_t u = 0; u < n; u++) {
        int32_t c1 = p1->assignment[u];
        int32_t c2 = p2->assignment[u];
        if (c1 >= 0 && c1 < k1 && c2 >= 0 && c2 < k2) conf[c1][c2]++;
    }
    for (int32_t i = 0; i < k1; i++) {
        for (int32_t j = 0; j < k2 && j < NET_MAX_COMMUNITIES; j++) {
            if (conf[i][j] > 0) {
                double p_ij = (double)conf[i][j] / n;
                double p_i = (double)p1->community_size[i] / n;
                double p_j = (double)p2->community_size[j] / n;
                mi += p_ij * log(p_ij / (p_i * p_j));
            }
        }
    }
    free(conf);
    return h1 + h2 - 2.0 * mi;
}

double algo_fowlkes_mallows(const Partition *p1, const Partition *p2, int32_t n) {
    if (!p1 || !p2 || n <= 1) return 0.0;
    double tp = 0.0, fp = 0.0, fn = 0.0;
    for (int32_t u = 0; u < n; u++) {
        for (int32_t v = u + 1; v < n; v++) {
            bool same1 = (p1->assignment[u] == p1->assignment[v]);
            bool same2 = (p2->assignment[u] == p2->assignment[v]);
            if (same1 && same2) tp++;
            else if (!same1 && same2) fp++;
            else if (same1 && !same2) fn++;
        }
    }
    double denom = sqrt((tp + fp) * (tp + fn));
    if (denom < 1e-15) return 0.0;
    return tp / denom;
}

void algo_compare_all(const NetworkGraph *g, const Partition *ground_truth) {
    if (!g) return;
    printf("\n=== Algorithm Comparison on %s ===\n", g->name);
    printf("Nodes: %d  Edges: %d\n", g->node_count, g->edge_count);
    printf("%-25s %6s %10s %10s\n", "Algorithm", "Comms", "Q", "NMI");

    Partition *p_lv = algo_louvain(g, 1.0);
    if (p_lv) {
        printf("%-25s %6d %10.6f", "Louvain", p_lv->community_count, p_lv->modularity);
        if (ground_truth) printf(" %10.6f", mod_nmi(ground_truth, p_lv, g->node_count));
        printf("\n");
        part_free(p_lv);
    }

    Partition *p_sp = algo_spectral_modularity(g, 1.0, 10);
    if (p_sp) {
        printf("%-25s %6d %10.6f", "Spectral", p_sp->community_count, p_sp->modularity);
        if (ground_truth) printf(" %10.6f", mod_nmi(ground_truth, p_sp, g->node_count));
        printf("\n");
        part_free(p_sp);
    }

    Partition *p_cnm = algo_cnm_fast_greedy(g, 1.0);
    if (p_cnm) {
        printf("%-25s %6d %10.6f", "CNM Fast Greedy", p_cnm->community_count, p_cnm->modularity);
        if (ground_truth) printf(" %10.6f", mod_nmi(ground_truth, p_cnm, g->node_count));
        printf("\n");
        part_free(p_cnm);
    }

    Partition *p_gn = algo_girvan_newman(g, 50);
    if (p_gn) {
        printf("%-25s %6d %10.6f", "Girvan-Newman", p_gn->community_count, p_gn->modularity);
        if (ground_truth) printf(" %10.6f", mod_nmi(ground_truth, p_gn, g->node_count));
        printf("\n");
        part_free(p_gn);
    }

    Partition *p_ld = algo_leiden(g, 1.0);
    if (p_ld) {
        printf("%-25s %6d %10.6f", "Leiden", p_ld->community_count, p_ld->modularity);
        if (ground_truth) printf(" %10.6f", mod_nmi(ground_truth, p_ld, g->node_count));
        printf("\n");
        part_free(p_ld);
    }
    printf("\n");
}
