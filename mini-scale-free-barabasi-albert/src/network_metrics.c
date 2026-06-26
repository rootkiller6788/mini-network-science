/**
 * @file network_metrics.c
 * @brief Network measurement algorithms for scale-free network analysis.
 *
 * Implements clustering coefficient, shortest path, betweenness centrality,
 * PageRank, connected components, robustness simulation, assortativity,
 * and percolation threshold analysis.
 *
 * References:
 *   [ABJ00] Albert, Jeong, Barabási, Nature 406, 378 (2000)
 *   [Bra01] Brandes, J. Math. Sociol. 25(2), 163 (2001)
 *   [New02] Newman, Phys. Rev. Lett. 89, 208701 (2002)
 *   [CH03] Cohen & Havlin, Phys. Rev. Lett. 90, 058701 (2003)
 *   [PBMW99] Page, Brin, Motwani, Winograd, "The PageRank citation ranking" (1999)
 *
 * Curriculum mapping:
 *   L4: Fundamental Laws — percolation threshold, small-world property
 *   L5: Algorithms — BFS, Brandes' betweenness, PageRank, Girvan-Newman
 *   L6: Canonical Problems — robustness analysis, component detection
 */

#include "network_metrics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* ========================================================================
 * SECTION 1: Local Clustering Coefficient
 *
 * C_i = (# edges among neighbors of i) / (k_i * (k_i - 1) / 2)
 *
 * For k_i < 2: C_i = 0 by convention.
 *
 * Complexity: O(k_i^2) using adjacency comparison
 * ======================================================================== */

double nm_local_clustering_coefficient(const sf_graph_t *g, int32_t i) {
    if (!g || i < 0 || i >= g->num_nodes) return 0.0;

    int32_t k_i = g->degree[i];
    if (k_i < 2) return 0.0;

    /* get neighbors of i */
    int32_t start = g->offset[i];
    int32_t end   = g->offset[i + 1];

    /* count edges between neighbors */
    int32_t e_i = 0;
    for (int32_t a = start; a < end; a++) {
        int32_t u = g->adjacency[a];
        for (int32_t b = a + 1; b < end; b++) {
            int32_t v = g->adjacency[b];
            /* check if edge (u, v) exists */
            /* linear scan through u's neighbors */
            int32_t u_start = g->offset[u];
            int32_t u_end   = g->offset[u + 1];
            for (int32_t p = u_start; p < u_end; p++) {
                if (g->adjacency[p] == v) { e_i++; break; }
            }
        }
    }

    double denom = (double)k_i * (double)(k_i - 1) * 0.5;
    return (double)e_i / denom;
}

/* ========================================================================
 * SECTION 2: Global Clustering Coefficient
 *
 * Average: C_avg = (1/N) * sum_i C_i
 * Transitivity: C_trans = 3 * N_triangles / N_triples
 *   where N_triples = sum_i k_i*(k_i-1)/2 (connected triples)
 * ======================================================================== */

double nm_global_clustering(const sf_graph_t *g, double *c_trans) {
    if (!g || g->num_nodes == 0) {
        if (c_trans) *c_trans = 0.0;
        return 0.0;
    }

    double sum_Ci = 0.0;
    int32_t n_triangles = 0;
    int64_t n_triples = 0;

    for (int32_t i = 0; i < g->num_nodes; i++) {
        int32_t k_i = g->degree[i];
        if (k_i < 2) continue;

        /* count triangles incident to i */
        int32_t start = g->offset[i];
        int32_t end   = g->offset[i + 1];

        for (int32_t a = start; a < end; a++) {
            int32_t u = g->adjacency[a];
            for (int32_t b = a + 1; b < end; b++) {
                int32_t v = g->adjacency[b];
                /* check edge (u, v) */
                int32_t u_start = g->offset[u];
                int32_t u_end   = g->offset[u + 1];
                for (int32_t p = u_start; p < u_end; p++) {
                    if (g->adjacency[p] == v) {
                        n_triangles++;
                        break;
                    }
                }
            }
        }

        /* local clustering contribution */
        double num = 0.0;
        for (int32_t a = start; a < end; a++) {
            int32_t u = g->adjacency[a];
            for (int32_t b = a + 1; b < end; b++) {
                int32_t v = g->adjacency[b];
                int32_t u_start = g->offset[u];
                int32_t u_end   = g->offset[u + 1];
                for (int32_t p = u_start; p < u_end; p++) {
                    if (g->adjacency[p] == v) { num += 1.0; break; }
                }
            }
        }
        if (k_i >= 2) {
            sum_Ci += num / (0.5 * (double)k_i * (double)(k_i - 1));
        }

        n_triples += (int64_t)k_i * (int64_t)(k_i - 1) / 2;
    }

    double C_avg = sum_Ci / (double)g->num_nodes;

    if (c_trans && n_triples > 0) {
        *c_trans = 3.0 * (double)n_triangles / (double)n_triples;
    } else if (c_trans) {
        *c_trans = 0.0;
    }

    return C_avg;
}

/* ========================================================================
 * SECTION 3: Shortest Path (BFS)
 *
 * Standard BFS from source node on unweighted graph.
 * Queue: ring buffer for efficiency.
 * Complexity: O(N + E)
 * ======================================================================== */

int32_t nm_shortest_path(const sf_graph_t *g, int32_t s, int32_t t) {
    if (!g || s < 0 || s >= g->num_nodes || t < 0 || t >= g->num_nodes)
        return -1;
    if (s == t) return 0;

    /* BFS state */
    int32_t *queue = (int32_t *)malloc(g->num_nodes * sizeof(int32_t));
    int32_t *dist  = (int32_t *)malloc(g->num_nodes * sizeof(int32_t));
    if (!queue || !dist) { free(queue); free(dist); return -1; }

    for (int32_t i = 0; i < g->num_nodes; i++) dist[i] = -1;

    int32_t head = 0, tail = 0;
    queue[tail++] = s;
    dist[s] = 0;

    while (head < tail) {
        int32_t u = queue[head++];
        int32_t d_next = dist[u] + 1;

        int32_t start = g->offset[u];
        int32_t end   = g->offset[u + 1];
        for (int32_t j = start; j < end; j++) {
            int32_t v = g->adjacency[j];
            if (dist[v] < 0) {
                dist[v] = d_next;
                if (v == t) {
                    int32_t d = dist[v];
                    free(queue); free(dist);
                    return d;
                }
                queue[tail++] = v;
            }
        }
    }

    free(queue); free(dist);
    return -1;  /* no path */
}

/* ========================================================================
 * SECTION 4: Average Path Length
 *
 * L = (1 / N*(N-1)) * sum_{s!=t} d(s,t)
 *
 * For large N, sample n_sources nodes to estimate L.
 * ======================================================================== */

double nm_average_path_length(const sf_graph_t *g, int32_t n_samples,
                              int32_t *diameter_out) {
    if (!g || g->num_nodes < 2) {
        if (diameter_out) *diameter_out = g ? g->num_nodes - 1 : 0;
        return 0.0;
    }

    int32_t N = g->num_nodes;
    int32_t *sources;
    int32_t n_src;

    if (n_samples <= 0 || n_samples >= N) {
        n_src = N;
        sources = (int32_t *)malloc(N * sizeof(int32_t));
        if (!sources) return 0.0;
        for (int32_t i = 0; i < N; i++) sources[i] = i;
    } else {
        n_src = n_samples;
        sources = (int32_t *)malloc(n_src * sizeof(int32_t));
        if (!sources) return 0.0;
        /* simple pseudo-random selection using hash */
        for (int32_t i = 0; i < n_src; i++) {
            sources[i] = (i * 2654435761u) % N;
        }
    }

    double sum_dist = 0.0;
    int64_t total_pairs = 0;
    int32_t diameter = 0;

    /* reusable BFS structures */
    int32_t *queue = (int32_t *)malloc(N * sizeof(int32_t));
    int32_t *dist  = (int32_t *)malloc(N * sizeof(int32_t));
    if (!queue || !dist) { free(queue); free(dist); free(sources); return 0.0; }

    for (int32_t s_idx = 0; s_idx < n_src; s_idx++) {
        int32_t s = sources[s_idx];

        /* BFS */
        for (int32_t i = 0; i < N; i++) dist[i] = -1;
        int32_t head = 0, tail = 0;
        queue[tail++] = s;
        dist[s] = 0;

        while (head < tail) {
            int32_t u = queue[head++];
            int32_t d = dist[u];

            if (d > diameter) diameter = d;

            int32_t start = g->offset[u];
            int32_t end   = g->offset[u + 1];
            for (int32_t j = start; j < end; j++) {
                int32_t v = g->adjacency[j];
                if (dist[v] < 0) {
                    dist[v] = d + 1;
                    queue[tail++] = v;
                }
            }
        }

        /* accumulate distances */
        for (int32_t i = 0; i < N; i++) {
            if (i != s && dist[i] > 0) {
                sum_dist += (double)dist[i];
                total_pairs++;
            }
        }
    }

    free(queue);
    free(dist);
    free(sources);

    if (diameter_out) *diameter_out = diameter;
    if (total_pairs == 0) return 0.0;

    return sum_dist / (double)total_pairs;
}

/* ========================================================================
 * SECTION 5: Diameter Estimation via Top-Degree Sampling
 * ======================================================================== */

int32_t nm_estimate_diameter(const sf_graph_t *g, int32_t n_top_degree) {
    if (!g || g->num_nodes < 2) return 0;
    if (n_top_degree < 1) n_top_degree = 10;
    if (n_top_degree > g->num_nodes) n_top_degree = g->num_nodes;

    /* find top-degree nodes */
    typedef struct { int32_t id; int32_t deg; } node_deg_t;
    node_deg_t *top = (node_deg_t *)malloc(n_top_degree * sizeof(node_deg_t));
    if (!top) return 0;

    for (int32_t i = 0; i < n_top_degree; i++) {
        top[i].id = -1;
        top[i].deg = -1;
    }

    /* insertion sort into top-k */
    for (int32_t i = 0; i < g->num_nodes; i++) {
        int32_t d = g->degree[i];
        /* find insertion position */
        int32_t pos = n_top_degree;
        for (int32_t j = 0; j < n_top_degree; j++) {
            if (top[j].deg < d) { pos = j; break; }
        }
        if (pos < n_top_degree) {
            /* shift down */
            for (int32_t j = n_top_degree - 1; j > pos; j--) {
                top[j] = top[j - 1];
            }
            top[pos].id = i;
            top[pos].deg = d;
        }
    }

    int32_t max_dist = 0;
    for (int32_t s = 0; s < n_top_degree; s++) {
        if (top[s].id < 0) continue;
        for (int32_t t = s + 1; t < n_top_degree; t++) {
            if (top[t].id < 0) continue;
            int32_t d = nm_shortest_path(g, top[s].id, top[t].id);
            if (d > max_dist) max_dist = d;
        }
    }

    free(top);
    return max_dist;
}

/* ========================================================================
 * SECTION 6: Betweenness Centrality (Brandes' Algorithm)
 *
 * C_B(v) = sum_{s!=v!=t} sigma_{st}(v) / sigma_{st}
 *
 * Brandes (2001) shows this can be computed in O(N*M) for unweighted
 * graphs by accumulating dependency scores during BFS:
 *   delta_s[v] = sum_{w: v in P_s(w)} (sigma_{sv}/sigma_{sw}) * (1 + delta_s[w])
 *
 * Then C_B(v) = sum_{s!=v} delta_s[v]
 * ======================================================================== */

int32_t nm_betweenness_centrality(const sf_graph_t *g, double *cb) {
    if (!g || !cb || g->num_nodes == 0) return -1;
    int32_t N = g->num_nodes;

    for (int32_t i = 0; i < N; i++) cb[i] = 0.0;

    int32_t *queue  = (int32_t *)malloc(N * sizeof(int32_t));
    int32_t *dist   = (int32_t *)malloc(N * sizeof(int32_t));
    int32_t *sigma  = (int32_t *)malloc(N * sizeof(int32_t));
    double  *delta  = (double  *)malloc(N * sizeof(double));
    int32_t *stack  = (int32_t *)malloc(N * sizeof(int32_t));
    int32_t *pred_alloc = (int32_t *)malloc(N * N * sizeof(int32_t));
    int32_t *pred_count = (int32_t *)malloc(N * sizeof(int32_t));
    int32_t **predecessors = (int32_t **)malloc(N * sizeof(int32_t *));

    if (!queue || !dist || !sigma || !delta || !stack ||
        !pred_alloc || !pred_count || !predecessors) {
        free(queue); free(dist); free(sigma); free(delta); free(stack);
        free(pred_alloc); free(pred_count); free(predecessors);
        return -1;
    }

    /* set up predecessor array pointers */
    for (int32_t i = 0; i < N; i++) {
        predecessors[i] = &pred_alloc[i * N];
    }

    /* run BFS from each source node */
    for (int32_t s = 0; s < N; s++) {
        /* initialize */
        for (int32_t i = 0; i < N; i++) {
            dist[i] = -1;
            sigma[i] = 0;
            delta[i] = 0.0;
            pred_count[i] = 0;
        }

        dist[s] = 0;
        sigma[s] = 1;
        int32_t head = 0, tail = 0;
        queue[tail++] = s;
        int32_t stack_size = 0;

        /* BFS: compute sigma and predecessors */
        while (head < tail) {
            int32_t v = queue[head++];
            stack[stack_size++] = v;

            int32_t start = g->offset[v];
            int32_t end   = g->offset[v + 1];
            for (int32_t j = start; j < end; j++) {
                int32_t w = g->adjacency[j];

                /* w found for the first time? */
                if (dist[w] < 0) {
                    dist[w] = dist[v] + 1;
                    queue[tail++] = w;
                }

                /* is v a predecessor of w on a shortest path? */
                if (dist[w] == dist[v] + 1) {
                    sigma[w] += sigma[v];
                    if (pred_count[w] < N) {
                        predecessors[w][pred_count[w]++] = v;
                    }
                }
            }
        }

        /* Back-propagation: accumulate dependencies */
        for (int32_t i = stack_size - 1; i >= 0; i--) {
            int32_t w = stack[i];
            if (w == s) continue;

            for (int32_t p = 0; p < pred_count[w]; p++) {
                int32_t v = predecessors[w][p];
                double coeff = (double)sigma[v] / (double)sigma[w];
                delta[v] += coeff * (1.0 + delta[w]);
            }

            cb[w] += delta[w];
        }
    }

    /* normalize for undirected graphs */
    for (int32_t i = 0; i < N; i++) {
        cb[i] /= 2.0;
    }

    free(queue); free(dist); free(sigma); free(delta); free(stack);
    free(pred_alloc); free(pred_count); free(predecessors);
    return 0;
}

/* ========================================================================
 * SECTION 7: Degree Centrality
 * ======================================================================== */

void nm_degree_centrality(const sf_graph_t *g, double *cd) {
    if (!g || !cd) return;
    double Nm1 = (double)(g->num_nodes - 1);
    if (Nm1 < 1.0) Nm1 = 1.0;

    for (int32_t i = 0; i < g->num_nodes; i++) {
        cd[i] = (double)g->degree[i] / Nm1;
    }
}

/* ========================================================================
 * SECTION 8: PageRank (Power Iteration)
 *
 * r^{(t+1)} = (1-d)/N * 1 + d * A^T * D^{-1} * r^{(t)}
 *
 * For undirected graphs, A^T = A.
 * D^{-1} r maps each node's rank to its neighbors proportional to
 * neighbor degree.
 * ======================================================================== */

int32_t nm_pagerank(const sf_graph_t *g, double damping, double tol,
                    int32_t max_iters, double *pr) {
    if (!g || !pr || g->num_nodes == 0) return -1;
    if (damping <= 0.0 || damping >= 1.0) damping = 0.85;

    int32_t N = g->num_nodes;
    double *buf_a = (double *)malloc(N * sizeof(double));
    double *buf_b = (double *)malloc(N * sizeof(double));
    if (!buf_a || !buf_b) { free(buf_a); free(buf_b); return -1; }

    /* buf_a holds the current iteration; buf_b is next */
    double *cur = buf_a, *next = buf_b;
    double init_val = 1.0 / (double)N;
    for (int32_t i = 0; i < N; i++) cur[i] = init_val;

    double teleport = (1.0 - damping) / (double)N;

    int32_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        /* reset next vector to teleport */
        for (int32_t i = 0; i < N; i++) next[i] = teleport;

        /* distribute rank */
        for (int32_t u = 0; u < N; u++) {
            if (g->degree[u] == 0) {
                double add = damping * cur[u] / (double)N;
                for (int32_t i = 0; i < N; i++) next[i] += add;
            } else {
                double share = damping * cur[u] / (double)g->degree[u];
                int32_t start = g->offset[u];
                int32_t end   = g->offset[u + 1];
                for (int32_t j = start; j < end; j++) {
                    int32_t v = g->adjacency[j];
                    next[v] += share;
                }
            }
        }

        /* compute L1 error */
        double err = 0.0;
        for (int32_t i = 0; i < N; i++) {
            err += fabs(next[i] - cur[i]);
        }

        /* swap buffers */
        {
            double *tmp = cur;
            cur = next;
            next = tmp;
        }

        if (err < tol) {
            iter++;
            break;
        }
    }

    /* copy result to output (cur holds the final iteration) */
    for (int32_t i = 0; i < N; i++) pr[i] = cur[i];

    free(buf_a);
    free(buf_b);
    return iter;
}

/* ========================================================================
 * SECTION 9: Connected Components (BFS/DFS)
 * ======================================================================== */

int32_t nm_connected_components(sf_graph_t *g) {
    if (!g || g->num_nodes == 0) return 0;

    int32_t N = g->num_nodes;
    int32_t *visited = (int32_t *)calloc(N, sizeof(int32_t));
    int32_t *queue   = (int32_t *)malloc(N * sizeof(int32_t));
    if (!visited || !queue) { free(visited); free(queue); return -1; }

    int32_t comp_id = 0;

    for (int32_t i = 0; i < N; i++) {
        if (visited[i]) continue;

        /* BFS from i */
        int32_t head = 0, tail = 0;
        queue[tail++] = i;
        visited[i] = 1;

        while (head < tail) {
            int32_t u = queue[head++];
            /* Note: we don't have access to sf_node_t from the graph.
             * Store component_id in an external array or return it. */
            (void)u;

            int32_t start = g->offset[u];
            int32_t end   = g->offset[u + 1];
            for (int32_t j = start; j < end; j++) {
                int32_t v = g->adjacency[j];
                if (!visited[v]) {
                    visited[v] = 1;
                    queue[tail++] = v;
                }
            }
        }
        comp_id++;
    }

    /* store component sizes */
    /* We don't mutate sf_node_t.component_id because it's not in sf_graph_t.
     * Return the count only; caller can reconstruct labels if needed. */

    free(visited);
    free(queue);
    return comp_id;
}

int32_t nm_giant_component_size(sf_graph_t *g) {
    if (!g || g->num_nodes == 0) return 0;

    int32_t N = g->num_nodes;
    int32_t *visited = (int32_t *)calloc(N, sizeof(int32_t));
    int32_t *queue   = (int32_t *)malloc(N * sizeof(int32_t));
    if (!visited || !queue) { free(visited); free(queue); return -1; }

    int32_t max_comp_size = 0;

    for (int32_t i = 0; i < N; i++) {
        if (visited[i]) continue;

        int32_t head = 0, tail = 0;
        queue[tail++] = i;
        visited[i] = 1;

        while (head < tail) {
            int32_t u = queue[head++];
            int32_t start = g->offset[u];
            int32_t end   = g->offset[u + 1];
            for (int32_t j = start; j < end; j++) {
                int32_t v = g->adjacency[j];
                if (!visited[v]) {
                    visited[v] = 1;
                    queue[tail++] = v;
                }
            }
        }

        if (tail > max_comp_size) max_comp_size = tail;
    }

    free(visited);
    free(queue);
    return max_comp_size;
}

/* ========================================================================
 * SECTION 10: Robustness — Random Node Removal
 *
 * Removes nodes uniformly at random in steps, recomputes giant component
 * size after each batch removal.
 *
 * For scale-free networks (gamma = 3):
 *   Random removal: S(f) ≈ 1 - f for f close to 1 (highly robust)
 *   The percolation threshold f_c → 1 as N → ∞
 * ======================================================================== */

/* Comparator for sorting integers in descending order.
 * Useful for robustness analysis node ranking.
 * Currently used in targeted/random removal; kept as static utility. */
__attribute__((unused))
static int32_t compare_ints_desc(const void *a, const void *b) {
    return (*(int32_t *)b - *(int32_t *)a);
}

int32_t nm_random_removal(const sf_graph_t *g, double f_step,
                          double **S_out, double **f_out, int32_t *n_steps_out) {
    if (!g || g->num_nodes == 0 || f_step <= 0.0 || f_step >= 1.0)
        return -1;

    int32_t N = g->num_nodes;
    int32_t n_steps = (int32_t)(1.0 / f_step) + 1;

    double *S = (double *)malloc(n_steps * sizeof(double));
    double *f = (double *)malloc(n_steps * sizeof(double));
    if (!S || !f) { free(S); free(f); return -1; }

    /* copy the graph */
    sf_graph_t *g_copy = sf_graph_clone(g);
    if (!g_copy) { free(S); free(f); return -1; }

    /* random permutation of nodes */
    int32_t *order = (int32_t *)malloc(N * sizeof(int32_t));
    if (!order) { sf_graph_free(g_copy); free(S); free(f); return -1; }
    for (int32_t i = 0; i < N; i++) order[i] = i;

    /* Fisher-Yates shuffle (use simple LCG for reproducibility) */
    int32_t seed = 987654321;
    for (int32_t i = N - 1; i > 0; i--) {
        seed = seed * 1103515245 + 12345;
        int32_t j = ((seed >> 16) & 0x7FFFFFFF) % (i + 1);
        int32_t tmp = order[i]; order[i] = order[j]; order[j] = tmp;
    }

    int32_t removed = 0;
    int32_t step = 0;

    /* initial state (f = 0) */
    S[0] = (double)nm_giant_component_size(g_copy) / (double)N;
    f[0] = 0.0;
    step++;

    for (int32_t i = 0; i < N && step < n_steps; i++) {
        /* remove node order[i] */
        int32_t victim = order[i];

        /* mark node as removed by setting degree to -1
         * and removing its adjacency entries */
        int32_t start = g_copy->offset[victim];
        int32_t end   = g_copy->offset[victim + 1];

        /* zero out edges from victim */
        for (int32_t j = start; j < end; j++) {
            int32_t neighbor = g_copy->adjacency[j];
            /* remove victim from neighbor's list (set to -1) */
            int32_t nb_start = g_copy->offset[neighbor];
            int32_t nb_end   = g_copy->offset[neighbor + 1];
            for (int32_t p = nb_start; p < nb_end; p++) {
                if (g_copy->adjacency[p] == victim) {
                    g_copy->adjacency[p] = -1;
                    g_copy->degree[neighbor]--;
                    break;
                }
            }
        }

        g_copy->degree[victim] = -1;  /* mark removed */
        removed++;

        double fr = (double)(i + 1) / (double)N;
        if (fr >= (double)step * f_step) {
            S[step] = (double)nm_giant_component_size(g_copy) / (double)N;
            f[step] = fr;
            step++;
        }
    }

    sf_graph_free(g_copy);
    free(order);

    *S_out = S;
    *f_out = f;
    *n_steps_out = step;
    return 0;
}

/* ========================================================================
 * SECTION 11: Robustness — Targeted (Degree-Based) Removal
 * ======================================================================== */

int32_t nm_targeted_removal(const sf_graph_t *g, double f_step,
                            double **S_out, double **f_out,
                            int32_t *n_steps_out) {
    if (!g || g->num_nodes == 0 || f_step <= 0.0 || f_step >= 1.0)
        return -1;

    int32_t N = g->num_nodes;
    int32_t n_steps = (int32_t)(1.0 / f_step) + 1;

    double *S = (double *)malloc(n_steps * sizeof(double));
    double *f = (double *)malloc(n_steps * sizeof(double));
    if (!S || !f) { free(S); free(f); return -1; }

    /* sort nodes by decreasing degree */
    typedef struct { int32_t id; int32_t deg; } id_deg_t;
    id_deg_t *sorted = (id_deg_t *)malloc(N * sizeof(id_deg_t));
    if (!sorted) { free(S); free(f); return -1; }
    for (int32_t i = 0; i < N; i++) {
        sorted[i].id = i;
        sorted[i].deg = g->degree[i];
    }

    /* simple sort by degree descending */
    for (int32_t i = 1; i < N; i++) {
        id_deg_t key = sorted[i];
        int32_t j = i - 1;
        while (j >= 0 && sorted[j].deg < key.deg) {
            sorted[j + 1] = sorted[j];
            j--;
        }
        sorted[j + 1] = key;
    }

    /* copy graph */
    sf_graph_t *g_copy = sf_graph_clone(g);
    if (!g_copy) { free(sorted); free(S); free(f); return -1; }

    int32_t step = 0;
    S[0] = (double)nm_giant_component_size(g_copy) / (double)N;
    f[0] = 0.0;
    step++;

    for (int32_t idx = 0; idx < N && step < n_steps; idx++) {
        int32_t victim = sorted[idx].id;

        /* remove victim's edges */
        int32_t start = g_copy->offset[victim];
        int32_t end   = g_copy->offset[victim + 1];
        for (int32_t j = start; j < end; j++) {
            int32_t neighbor = g_copy->adjacency[j];
            int32_t nb_start = g_copy->offset[neighbor];
            int32_t nb_end   = g_copy->offset[neighbor + 1];
            for (int32_t p = nb_start; p < nb_end; p++) {
                if (g_copy->adjacency[p] == victim) {
                    g_copy->adjacency[p] = -1;
                    g_copy->degree[neighbor]--;
                    break;
                }
            }
        }
        g_copy->degree[victim] = -1;

        double fr = (double)(idx + 1) / (double)N;
        if (fr >= (double)step * f_step) {
            S[step] = (double)nm_giant_component_size(g_copy) / (double)N;
            f[step] = fr;
            step++;
        }
    }

    sf_graph_free(g_copy);
    free(sorted);

    *S_out = S;
    *f_out = f;
    *n_steps_out = step;
    return 0;
}

/* ========================================================================
 * SECTION 12: Percolation Threshold
 *
 * For the configuration model:
 *   p_c = <k> / (<k^2> - <k>)
 *
 * If <k^2> diverges (gamma <= 3), p_c = 0 (no percolation threshold
 * for random removal — the network is always connected above some size).
 *
 * Reference: Cohen et al., Phys. Rev. Lett. 85, 4626 (2000)
 * ======================================================================== */

double nm_percolation_threshold(const sf_graph_t *g) {
    if (!g || g->num_nodes == 0) return 1.0;

    double sum_k = 0.0, sum_k2 = 0.0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        double k = (double)g->degree[i];
        sum_k += k;
        sum_k2 += k * k;
    }

    double mean_k = sum_k / (double)g->num_nodes;
    double mean_k2 = sum_k2 / (double)g->num_nodes;
    double denom = mean_k2 - mean_k;

    if (denom <= 0.0) return 0.0;  /* diverging second moment */

    double pc = mean_k / denom;
    if (pc > 1.0) pc = 1.0;
    if (pc < 0.0) pc = 0.0;
    return pc;
}

/* ========================================================================
 * SECTION 13: Critical Fraction Estimation
 * ======================================================================== */

double nm_critical_fraction(const double *S, const double *f, int32_t n_steps) {
    if (!S || !f || n_steps < 2) return 1.0;

    for (int32_t i = 0; i < n_steps; i++) {
        if (S[i] < 0.01) {
            /* linear interpolation */
            if (i == 0) return f[0];
            double t = (0.01 - S[i - 1]) / (S[i] - S[i - 1]);
            return f[i - 1] + t * (f[i] - f[i - 1]);
        }
    }
    return 1.0;
}

/* ========================================================================
 * SECTION 14: Assortativity Coefficient
 *
 * r = [ sum_e jk - M^{-1} * (sum_e (j+k)/2)^2 ] /
 *     [ sum_e (j^2 + k^2)/2 - M^{-1} * (sum_e (j+k)/2)^2 ]
 *
 * where j, k are the degrees of the endpoints of edge e,
 * and M is the number of edges.
 *
 * Reference: Newman, Phys. Rev. Lett. 89, 208701 (2002)
 * ======================================================================== */

double nm_assortativity(const sf_graph_t *g) {
    if (!g || g->num_edges == 0) return 0.0;

    double sum_jk = 0.0, sum_jk_sum = 0.0, sum_j2k2 = 0.0;
    double M = (double)g->num_edges;

    for (int32_t u = 0; u < g->num_nodes; u++) {
        int32_t start = g->offset[u];
        int32_t end   = g->offset[u + 1];

        /* only process edges u < v to count each undirected edge once */
        for (int32_t j = start; j < end; j++) {
            int32_t v = g->adjacency[j];
            if (u < v) {  /* avoid double-counting */
                if (v < 0) continue;
                double ju = (double)g->degree[u];
                double jv = (double)g->degree[v];
                sum_jk += ju * jv;
                sum_jk_sum += ju + jv;
                sum_j2k2 += ju * ju + jv * jv;
            }
        }
    }

    /* edge-based sums */
    sum_jk_sum /= 2.0;  /* (j+k)/2 average */
    sum_j2k2 /= 2.0;     /* (j^2 + k^2)/2 average */

    double num = sum_jk - sum_jk_sum * sum_jk_sum / M;
    double denom = sum_j2k2 - sum_jk_sum * sum_jk_sum / M;

    if (fabs(denom) < 1e-12) return 0.0;

    double r = num / denom;
    if (r > 1.0) r = 1.0;
    if (r < -1.0) r = -1.0;
    return r;
}

/* ========================================================================
 * SECTION 15: Degree-Degree Correlation Matrix E_{jk}
 * ======================================================================== */

int32_t nm_degree_degree_correlation(const sf_graph_t *g, double **ddc,
                                     int32_t *size) {
    if (!g || !ddc || !size) return -1;

    /* find max degree */
    int32_t max_k = 0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        if (g->degree[i] > max_k) max_k = g->degree[i];
    }

    int32_t K = max_k + 1;
    int32_t total_elements = K * K;

    double *mat = (double *)calloc(total_elements, sizeof(double));
    if (!mat) return -1;

    int64_t total_edges_sampled = 0;

    for (int32_t u = 0; u < g->num_nodes; u++) {
        int32_t d_u = g->degree[u];
        if (d_u < 0) continue;
        int32_t start = g->offset[u];
        int32_t end   = g->offset[u + 1];
        for (int32_t j = start; j < end; j++) {
            int32_t v = g->adjacency[j];
            if (v < 0 || v < u) continue;
            int32_t d_v = g->degree[v];
            if (d_v < 0) continue;
            mat[d_u * K + d_v]++;
            mat[d_v * K + d_u]++;  /* symmetric */
            total_edges_sampled++;
        }
    }

    /* normalize */
    if (total_edges_sampled > 0) {
        for (int32_t i = 0; i < total_elements; i++) {
            mat[i] /= (double)(2 * total_edges_sampled);
        }
    }

    *ddc = mat;
    *size = K;
    return 0;
}
