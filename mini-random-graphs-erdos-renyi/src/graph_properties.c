/**
 * @file graph_properties.c
 * @brief Graph Property Computation for Erd?s?R?nyi Random Graphs
 *
 * Implements BFS-based component decomposition, connectivity testing,
 * degree distribution analysis, triangle counting, percolation
 * robustness, and assortativity.
 *
 * Key algorithms:
 *   - BFS for component labeling (O(n+m))
 *   - Stoer-Wagner minimum cut (O(n?))
 *   - Triangle counting via node-iterator (O(n?d?))
 *   - Degree assortativity (Newman, 2002)
 *
 * Reference: Cormen, Leiserson, Rivest, Stein, "Introduction to Algorithms" (3rd ed.)
 * Reference: Newman, "Networks" (2nd ed., 2018)
 * Reference: Stoer & Wagner, "A simple min-cut algorithm" (1997), J. ACM
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include "erdos_renyi.h"
#include "random_graph_properties.h"

/*
 * ==========================================================================
 * BFS Component Decomposition
 * ==========================================================================
 */

/**
 * Helper: BFS from vertex start, labeling all reachable vertices
 *         with the given component ID.
 *
 * Knowledge point (L5): BFS is the fundamental graph traversal algorithm
 * for unweighted graphs. It visits vertices in order of increasing
 * distance from the source, making it ideal for component decomposition
 * and shortest-path computation in unweighted graphs.
 */
static void bfs_label(const erdos_renyi_graph_t *g, int start,
                      int *comp_id, int comp_label) {
    int n = g->n;
    int *queue = (int *)malloc((size_t)n * sizeof(int));
    if (!queue) return;

    int front = 0, back = 0;
    queue[back++] = start;
    comp_id[start] = comp_label;

    while (front < back) {
        int v = queue[front++];
        for (int w = 0; w < n; w++) {
            if (g->adj[v][w] && comp_id[w] == -1) {
                comp_id[w] = comp_label;
                queue[back++] = w;
            }
        }
    }
    free(queue);
}

component_info_t *er_component_info(const erdos_renyi_graph_t *g, component_info_t *info) {
    if (!g) return NULL;

    component_info_t *ci = info;
    if (!ci) {
        ci = (component_info_t *)calloc(1, sizeof(component_info_t));
        if (!ci) return NULL;
    }

    int n = g->n;
    ci->comp_id = (int *)malloc((size_t)n * sizeof(int));
    if (!ci->comp_id) {
        if (!info) free(ci);
        return NULL;
    }

    /* Initialize all vertices as unvisited */
    for (int i = 0; i < n; i++) {
        ci->comp_id[i] = -1;
    }

    /* Run BFS from each unvisited vertex */
    ci->n_components = 0;
    for (int i = 0; i < n; i++) {
        if (ci->comp_id[i] == -1) {
            bfs_label(g, i, ci->comp_id, ci->n_components);
            ci->n_components++;
        }
    }

    /* Count component sizes */
    ci->comp_size = (int *)calloc((size_t)ci->n_components, sizeof(int));
    if (!ci->comp_size) {
        free(ci->comp_id);
        if (!info) free(ci);
        return NULL;
    }

    for (int i = 0; i < n; i++) {
        ci->comp_size[ci->comp_id[i]]++;
    }

    /* Find largest component */
    ci->largest_size = 0;
    for (int c = 0; c < ci->n_components; c++) {
        if (ci->comp_size[c] > ci->largest_size) {
            ci->largest_size = ci->comp_size[c];
        }
    }
    ci->largest_frac = (double)ci->largest_size / n;
    ci->is_connected = (ci->n_components == 1);
    ci->giant_exists = (ci->largest_size > n / log2((double)n + 1.0) + 1);

    return ci;
}

void comp_info_free(component_info_t *info) {
    if (!info) return;
    free(info->comp_id);
    free(info->comp_size);
    free(info);
}

bool er_is_connected(const erdos_renyi_graph_t *g) {
    if (!g) return false;
    component_info_t *ci = er_component_info(g, NULL);
    if (!ci) return false;
    bool connected = ci->is_connected;
    comp_info_free(ci);
    return connected;
}

double er_giant_component_frac(const component_info_t *comp, int *giant_id) {
    if (!comp || comp->n_components == 0) {
        if (giant_id) *giant_id = -1;
        return 0.0;
    }

    int max_id = 0;
    int max_size = comp->comp_size[0];
    for (int c = 1; c < comp->n_components; c++) {
        if (comp->comp_size[c] > max_size) {
            max_size = comp->comp_size[c];
            max_id = c;
        }
    }

    if (giant_id) *giant_id = max_id;
    return comp->largest_frac;
}

bool er_has_giant_component(const erdos_renyi_graph_t *g, const component_info_t *comp) {
    if (!g || !comp) return false;
    int n = g->n;
    /*
     * A component is considered "giant" if its size exceeds n / log2(n).
     * This is a standard criterion in random graph theory.
     *
     * For n=100, threshold ? 100/6.6 ? 15
     * For n=1000, threshold ? 1000/10 ? 100
     */
    double threshold = (n > 2) ? n / log2((double)n) : 1.0;
    return comp->largest_size > threshold;
}

int *er_component_size_distribution(const component_info_t *comp, int *max_size) {
    if (!comp || !max_size) return NULL;

    *max_size = 0;
    for (int c = 0; c < comp->n_components; c++) {
        if (comp->comp_size[c] > *max_size) {
            *max_size = comp->comp_size[c];
        }
    }

    int *csd = (int *)calloc((size_t)(*max_size + 1), sizeof(int));
    if (!csd) return NULL;

    for (int c = 0; c < comp->n_components; c++) {
        csd[comp->comp_size[c]]++;
    }

    return csd;
}

int *er_find_isolated_vertices(const erdos_renyi_graph_t *g, int *n_isol) {
    if (!g || !n_isol) return NULL;

    /* Ensure degrees are computed */
    erdos_renyi_graph_t *g_mutable = (erdos_renyi_graph_t *)g;
    if (!g->degree_computed) {
        er_compute_degrees(g_mutable);
    }

    /* Count isolated vertices (degree 0) */
    *n_isol = 0;
    for (int i = 0; i < g->n; i++) {
        if (g->degree[i] == 0) (*n_isol)++;
    }

    if (*n_isol == 0) return NULL;

    int *isolated = (int *)malloc((size_t)(*n_isol) * sizeof(int));
    if (!isolated) {
        *n_isol = 0;
        return NULL;
    }

    int idx = 0;
    for (int i = 0; i < g->n; i++) {
        if (g->degree[i] == 0) {
            isolated[idx++] = i;
        }
    }

    return isolated;
}

/*
 * ==========================================================================
 * Degree Distribution
 * ==========================================================================
 */

degree_dist_t *er_degree_distribution(const erdos_renyi_graph_t *g, degree_dist_t *dist) {
    if (!g) return NULL;

    /* Ensure degrees are computed */
    erdos_renyi_graph_t *g_mutable = (erdos_renyi_graph_t *)g;
    er_compute_degrees(g_mutable);

    degree_dist_t *dd = dist;
    if (!dd) {
        dd = (degree_dist_t *)calloc(1, sizeof(degree_dist_t));
        if (!dd) return NULL;
    }

    int n = g->n;
    dd->n = n;

    /* Find min and max degree */
    dd->max_degree = 0;
    dd->min_degree = n;
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        int d = g->degree[i];
        sum += d;
        if (d > dd->max_degree) dd->max_degree = d;
        if (d < dd->min_degree) dd->min_degree = d;
    }
    dd->mean_degree = sum / n;

    /* Compute variance */
    double sum_sq = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = g->degree[i] - dd->mean_degree;
        sum_sq += diff * diff;
    }
    dd->variance = sum_sq / n;

    /* Build histogram and PMF */
    int hlen = dd->max_degree + 1;
    dd->histogram = (int *)calloc((size_t)hlen, sizeof(int));
    dd->pmf = (double *)calloc((size_t)hlen, sizeof(double));
    if (!dd->histogram || !dd->pmf) {
        free(dd->histogram);
        free(dd->pmf);
        if (!dist) free(dd);
        return NULL;
    }

    for (int i = 0; i < n; i++) {
        dd->histogram[g->degree[i]]++;
    }
    for (int k = 0; k < hlen; k++) {
        dd->pmf[k] = (double)dd->histogram[k] / n;
    }

    /* Theoretical expectations for G(n,p) */
    if (g->p >= 0.0) {
        dd->expected_mean = (n - 1.0) * g->p;
        dd->expected_var  = (n - 1.0) * g->p * (1.0 - g->p);
    } else {
        dd->expected_mean = dd->mean_degree;
        dd->expected_var  = dd->variance;
    }

    return dd;
}

void degree_dist_free(degree_dist_t *dist) {
    if (!dist) return;
    free(dist->histogram);
    free(dist->pmf);
    free(dist);
}

void er_print_degree_distribution(const degree_dist_t *dist) {
    if (!dist) return;

    printf("=== Degree Distribution ===\n");
    printf("n = %d,  range: [%d, %d]\n", dist->n, dist->min_degree, dist->max_degree);
    printf("Mean = %.4f (expected: %.4f)\n", dist->mean_degree, dist->expected_mean);
    printf("Var  = %.4f (expected: %.4f)\n", dist->variance, dist->expected_var);
    printf("\n  k   count    P(k)\n");
    printf(" ---  ------   --------\n");
    for (int k = 0; k <= dist->max_degree && k < 30; k++) {
        if (dist->histogram[k] > 0 || k <= dist->max_degree) {
            printf(" %3d  %6d   %.6f\n", k, dist->histogram[k], dist->pmf[k]);
        }
    }
    if (dist->max_degree >= 30) {
        printf(" ... (truncated, max_degree = %d)\n", dist->max_degree);
    }
    printf("==========================\n");
}

/*
 * ==========================================================================
 * Degree Assortativity (Newman, 2002)
 * ==========================================================================
 */

double er_assortativity(const erdos_renyi_graph_t *g) {
    if (!g || g->m == 0) return 0.0;

    erdos_renyi_graph_t *gm = (erdos_renyi_graph_t *)g;
    er_compute_degrees(gm);

    int m = g->m;
    double s1 = 0.0, s2 = 0.0, s3 = 0.0;

    /*
     * Assortativity formula (Newman, 2002, Phys. Rev. Lett. 89, 208701):
     *
     * r = [m^{-1} ?_{e={u,v}} k_u k_v - (m^{-1} ?_e (k_u+k_v)/2)?]
     *   / [m^{-1} ?_e (k_u?+k_v?)/2 - (m^{-1} ?_e (k_u+k_v)/2)?]
     *
     * where each sum runs over all edges.
     *
     * Knowledge point (L3): Assortativity quantifies degree homophily ?
     * the tendency of vertices to connect to others with similar degree.
     */
    for (int i = 0; i < g->n; i++) {
        for (int j = i + 1; j < g->n; j++) {
            if (g->adj[i][j]) {
                int ki = g->degree[i];
                int kj = g->degree[j];
                s1 += (double)ki * kj;
                s2 += (ki + kj) / 2.0;
                s3 += (ki * ki + kj * kj) / 2.0;
            }
        }
    }

    double numerator   = s1 / m - (s2 / m) * (s2 / m);
    double denominator = s3 / m - (s2 / m) * (s2 / m);

    if (fabs(denominator) < 1e-15) return 0.0;
    return numerator / denominator;
}

/*
 * ==========================================================================
 * Edge Connectivity ? Stoer-Wagner Minimum Cut
 * ==========================================================================
 */

/**
 * Stoer-Wagner minimum cut algorithm.
 *
 * Finds the global minimum edge cut of an undirected weighted graph.
 * For unweighted graphs (ours), all edge weights are either 0 or 1.
 *
 * Reference: Stoer & Wagner, J. ACM 44(4), 585-591 (1997).
 *
 * Knowledge point (L5): Minimum cut algorithms quantify graph
 * resilience ? the minimum number of edges whose removal disconnects
 * the graph. For ER graphs, edge connectivity ? minimum degree
 * with high probability when p >> log n / n.
 */
int er_edge_connectivity(const erdos_renyi_graph_t *g) {
    if (!g || g->n < 2) return 0;

    int n = g->n;

    /* Build weight matrix for Stoer-Wagner */
    int **w = (int **)malloc((size_t)n * sizeof(int *));
    if (!w) return -1;
    for (int i = 0; i < n; i++) {
        w[i] = (int *)calloc((size_t)n, sizeof(int));
        if (!w[i]) {
            for (int j = 0; j < i; j++) free(w[j]);
            free(w);
            return -1;
        }
        for (int j = 0; j < n; j++) {
            w[i][j] = (g->adj[i][j] != 0) ? 1 : 0;
        }
    }

    int *v = (int *)malloc((size_t)n * sizeof(int));
    bool *in_A = (bool *)malloc((size_t)n * sizeof(bool));
    int *wt = (int *)malloc((size_t)n * sizeof(int));
    if (!v || !in_A || !wt) {
        free(v); free(in_A); free(wt);
        for (int i = 0; i < n; i++) free(w[i]);
        free(w);
        return -1;
    }

    for (int i = 0; i < n; i++) v[i] = i;

    int best_cut = INT_MAX;
    int remaining = n;

    while (remaining > 1) {
        /* Initialize */
        for (int i = 0; i < remaining; i++) {
            in_A[i] = false;
            wt[i] = 0;
        }

        int prev = -1;
        /* Minimum cut phase */
        for (int i = 0; i < remaining; i++) {
            /* Select the most tightly connected vertex not yet in A */
            int sel = -1;
            for (int j = 0; j < remaining; j++) {
                if (!in_A[j] && (sel == -1 || wt[j] > wt[sel])) {
                    sel = j;
                }
            }
            if (sel == -1) break;

            if (i == remaining - 1) {
                /* Found s and t of the phase */
                int s = prev, t = sel;
                int cut_of_phase = wt[t];
                if (cut_of_phase < best_cut) {
                    best_cut = cut_of_phase;
                }

                /* Merge s and t */
                for (int j = 0; j < remaining; j++) {
                    w[v[s]][v[j]] += w[v[t]][v[j]];
                    w[v[j]][v[s]] = w[v[s]][v[j]];
                }
                /* Remove t by swapping with last */
                v[t] = v[remaining - 1];
            } else {
                in_A[sel] = true;
                prev = sel;
                /* Update weights */
                for (int j = 0; j < remaining; j++) {
                    if (!in_A[j]) {
                        wt[j] += w[v[sel]][v[j]];
                    }
                }
            }
        }
        remaining--;
    }

    for (int i = 0; i < n; i++) free(w[i]);
    free(w); free(v); free(in_A); free(wt);

    return best_cut;
}

/*
 * ==========================================================================
 * Menger's Vertex Connectivity via Max-Flow Reduction
 * ==========================================================================
 */

/**
 * Ford-Fulkerson DFS-based augmenting path for max flow.
 * Used here for vertex connectivity computation.
 */
static bool dfs_augment(int n, int **cap, int *parent, bool *visited, int s, int t) {
    if (s == t) return true;
    visited[s] = true;

    for (int v = 0; v < n; v++) {
        if (!visited[v] && cap[s][v] > 0) {
            parent[v] = s;
            if (dfs_augment(n, cap, parent, visited, v, t)) {
                return true;
            }
        }
    }
    return false;
}

static int max_flow(int n, int **cap, int s, int t) {
    int *parent = (int *)malloc((size_t)n * sizeof(int));
    bool *visited = (bool *)malloc((size_t)n * sizeof(bool));
    if (!parent || !visited) {
        free(parent); free(visited);
        return -1;
    }

    int flow = 0;

    while (true) {
        for (int i = 0; i < n; i++) { parent[i] = -1; visited[i] = false; }

        if (!dfs_augment(n, cap, parent, visited, s, t)) break;

        /* Find bottleneck capacity */
        int bottle = INT_MAX;
        for (int v = t; v != s; v = parent[v]) {
            int u = parent[v];
            if (cap[u][v] < bottle) bottle = cap[u][v];
        }

        /* Augment flow */
        for (int v = t; v != s; v = parent[v]) {
            int u = parent[v];
            cap[u][v] -= bottle;
            cap[v][u] += bottle;
        }

        flow += bottle;
    }

    free(parent); free(visited);
    return flow;
}

int er_vertex_connectivity(const erdos_renyi_graph_t *g) {
    if (!g || g->n < 2) return 0;

    int n = g->n;
    int vn = 2 * n;  /* Split each vertex into v_in and v_out */

    int **cap = (int **)malloc((size_t)vn * sizeof(int *));
    if (!cap) return -1;
    for (int i = 0; i < vn; i++) {
        cap[i] = (int *)calloc((size_t)vn, sizeof(int));
        if (!cap[i]) {
            for (int j = 0; j < i; j++) free(cap[j]);
            free(cap);
            return -1;
        }
    }

    /* Build flow network: vertex i_in = 2*i, i_out = 2*i+1 */
    for (int i = 0; i < n; i++) {
        /* Internal edge i_in ? i_out with capacity 1 */
        cap[2*i][2*i+1] = 1;
    }

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (g->adj[i][j]) {
                /* i_out ? j_in with infinite (n) capacity */
                cap[2*i+1][2*j] = n;
            }
        }
    }

    /* Try all source-sink pairs for minimum vertex cut */
    int min_cut = INT_MAX;
    for (int s = 0; s < n && min_cut > 0; s++) {
        for (int t = s + 1; t < n && min_cut > 0; t++) {
            if (g->adj[s][t]) continue;  /* Adjacent vertices cannot be disconnected */

            /* Restore capacities */
            int **tmp = (int **)malloc((size_t)vn * sizeof(int *));
            for (int i = 0; i < vn; i++) {
                tmp[i] = (int *)malloc((size_t)vn * sizeof(int));
                memcpy(tmp[i], cap[i], (size_t)vn * sizeof(int));
            }

            int flow = max_flow(vn, tmp, 2*s+1, 2*t);
            if (flow >= 0 && flow < min_cut) min_cut = flow;

            for (int i = 0; i < vn; i++) free(tmp[i]);
            free(tmp);
        }
    }

    for (int i = 0; i < vn; i++) free(cap[i]);
    free(cap);

    return (min_cut == INT_MAX) ? n - 1 : min_cut;
}

/*
 * ==========================================================================
 * Internal: Xorshift64* PRNG (copy for independent module compilation)
 *
 * Xorshift64* (Vigna, 2016) — fast, high-quality 64-bit PRNG.
 * Period: 2^64 - 1.  Used for edge removal randomization in percolation.
 * ==========================================================================
 */

static uint64_t graph_xorshift64_next(uint64_t *state) {
    uint64_t x = *state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    return x * 0x2545F4914F6CDD1DULL;
}

/*
 * ==========================================================================
 * Percolation / Edge Removal Resilience
 * ==========================================================================
 */

void er_percolation_removal(const erdos_renyi_graph_t *g, double q_step, int n_steps,
                            double **largest_frac, double **q_values) {
    if (!g || !largest_frac || !q_values || n_steps <= 0) return;

    int n = g->n;
    *largest_frac = (double *)malloc((size_t)(n_steps + 1) * sizeof(double));
    *q_values     = (double *)malloc((size_t)(n_steps + 1) * sizeof(double));
    if (!*largest_frac || !*q_values) {
        free(*largest_frac); free(*q_values);
        *largest_frac = NULL; *q_values = NULL;
        return;
    }

    uint64_t state = g->seed ^ 0xABCDEF01ULL;

    for (int step = 0; step <= n_steps; step++) {
        double q = step * q_step;
        if (q > 1.0) q = 1.0;
        (*q_values)[step] = q;

        /* Create copy with edges removed with probability q */
        erdos_renyi_graph_t *sub = er_alloc(n, state + (uint64_t)step);
        if (!sub) {
            (*largest_frac)[step] = 0.0;
            continue;
        }

        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (g->adj[i][j]) {
                    /* Keep edge with probability 1-q */
                    double u = (double)((graph_xorshift64_next(&state) >> 11) * 0x1.0p-53);
                    if (u >= q) {
                        sub->adj[i][j] = 1;
                        sub->adj[j][i] = 1;
                        sub->m++;
                    }
                }
            }
        }

        component_info_t *ci = er_component_info(sub, NULL);
        if (ci) {
            (*largest_frac)[step] = ci->largest_frac;
            comp_info_free(ci);
        } else {
            (*largest_frac)[step] = 0.0;
        }

        er_free(sub);
    }
}

/*
 * ==========================================================================
 * Triangle Counting
 * ==========================================================================
 */

long long er_count_triangles(const erdos_renyi_graph_t *g, int method) {
    if (!g || g->n < 3) return 0;

    int n = g->n;
    long long count = 0;

    if (method == 0) {
        /*
         * Method 0: Exact enumeration over all triples.
         * Complexity: O(n?).
         *
         * Count each triangle (i,j,k) exactly once.
         * Knowledge point (L5): Naive triangle counting illustrates
         * the combinatorial explosion that makes graph algorithms
         * challenging on dense graphs.
         */
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (!g->adj[i][j]) continue;
                for (int k = j + 1; k < n; k++) {
                    if (g->adj[i][k] && g->adj[j][k]) {
                        count++;
                    }
                }
            }
        }
    } else {
        /*
         * Method 1: Node-iterator method.
         * Complexity: O(n ? d_max?) ? O(n ? ?d??) for sparse graphs.
         *
         * For each vertex i, consider pairs of its neighbors (j,k)
         * and check if j?k exists.
         *
         * Knowledge point (L5): Node-iterator is more efficient than
         * the naive O(n?) method for sparse graphs where d << n.
         */
        int *deg = (int *)malloc((size_t)n * sizeof(int));
        int **neigh = (int **)malloc((size_t)n * sizeof(int *));
        if (!deg || !neigh) { free(deg); free(neigh); return 0; }

        for (int i = 0; i < n; i++) {
            deg[i] = 0;
            for (int j = 0; j < n; j++) {
                if (g->adj[i][j]) deg[i]++;
            }
            neigh[i] = (int *)malloc((size_t)deg[i] * sizeof(int));
            if (neigh[i]) {
                int pos = 0;
                for (int j = 0; j < n; j++) {
                    if (g->adj[i][j]) neigh[i][pos++] = j;
                }
            }
        }

        for (int i = 0; i < n; i++) {
            for (int a = 0; a < deg[i]; a++) {
                int j = neigh[i][a];
                if (j <= i) continue;
                for (int b = a + 1; b < deg[i]; b++) {
                    int k = neigh[i][b];
                    if (k <= i) continue;
                    if (g->adj[j][k]) count++;
                }
            }
        }

        for (int i = 0; i < n; i++) free(neigh[i]);
        free(neigh);
        free(deg);
    }

    return count;
}

long long er_count_triples(const erdos_renyi_graph_t *g) {
    if (!g) return 0;

    erdos_renyi_graph_t *gm = (erdos_renyi_graph_t *)g;
    er_compute_degrees(gm);

    long long total = 0;
    for (int i = 0; i < g->n; i++) {
        long long k = g->degree[i];
        /* Number of pairs of neighbors of i = C(k, 2) */
        total += k * (k - 1) / 2;
    }

    return total;
}

