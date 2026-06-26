/**
 * network_metrics.c - Comprehensive network metric computations
 *
 * Implements global/local clustering, centrality measures, degree
 * assortativity, community detection (Girvan-Newman), resilience,
 * and spectral properties.
 *
 * Reference: Newman, M.E.J. "Networks: An Introduction", Oxford (2010)
 * Reference: Brandes, U. J. Math. Sociology 25(2), pp. 163-177 (2001)
 */

#include "network_metrics.h"
#include "graph_core.h"
#include "ws_model.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* Forward declarations for functions used before definition */
double local_clustering_coefficient_vertex(const adj_list_t *network, int v);

/* =========================================================================
 * L2: Triangle counting and global clustering
 * ========================================================================= */

int count_triangles(const adj_list_t *network) {
    if (!network) return 0;
    int n = network->n, triangle_count = 0;
    for (int u = 0; u < n; u++) {
        adj_node_t *eu = network->heads[u];
        while (eu) {
            int v = eu->vertex;
            if (v <= u) { eu = eu->next; continue; }
            adj_node_t *nu = network->heads[u];
            while (nu) {
                int w = nu->vertex;
                if (w != v && adj_list_has_edge(network, v, w)) triangle_count++;
                nu = nu->next;
            }
            eu = eu->next;
        }
    }
    return triangle_count / 3;
}

int count_connected_triples(const adj_list_t *network) {
    if (!network) return 0;
    int triple_count = 0;
    for (int i = 0; i < network->n; i++) {
        int k = adj_list_degree(network, i);
        triple_count += k * (k - 1) / 2;
    }
    return triple_count;
}

double global_clustering_triangle_count(const adj_list_t *network) {
    if (!network) return 0.0;
    int triangles = count_triangles(network);
    int triples = count_connected_triples(network);
    if (triples == 0) return 0.0;
    return 3.0 * (double)triangles / (double)triples;
}

double global_clustering_ws_mean(const adj_list_t *network) {
    if (!network || network->n == 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < network->n; i++) {
        sum += local_clustering_coefficient_vertex(network, i);
    }
    return sum / network->n;
}

/* =========================================================================
 * L2: Local clustering coefficient
 * ========================================================================= */

double local_clustering_coefficient_vertex(const adj_list_t *network, int v) {
    if (!network || v < 0 || v >= network->n) return 0.0;
    int k = adj_list_degree(network, v);
    if (k < 2) return 0.0;
    int *neighbors = (int *)malloc((size_t)k * sizeof(int));
    if (!neighbors) return 0.0;
    adj_list_neighbors(network, v, neighbors);
    int edges_among_neighbors = 0;
    for (int a = 0; a < k; a++)
        for (int b = a + 1; b < k; b++)
            if (adj_list_has_edge(network, neighbors[a], neighbors[b]))
                edges_among_neighbors++;
    free(neighbors);
    return 2.0 * (double)edges_among_neighbors / (double)(k * (k - 1));
}

local_clustering_t *local_clustering_all(const adj_list_t *network) {
    if (!network) return NULL;
    local_clustering_t *lc = (local_clustering_t *)malloc(sizeof(local_clustering_t));
    if (!lc) return NULL;
    lc->n = network->n;
    lc->local_cc = (double *)malloc((size_t)network->n * sizeof(double));
    if (!lc->local_cc) { free(lc); return NULL; }
    double sum = 0.0, sumsq = 0.0;
    lc->min_local_cc = 1.0; lc->max_local_cc = 0.0;
    for (int i = 0; i < network->n; i++) {
        double ci = local_clustering_coefficient_vertex(network, i);
        lc->local_cc[i] = ci; sum += ci; sumsq += ci * ci;
        if (ci < lc->min_local_cc) lc->min_local_cc = ci;
        if (ci > lc->max_local_cc) lc->max_local_cc = ci;
    }
    lc->mean_local_cc = sum / network->n;
    lc->variance_local_cc = (sumsq / network->n) - (lc->mean_local_cc * lc->mean_local_cc);
    if (lc->variance_local_cc < 0.0) lc->variance_local_cc = 0.0;
    return lc;
}

void local_clustering_free(local_clustering_t *lc) {
    if (!lc) return;
    free(lc->local_cc); free(lc);
}

double *clustering_distribution(const local_clustering_t *lc, int nbins) {
    if (!lc || nbins < 1) return NULL;
    double *hist = (double *)calloc((size_t)nbins, sizeof(double));
    if (!hist) return NULL;
    for (int i = 0; i < lc->n; i++) {
        int bin = (int)(lc->local_cc[i] * nbins);
        if (bin >= nbins) bin = nbins - 1;
        if (bin < 0) bin = 0;
        hist[bin] += 1.0;
    }
    for (int b = 0; b < nbins; b++) hist[b] /= lc->n;
    return hist;
}

/* =========================================================================
 * L5: Betweenness centrality - Brandes algorithm (2001)
 * Complexity: O(n*m) for unweighted graphs
 * ========================================================================= */

typedef struct pred_node_t { int v; struct pred_node_t *next; } pred_node_t;

double *betweenness_centrality(const adj_list_t *network) {
    if (!network || network->n == 0) return NULL;
    int n = network->n;
    double *bc = (double *)calloc((size_t)n, sizeof(double));
    if (!bc) return NULL;
    int *sigma = (int *)malloc((size_t)n * sizeof(int));
    double *delta = (double *)malloc((size_t)n * sizeof(double));
    int *dist = (int *)malloc((size_t)n * sizeof(int));
    int *queue = (int *)malloc((size_t)n * sizeof(int));
    int *stack = (int *)malloc((size_t)n * sizeof(int));
    pred_node_t **pred = (pred_node_t **)calloc((size_t)n, sizeof(pred_node_t *));
    if (!sigma || !delta || !dist || !queue || !stack || !pred) {
        free(sigma); free(delta); free(dist); free(queue); free(stack);
        if (pred) {
            for (int i = 0; i < n; i++) {
                pred_node_t *p = pred[i];
                while (p) { pred_node_t *t = p->next; free(p); p = t; }
            }
            free(pred);
        }
        free(bc); return NULL;
    }
    for (int s = 0; s < n; s++) {
        for (int i = 0; i < n; i++) {
            sigma[i] = 0; dist[i] = -1; delta[i] = 0.0;
            pred_node_t *p = pred[i];
            while (p) { pred_node_t *t = p->next; free(p); p = t; }
            pred[i] = NULL;
        }
        sigma[s] = 1; dist[s] = 0;
        int q_head = 0, q_tail = 0, s_top = 0;
        queue[q_tail++] = s;
        while (q_head < q_tail) {
            int v = queue[q_head++]; stack[s_top++] = v;
            adj_node_t *neighbor = network->heads[v];
            while (neighbor) {
                int w = neighbor->vertex;
                if (dist[w] < 0) { dist[w] = dist[v] + 1; queue[q_tail++] = w; }
                if (dist[w] == dist[v] + 1) {
                    sigma[w] += sigma[v];
                    pred_node_t *pn = (pred_node_t *)malloc(sizeof(pred_node_t));
                    if (pn) { pn->v = v; pn->next = pred[w]; pred[w] = pn; }
                }
                neighbor = neighbor->next;
            }
        }
        while (s_top > 0) {
            int w = stack[--s_top];
            pred_node_t *pn = pred[w];
            while (pn) {
                int v = pn->v;
                delta[v] += ((double)sigma[v] / (double)sigma[w]) * (1.0 + delta[w]);
                pn = pn->next;
            }
            if (w != s) bc[w] += delta[w];
        }
    }
    for (int i = 0; i < n; i++) bc[i] /= 2.0;
    free(sigma); free(delta); free(dist); free(queue); free(stack); free(pred);
    return bc;
}

/* =========================================================================
 * L2: Closeness centrality
 * ========================================================================= */

double *closeness_centrality(const adj_list_t *network) {
    if (!network || network->n == 0) return NULL;
    int n = network->n;
    double *cc = (double *)malloc((size_t)n * sizeof(double));
    if (!cc) return NULL;
    for (int i = 0; i < n; i++) {
        bfs_result_t *bfs = bfs_run_adjlist(network, i);
        if (!bfs) { cc[i] = 0.0; continue; }
        double sum_dist = 0.0; int reachable = 0;
        for (int j = 0; j < n; j++) {
            if (j != i && bfs->dist[j] > 0) { sum_dist += bfs->dist[j]; reachable++; }
        }
        cc[i] = (sum_dist > 0.0) ? (double)reachable / sum_dist : 0.0;
        bfs_result_free(bfs);
    }
    return cc;
}

/* =========================================================================
 * L2: Eigenvector centrality - Power iteration on adjacency matrix
 * ========================================================================= */

double *eigenvector_centrality(const adj_matrix_t *mat, int max_iter, double tol) {
    if (!mat || mat->n == 0) return NULL;
    int n = mat->n;
    if (max_iter <= 0) max_iter = 100;
    if (tol <= 0.0) tol = 1e-6;
    double *x = (double *)malloc((size_t)n * sizeof(double));
    double *x_new = (double *)malloc((size_t)n * sizeof(double));
    if (!x || !x_new) { free(x); free(x_new); return NULL; }
    for (int i = 0; i < n; i++) x[i] = 1.0 / sqrt((double)n);
    for (int iter = 0; iter < max_iter; iter++) {
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++)
                if (adj_matrix_get(mat, i, j)) sum += x[j];
            x_new[i] = sum;
        }
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += x_new[i] * x_new[i];
        norm = sqrt(norm);
        if (norm < 1e-15) break;
        double max_diff = 0.0;
        for (int i = 0; i < n; i++) {
            x_new[i] /= norm;
            double diff = fabs(x_new[i] - x[i]);
            if (diff > max_diff) max_diff = diff;
            x[i] = x_new[i];
        }
        if (max_diff < tol) break;
    }
    free(x_new); return x;
}

/* =========================================================================
 * L2: PageRank centrality (Brin & Page, 1998)
 * ========================================================================= */

double *pagerank(const adj_list_t *network, double damping, int max_iter, double tol) {
    if (!network || network->n == 0) return NULL;
    int n = network->n;
    if (damping <= 0.0 || damping > 1.0) damping = 0.85;
    if (max_iter <= 0) max_iter = 100;
    if (tol <= 0.0) tol = 1e-6;
    double *pr = (double *)malloc((size_t)n * sizeof(double));
    double *pr_new = (double *)malloc((size_t)n * sizeof(double));
    if (!pr || !pr_new) { free(pr); free(pr_new); return NULL; }
    double init_val = 1.0 / (double)n;
    for (int i = 0; i < n; i++) pr[i] = init_val;
    double teleport = (1.0 - damping) / (double)n;
    for (int iter = 0; iter < max_iter; iter++) {
        for (int i = 0; i < n; i++) pr_new[i] = teleport;
        for (int i = 0; i < n; i++) {
            int outdeg = adj_list_degree(network, i);
            if (outdeg == 0) {
                for (int j = 0; j < n; j++) pr_new[j] += damping * pr[i] / n;
            } else {
                double share = damping * pr[i] / outdeg;
                adj_node_t *neighbor = network->heads[i];
                while (neighbor) {
                    pr_new[neighbor->vertex] += share;
                    neighbor = neighbor->next;
                }
            }
        }
        double max_diff = 0.0;
        for (int i = 0; i < n; i++) {
            double diff = fabs(pr_new[i] - pr[i]);
            if (diff > max_diff) max_diff = diff;
            pr[i] = pr_new[i];
        }
        if (max_diff < tol) break;
    }
    free(pr_new); return pr;
}

/* =========================================================================
 * L2: Degree assortativity (Newman, 2002)
 * ========================================================================= */

double degree_assortativity(const adj_list_t *network) {
    if (!network || network->m == 0) return 0.0;
    double sum_xy = 0.0, sum_xpy = 0.0, sum_x2py2 = 0.0;
    int edge_count = 0, n = network->n;
    int *deg = (int *)malloc((size_t)n * sizeof(int));
    if (!deg) return 0.0;
    for (int i = 0; i < n; i++) deg[i] = adj_list_degree(network, i);
    for (int i = 0; i < n; i++) {
        adj_node_t *neighbor = network->heads[i];
        while (neighbor) {
            int j = neighbor->vertex;
            if (i < j) {
                sum_xy += (double)deg[i] * deg[j];
                sum_xpy += (double)(deg[i] + deg[j]);
                sum_x2py2 += (double)(deg[i]*deg[i] + deg[j]*deg[j]);
                edge_count++;
            }
            neighbor = neighbor->next;
        }
    }
    free(deg);
    if (edge_count == 0) return 0.0;
    double inv_m = 1.0 / edge_count;
    double numer = inv_m * sum_xy - (0.5 * inv_m * sum_xpy) * (0.5 * inv_m * sum_xpy);
    double denom = 0.5 * inv_m * sum_x2py2 - (0.5 * inv_m * sum_xpy) * (0.5 * inv_m * sum_xpy);
    if (fabs(denom) < 1e-15) return 0.0;
    return numer / denom;
}

/* =========================================================================
 * L8: Girvan-Newman community detection (2002)
 * ========================================================================= */

community_result_t *girvan_newman_communities(const adj_list_t *network, int target_k) {
    if (!network || target_k < 2) return NULL;
    int n = network->n;
    community_result_t *result = (community_result_t *)malloc(sizeof(community_result_t));
    if (!result) return NULL;
    result->n = n;
    result->membership = (int *)malloc((size_t)n * sizeof(int));
    result->community_sizes = NULL;
    result->n_communities = 0; result->modularity = 0.0;
    if (!result->membership) { free(result); return NULL; }
    adj_list_t *working = adj_list_clone(network);
    if (!working) { free(result->membership); free(result); return NULL; }
    int count_components = 1, max_iterations = n * 2, iter = 0;
    while (count_components < target_k && iter < max_iterations && working->m > 0) {
        double *node_bc = betweenness_centrality(working);
        if (!node_bc) break;
        double max_bc_sum = -1.0; int best_u = -1, best_v = -1;
        for (int i = 0; i < n; i++) {
            adj_node_t *neighbor = working->heads[i];
            while (neighbor) {
                int j = neighbor->vertex;
                if (i < j && node_bc[i] + node_bc[j] > max_bc_sum) {
                    max_bc_sum = node_bc[i] + node_bc[j];
                    best_u = i; best_v = j;
                }
                neighbor = neighbor->next;
            }
        }
        free(node_bc);
        if (best_u < 0) break;
        adj_list_remove_edge(working, best_u, best_v);
        int *visited = (int *)calloc((size_t)n, sizeof(int));
        if (!visited) break;
        count_components = 0;
        for (int i = 0; i < n; i++) {
            if (!visited[i]) {
                count_components++;
                bfs_result_t *bfs = bfs_run_adjlist(working, i);
                if (bfs) {
                    for (int j = 0; j < n; j++)
                        if (bfs->dist[j] >= 0) visited[j] = count_components;
                    bfs_result_free(bfs);
                }
            }
        }
        for (int i = 0; i < n; i++) result->membership[i] = visited[i] - 1;
        free(visited); iter++;
    }
    result->n_communities = count_components;
    result->community_sizes = (int *)calloc((size_t)count_components, sizeof(int));
    if (result->community_sizes)
        for (int i = 0; i < n; i++) {
            int c = result->membership[i];
            if (c >= 0 && c < count_components) result->community_sizes[c]++;
        }
    result->modularity = compute_modularity(network, result->membership, count_components);
    adj_list_free(working);
    return result;
}

void community_result_free(community_result_t *result) {
    if (!result) return;
    free(result->membership); free(result->community_sizes); free(result);
}

double compute_modularity(const adj_list_t *network, const int *membership, int n_communities) {
    if (!network || !membership || network->m == 0) return 0.0;
    (void)n_communities;
    int n = network->n;
    double two_m = 2.0 * network->m;
    int *deg = (int *)malloc((size_t)n * sizeof(int));
    if (!deg) return 0.0;
    for (int i = 0; i < n; i++) deg[i] = adj_list_degree(network, i);
    double Q = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (membership[i] == membership[j]) {
                int a_ij = adj_list_has_edge(network, i, j) ? 1 : 0;
                double expected = (double)(deg[i] * deg[j]) / two_m;
                Q += (a_ij - expected);
            }
    free(deg);
    return Q / two_m;
}

/* =========================================================================
 * L8: Network resilience - random failure and targeted attack
 * ========================================================================= */

static uint32_t lcg_state = 12345;
static void lcg_seed(int seed) { lcg_state = (uint32_t)seed; }
static uint32_t lcg_rand(void) { lcg_state = lcg_state * 1103515245U + 12345U; return lcg_state; }

int random_failure_resilience(const adj_list_t *network, double f, int seed) {
    if (!network || f < 0.0 || f > 1.0) return 0;
    int n = network->n, to_remove = (int)(f * n);
    if (to_remove <= 0) return n;
    if (to_remove >= n) return 0;
    adj_list_t *working = adj_list_clone(network);
    if (!working) return 0;
    lcg_seed(seed);
    int *removed = (int *)calloc((size_t)n, sizeof(int));
    if (!removed) { adj_list_free(working); return 0; }
    int removed_count = 0;
    while (removed_count < to_remove) {
        int v = (int)(lcg_rand() % (uint32_t)n);
        if (!removed[v]) { removed[v] = 1; removed_count++; }
    }
    for (int i = 0; i < n; i++) {
        if (removed[i]) {
            adj_node_t *curr = working->heads[i];
            while (curr) { adj_node_t *next = curr->next; free(curr); curr = next; }
            working->heads[i] = NULL;
        } else {
            adj_node_t *curr = working->heads[i], *prev = NULL;
            while (curr) {
                if (removed[curr->vertex]) {
                    if (prev) prev->next = curr->next;
                    else working->heads[i] = curr->next;
                    adj_node_t *to_free = curr; curr = curr->next; free(to_free);
                } else { prev = curr; curr = curr->next; }
            }
        }
    }
    int *visited = (int *)calloc((size_t)n, sizeof(int));
    int largest_comp = 0;
    for (int i = 0; i < n; i++) {
        if (!removed[i] && !visited[i]) {
            bfs_result_t *bfs = bfs_run_adjlist(working, i);
            if (bfs) {
                int comp_size = 0;
                for (int j = 0; j < n; j++)
                    if (bfs->dist[j] >= 0 && !removed[j]) { visited[j] = 1; comp_size++; }
                if (comp_size > largest_comp) largest_comp = comp_size;
                bfs_result_free(bfs);
            }
        }
    }
    free(visited); free(removed); adj_list_free(working);
    return largest_comp;
}

typedef struct { int node; int degree; } ndp_t;
static int ndp_cmp(const void *a, const void *b) {
    return ((const ndp_t *)b)->degree - ((const ndp_t *)a)->degree;
}

int targeted_attack_resilience(const adj_list_t *network, double f) {
    if (!network || f < 0.0 || f > 1.0) return 0;
    int n = network->n, to_remove = (int)(f * n);
    if (to_remove <= 0) return n;
    if (to_remove >= n) return 0;
    ndp_t *ndp = (ndp_t *)malloc((size_t)n * sizeof(ndp_t));
    if (!ndp) return 0;
    for (int i = 0; i < n; i++) { ndp[i].node = i; ndp[i].degree = adj_list_degree(network, i); }
    qsort(ndp, (size_t)n, sizeof(ndp_t), ndp_cmp);
    int *removed = (int *)calloc((size_t)n, sizeof(int));
    if (!removed) { free(ndp); return 0; }
    for (int i = 0; i < to_remove; i++) removed[ndp[i].node] = 1;
    free(ndp);
    adj_list_t *working = adj_list_clone(network);
    if (!working) { free(removed); return 0; }
    for (int i = 0; i < n; i++) {
        if (removed[i]) {
            adj_node_t *curr = working->heads[i];
            while (curr) { adj_node_t *next = curr->next; free(curr); curr = next; }
            working->heads[i] = NULL;
        } else {
            adj_node_t *curr = working->heads[i], *prev = NULL;
            while (curr) {
                if (removed[curr->vertex]) {
                    if (prev) prev->next = curr->next;
                    else working->heads[i] = curr->next;
                    adj_node_t *to_free = curr; curr = curr->next; free(to_free);
                } else { prev = curr; curr = curr->next; }
            }
        }
    }
    int *visited = (int *)calloc((size_t)n, sizeof(int));
    int largest_comp = 0;
    for (int i = 0; i < n; i++) {
        if (!removed[i] && !visited[i]) {
            bfs_result_t *bfs = bfs_run_adjlist(working, i);
            if (bfs) {
                int comp_size = 0;
                for (int j = 0; j < n; j++)
                    if (bfs->dist[j] >= 0 && !removed[j]) { visited[j] = 1; comp_size++; }
                if (comp_size > largest_comp) largest_comp = comp_size;
                bfs_result_free(bfs);
            }
        }
    }
    free(visited); free(removed); adj_list_free(working);
    return largest_comp;
}

double percolation_threshold_random(const adj_list_t *network, double tol) {
    if (!network || network->n == 0) return 0.0;
    if (tol <= 0.0) tol = 0.01;
    int n = network->n; double lo = 0.0, hi = 1.0;
    while (hi - lo > tol) {
        double mid = (lo + hi) / 2.0;
        int giant_size = random_failure_resilience(network, mid, 42);
        if ((double)giant_size / n > 0.5) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2.0;
}

/* =========================================================================
 * L8: Spectral graph properties
 * ========================================================================= */

double laplacian_spectral_gap(const adj_matrix_t *mat, int max_iter, double tol) {
    if (!mat || mat->n < 2) return 0.0;
    int n = mat->n;
    if (max_iter <= 0) max_iter = 100;
    if (tol <= 0.0) tol = 1e-6;
    double *sqrt_deg_inv = (double *)malloc((size_t)n * sizeof(double));
    if (!sqrt_deg_inv) return 0.0;
    for (int i = 0; i < n; i++) {
        int d = adj_matrix_degree(mat, i);
        sqrt_deg_inv[i] = (d > 0) ? 1.0 / sqrt((double)d) : 0.0;
    }
    double *x = (double *)malloc((size_t)n * sizeof(double));
    if (!x) { free(sqrt_deg_inv); return 0.0; }
    for (int i = 0; i < n; i++) x[i] = 1.0 + 0.1 * (double)(i % 7);
    double two_m = 2.0 * mat->m;
    if (two_m <= 0) { free(x); free(sqrt_deg_inv); return 0.0; }
    double lambda = 0.0;
    for (int iter = 0; iter < max_iter; iter++) {
        double *y = (double *)calloc((size_t)n, sizeof(double));
        if (!y) break;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (adj_matrix_get(mat, i, j))
                    y[i] += sqrt_deg_inv[i] * sqrt_deg_inv[j] * x[j];
        double dot = 0.0;
        for (int i = 0; i < n; i++) {
            double v1_i = sqrt((double)adj_matrix_degree(mat, i)) / sqrt(two_m);
            dot += y[i] * v1_i;
        }
        for (int i = 0; i < n; i++) {
            double v1_i = sqrt((double)adj_matrix_degree(mat, i)) / sqrt(two_m);
            y[i] -= dot * v1_i;
        }
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += y[i] * y[i];
        norm = sqrt(norm);
        if (norm < 1e-15) { free(y); break; }
        for (int i = 0; i < n; i++) y[i] /= norm;
        lambda = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (adj_matrix_get(mat, i, j))
                    lambda += x[i] * sqrt_deg_inv[i] * sqrt_deg_inv[j] * x[j];
        double diff = 0.0;
        for (int i = 0; i < n; i++) { double d = y[i] - x[i]; diff += d * d; x[i] = y[i]; }
        free(y);
        if (sqrt(diff) < tol) break;
    }
    free(x); free(sqrt_deg_inv);
    return 1.0 - lambda;
}

double algebraic_connectivity(const adj_matrix_t *mat, int max_iter, double tol) {
    if (!mat || mat->n < 2) return 0.0;
    int n = mat->n;
    if (max_iter <= 0) max_iter = 200;
    if (tol <= 0.0) tol = 1e-6;
    double alpha = 1.0 / (2.0 * n);
    double *x = (double *)malloc((size_t)n * sizeof(double));
    if (!x) return 0.0;
    for (int i = 0; i < n; i++) x[i] = ((double)(i % 3) - 1.0);
    double sum = 0.0;
    for (int i = 0; i < n; i++) sum += x[i];
    double mean = sum / n;
    for (int i = 0; i < n; i++) x[i] -= mean;
    double norm = 0.0;
    for (int i = 0; i < n; i++) norm += x[i] * x[i];
    norm = sqrt(norm);
    if (norm > 0) for (int i = 0; i < n; i++) x[i] /= norm;
    double lambda_approx = 0.0;
    for (int iter = 0; iter < max_iter; iter++) {
        double *y = (double *)calloc((size_t)n, sizeof(double));
        if (!y) break;
        for (int i = 0; i < n; i++) {
            int deg = adj_matrix_degree(mat, i); double ax = 0.0;
            for (int j = 0; j < n; j++)
                if (adj_matrix_get(mat, i, j)) ax += x[j];
            y[i] = x[i] - alpha * (deg * x[i] - ax);
        }
        sum = 0.0;
        for (int i = 0; i < n; i++) sum += y[i];
        mean = sum / n;
        for (int i = 0; i < n; i++) y[i] -= mean;
        norm = 0.0;
        for (int i = 0; i < n; i++) norm += y[i] * y[i];
        norm = sqrt(norm);
        if (norm < 1e-15) { free(y); break; }
        for (int i = 0; i < n; i++) y[i] /= norm;
        double num = 0.0, den = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++)
                if (adj_matrix_get(mat, i, j)) num += (y[i] - y[j]) * (y[i] - y[j]);
            den += y[i] * y[i];
        }
        lambda_approx = num / (2.0 * den);
        double diff = 0.0;
        for (int i = 0; i < n; i++) { double d = y[i] - x[i]; diff += d * d; x[i] = y[i]; }
        free(y);
        if (sqrt(diff) < tol) break;
    }
    free(x);
    return lambda_approx;
}

double *adjacency_spectrum(const adj_matrix_t *mat) {
    if (!mat || mat->n == 0 || mat->n > 500) return NULL;
    int n = mat->n;
    double *evals = (double *)malloc((size_t)n * sizeof(double));
    if (!evals) return NULL;
    double *H = (double *)malloc((size_t)n * n * sizeof(double));
    if (!H) { free(evals); return NULL; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            H[i * n + j] = (double)adj_matrix_get(mat, i, j);
    for (int sweep = 0; sweep < 50; sweep++) {
        double max_off = 0.0; int p = 0, q = 1;
        for (int i = 0; i < n; i++)
            for (int j = i+1; j < n; j++) {
                double val = fabs(H[i*n+j]);
                if (val > max_off) { max_off = val; p = i; q = j; }
            }
        if (max_off < 1e-10) break;
        double theta = (H[q*n+q] - H[p*n+p]) / (2.0 * H[p*n+q]);
        double t = (theta >= 0) ? 1.0/(theta+sqrt(1.0+theta*theta))
                                : -1.0/(-theta+sqrt(1.0+theta*theta));
        double c = 1.0/sqrt(1.0+t*t), s = t*c;
        double hpp = H[p*n+p], hqq = H[q*n+q];
        H[p*n+p] = c*c*hpp - 2.0*s*c*H[p*n+q] + s*s*hqq;
        H[q*n+q] = s*s*hpp + 2.0*s*c*H[p*n+q] + c*c*hqq;
        H[p*n+q] = 0.0; H[q*n+p] = 0.0;
        for (int i = 0; i < n; i++) {
            if (i != p && i != q) {
                double hip = H[i*n+p], hiq = H[i*n+q];
                H[i*n+p] = c*hip - s*hiq; H[p*n+i] = H[i*n+p];
                H[i*n+q] = s*hip + c*hiq; H[q*n+i] = H[i*n+q];
            }
        }
    }
    for (int i = 0; i < n; i++) evals[i] = H[i*n+i];
    for (int i = 0; i < n-1; i++)
        for (int j = i+1; j < n; j++)
            if (evals[i] > evals[j]) { double t = evals[i]; evals[i] = evals[j]; evals[j] = t; }
    free(H); return evals;
}

/* =========================================================================
 * L5: Rich-club coefficient
 * ========================================================================= */

double rich_club_coefficient(const adj_list_t *network, int k) {
    if (!network) return 0.0;
    int n = network->n;
    int *is_rich = (int *)calloc((size_t)n, sizeof(int));
    int rich_count = 0;
    for (int i = 0; i < n; i++)
        if (adj_list_degree(network, i) > k) { is_rich[i] = 1; rich_count++; }
    if (rich_count < 2) { free(is_rich); return 0.0; }
    int edges_among_rich = 0;
    for (int i = 0; i < n; i++) {
        if (!is_rich[i]) continue;
        adj_node_t *neighbor = network->heads[i];
        while (neighbor) {
            int j = neighbor->vertex;
            if (i < j && is_rich[j]) edges_among_rich++;
            neighbor = neighbor->next;
        }
    }
    free(is_rich);
    double possible = (double)rich_count * (rich_count - 1) / 2.0;
    return (possible > 0.0) ? (double)edges_among_rich / possible : 0.0;
}

double rich_club_normalized(const adj_list_t *network, int k, int n_random) {
    if (!network || n_random <= 0) return 0.0;
    double phi_obs = rich_club_coefficient(network, k);
    double phi_rand_sum = 0.0; int n_valid = 0;
    for (int r = 0; r < n_random; r++) {
        adj_list_t *rand_net = random_graph_generate(network->n, network->m, 1000+r);
        if (rand_net) {
            phi_rand_sum += rich_club_coefficient(rand_net, k);
            n_valid++; adj_list_free(rand_net);
        }
    }
    if (n_valid == 0 || phi_rand_sum <= 0.0) return 1.0;
    return phi_obs / (phi_rand_sum / n_valid);
}
