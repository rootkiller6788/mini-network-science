/**
 * @file robustness.c
 * @brief Network robustness and fragility measurement implementation
 *
 * Implements robustness curve computation, Schneider R-index,
 * betweenness centrality (Brandes algorithm), natural connectivity,
 * fragility index, and transition order detection.
 *
 * Key concepts:
 * - Robustness curve S(f) quantifies how the giant component shrinks
 *   as a fraction f of nodes are removed
 * - Schneider R-index is the area under S(f) normalized to [0, 0.5]
 * - Fragility distinguishes first-order (abrupt) from second-order
 *   (continuous) percolation transitions
 *
 * References:
 * - Schneider et al. (2011) PNAS 108, 3838-3841
 * - Brandes (2001) "A Faster Algorithm for Betweenness Centrality"
 * - Albert, Jeong & Barabasi (2000) Nature 406, 378-382
 * - Wu et al. (2010) "Natural Connectivity of Complex Networks"
 *
 * Level: L5 (Algorithms/Methods) + L6 (Canonical Problems)
 */

#include "robustness_metrics.h"
#include "percolation_algorithms.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdio.h>

/* =========================================================================
 * LCG RNG (consistent across source files)
 * ========================================================================= */
#define LCG_MODULUS  2147483647
#define LCG_MULT     16807
#define LCG_ADD      0
static unsigned int lcg_state;

static void lcg_seed(unsigned int seed) {
    lcg_state = (seed == 0) ? 1 : seed;
}
static double lcg_uniform(void) {
    lcg_state = (unsigned int)(((unsigned long long)LCG_MULT * lcg_state + LCG_ADD) % LCG_MODULUS);
    return (double)lcg_state / (double)LCG_MODULUS;
}

/* =========================================================================
 * Robustness curve computation
 * ========================================================================= */

void robustness_compute_curve(
    const network_graph_t *net,
    failure_strategy_t strategy,
    int n_points,
    robustness_curve_t *curve,
    unsigned int seed)
{
    if (!net || !curve || n_points <= 1) return;
    lcg_seed(seed);

    /* Work on a clone so we don't modify the original */
    network_graph_t *working = network_clone(net);
    if (!working) return;

    curve->points = (robustness_point_t*)malloc((size_t)n_points * sizeof(robustness_point_t));
    if (!curve->points) { network_destroy(working); return; }
    curve->n_points = n_points;
    curve->strategy = strategy;

    int N = net->n_nodes;
    double step_f = 1.0 / (double)(n_points - 1);

    for (int i = 0; i < n_points; i++) {
        double f = (double)i * step_f;

        /* Remove nodes up to fraction f */
        if (i > 0) {
            /* Remove incrementally: get from f_{i-1} to f_i */
            int n_curr_removed = (int)(f * N);
            int n_prev_removed = (int)((f - step_f) * N);
            int n_to_remove = n_curr_removed - n_prev_removed;

            if (n_to_remove > 0) {
                /* Remove n_to_remove more nodes using the strategy */
                /* For targeted strategies, we need the ranking of the *original* network */
                /* But here we simplify: remove remaining highest-degree nodes */
                if (strategy == FAILURE_TARGETED_DEGREE || strategy == FAILURE_TARGETED_BETWEENNESS) {
                    /* Re-rank the remaining nodes */
                    /* Build a list of remaining nodes */
                    int *remaining = (int*)malloc((size_t)working->n_nodes * sizeof(int));
                    if (remaining) {
                        int n_rem = 0;
                        for (int j = 0; j < working->n_nodes; j++) {
                            if (working->degree[j] > 0 || working->adj[j].degree > 0) {
                                remaining[n_rem++] = j;
                            }
                        }
                        /* Simple bubble-sort for remaining nodes by degree (small n_rem typically) */
                        /* More efficient: use qsort */
                        typedef struct { int idx; int deg; } rank_t;
                        rank_t *ranks = (rank_t*)malloc((size_t)n_rem * sizeof(rank_t));
                        if (ranks) {
                            for (int j = 0; j < n_rem; j++) {
                                ranks[j].idx = remaining[j];
                                ranks[j].deg = working->degree[remaining[j]];
                            }
                            /* Sort descending by degree */
                            for (int a = 0; a < n_rem - 1; a++) {
                                for (int b = a + 1; b < n_rem; b++) {
                                    if (ranks[b].deg > ranks[a].deg) {
                                        rank_t tmp = ranks[a]; ranks[a] = ranks[b]; ranks[b] = tmp;
                                    }
                                }
                            }
                            for (int k = 0; k < n_to_remove && k < n_rem; k++) {
                                network_remove_specific_nodes(working, &ranks[k].idx, 1);
                            }
                            free(ranks);
                        }
                        free(remaining);
                    }
                } else {
                    /* Random removal */
                    int *all_idx = (int*)malloc((size_t)working->n_nodes * sizeof(int));
                    if (all_idx) {
                        for (int j = 0; j < working->n_nodes; j++) all_idx[j] = j;
                        /* Fisher-Yates shuffle for first n_to_remove */
                        for (int k = 0; k < n_to_remove; k++) {
                            int r = k + (int)(lcg_uniform() * (working->n_nodes - k));
                            if (r >= working->n_nodes) r = working->n_nodes - 1;
                            int tmp = all_idx[k]; all_idx[k] = all_idx[r]; all_idx[r] = tmp;
                        }
                        network_remove_specific_nodes(working, all_idx, n_to_remove);
                        free(all_idx);
                    }
                }
            }
        }

        /* Measure giant component */
        double S = network_giant_component_fraction(working);

        /* Compute susceptibility using a quick percolation simulation */
        percolation_config_t config;
        memset(&config, 0, sizeof(config));
        percolation_simulate_site(working, 1.0, &config, seed + (unsigned int)i);
        double chi = config.stats.susceptibility;
        int n_clusters = config.stats.num_clusters;
        percolation_config_destroy(&config);

        curve->points[i].f = f;
        curve->points[i].S = S;
        curve->points[i].susceptibility = chi;
        curve->points[i].num_clusters = n_clusters;
    }

    /* Compute R-index */
    curve->R_index = robustness_schneider_R(curve);
    curve->f_c = robustness_critical_fraction(curve, 0.01);

    network_destroy(working);
}

double robustness_schneider_R(const robustness_curve_t *curve) {
    if (!curve || !curve->points || curve->n_points < 2) return 0.0;

    /* R = integral_0^1 S(f) df using trapezoidal rule */
    double area = 0.0;
    for (int i = 0; i < curve->n_points - 1; i++) {
        double df = curve->points[i+1].f - curve->points[i].f;
        double avg_S = 0.5 * (curve->points[i].S + curve->points[i+1].S);
        area += df * avg_S;
    }
    return area;
}

double robustness_critical_fraction(const robustness_curve_t *curve, double threshold) {
    if (!curve || !curve->points || curve->n_points < 2) return 0.0;

    /* Find where S drops below threshold */
    for (int i = 0; i < curve->n_points; i++) {
        if (curve->points[i].S <= threshold) {
            /* Linear interpolation for more precise threshold */
            if (i == 0) return curve->points[0].f;
            double f0 = curve->points[i-1].f;
            double f1 = curve->points[i].f;
            double S0 = curve->points[i-1].S;
            double S1 = curve->points[i].S;
            if (fabs(S1 - S0) < 1e-12) return f0;
            double alpha = (threshold - S0) / (S1 - S0);
            return f0 + alpha * (f1 - f0);
        }
    }
    return 1.0; /* never drops below threshold */
}

/* =========================================================================
 * Betweenness centrality (Brandes algorithm)
 * ========================================================================= */

void robustness_betweenness_centrality(const network_graph_t *net, double *cb) {
    if (!net || !cb) return;

    int N = net->n_nodes;
    for (int i = 0; i < N; i++) cb[i] = 0.0;

    int *stack = (int*)malloc((size_t)N * sizeof(int));
    int *sigma = (int*)malloc((size_t)N * sizeof(int));
    int *dist = (int*)malloc((size_t)N * sizeof(int));
    double *delta = (double*)malloc((size_t)N * sizeof(double));
    int *queue = (int*)malloc((size_t)N * sizeof(int));
    /* For predecessor lists, use linked structure */
    int **pred = (int**)malloc((size_t)N * sizeof(int*));
    int *pred_count = (int*)malloc((size_t)N * sizeof(int));
    int *pred_cap = (int*)malloc((size_t)N * sizeof(int));

    if (!stack || !sigma || !dist || !delta || !queue ||
        !pred || !pred_count || !pred_cap) {
        free(stack); free(sigma); free(dist); free(delta); free(queue);
        free(pred); free(pred_count); free(pred_cap);
        return;
    }

    /* Initialize predecessor lists */
    for (int v = 0; v < N; v++) {
        pred[v] = NULL;
        pred_count[v] = 0;
        pred_cap[v] = 0;
    }

    for (int s = 0; s < N; s++) {
        /* Single-source shortest paths from s */
        for (int v = 0; v < N; v++) {
            sigma[v] = 0;
            dist[v] = -1;
            delta[v] = 0.0;
            pred_count[v] = 0;
        }
        sigma[s] = 1;
        dist[s] = 0;

        int qhead = 0, qtail = 0;
        queue[qtail++] = s;
        int stack_top = 0;

        while (qhead < qtail) {
            int v = queue[qhead++];
            stack[stack_top++] = v;

            adjacency_t *adj = &net->adj[v];
            for (int e = 0; e < adj->degree; e++) {
                int w = adj->edges[e].target;
                if (dist[w] < 0) {
                    dist[w] = dist[v] + 1;
                    queue[qtail++] = w;
                }
                if (dist[w] == dist[v] + 1) {
                    sigma[w] += sigma[v];
                    /* Add v as predecessor of w */
                    if (pred_count[w] >= pred_cap[w]) {
                        int new_cap = (pred_cap[w] == 0) ? 4 : pred_cap[w] * 2;
                        pred[w] = (int*)realloc(pred[w], (size_t)new_cap * sizeof(int));
                        pred_cap[w] = new_cap;
                    }
                    pred[w][pred_count[w]++] = v;
                }
            }
        }

        /* Back-propagation of dependencies */
        while (stack_top > 0) {
            int w = stack[--stack_top];
            for (int p = 0; p < pred_count[w]; p++) {
                int v = pred[w][p];
                double contrib = (double)sigma[v] / (double)sigma[w] * (1.0 + delta[w]);
                delta[v] += contrib;
            }
            if (w != s) {
                cb[w] += delta[w];
            }
        }

        /* Cleanup predecessor lists for this round */
        for (int v = 0; v < N; v++) {
            pred_count[v] = 0;
        }
    }

    /* Normalize: undirected graph, each pair counted twice */
    double norm = 1.0 / ((double)(N - 1) * (double)(N - 2));
    for (int i = 0; i < N; i++) {
        cb[i] *= norm;
    }

    /* Cleanup */
    for (int v = 0; v < N; v++) free(pred[v]);
    free(pred); free(pred_count); free(pred_cap);
    free(stack); free(sigma); free(dist); free(delta); free(queue);
}

int* robustness_rank_nodes(const network_graph_t *net, const char *rank_type) {
    if (!net || !rank_type) return NULL;
    int N = net->n_nodes;

    int *ranked = (int*)malloc((size_t)N * sizeof(int));
    if (!ranked) return NULL;

    if (strcmp(rank_type, "degree") == 0) {
        /* Sort by degree descending */
        typedef struct { int idx; int val; } pair_t;
        pair_t *pairs = (pair_t*)malloc((size_t)N * sizeof(pair_t));
        if (!pairs) { free(ranked); return NULL; }
        for (int i = 0; i < N; i++) { pairs[i].idx = i; pairs[i].val = net->degree[i]; }
        /* Insertion sort */
        for (int i = 1; i < N; i++) {
            pair_t key = pairs[i];
            int j = i - 1;
            while (j >= 0 && pairs[j].val < key.val) {
                pairs[j+1] = pairs[j]; j--;
            }
            pairs[j+1] = key;
        }
        for (int i = 0; i < N; i++) ranked[i] = pairs[i].idx;
        free(pairs);

    } else if (strcmp(rank_type, "betweenness") == 0) {
        double *cb = (double*)malloc((size_t)N * sizeof(double));
        if (!cb) { free(ranked); return NULL; }
        robustness_betweenness_centrality(net, cb);
        typedef struct { int idx; double val; } dpair_t;
        dpair_t *pairs = (dpair_t*)malloc((size_t)N * sizeof(dpair_t));
        if (!pairs) { free(cb); free(ranked); return NULL; }
        for (int i = 0; i < N; i++) { pairs[i].idx = i; pairs[i].val = cb[i]; }
        for (int i = 1; i < N; i++) {
            dpair_t key = pairs[i];
            int j = i - 1;
            while (j >= 0 && pairs[j].val < key.val) {
                pairs[j+1] = pairs[j]; j--;
            }
            pairs[j+1] = key;
        }
        for (int i = 0; i < N; i++) ranked[i] = pairs[i].idx;
        free(pairs); free(cb);

    } else if (strcmp(rank_type, "closeness") == 0) {
        /* Closeness centrality: C_c(i) = (N-1) / sum_j d(i,j) */
        double *closeness = (double*)malloc((size_t)N * sizeof(double));
        if (!closeness) { free(ranked); return NULL; }
        int *dist = (int*)malloc((size_t)N * sizeof(int));
        int *queue = (int*)malloc((size_t)N * sizeof(int));
        if (!dist || !queue) { free(closeness); free(dist); free(queue); free(ranked); return NULL; }

        for (int s = 0; s < N; s++) {
            for (int v = 0; v < N; v++) dist[v] = -1;
            dist[s] = 0;
            int qh = 0, qt = 0;
            queue[qt++] = s;
            int sum_dist = 0;
            while (qh < qt) {
                int u = queue[qh++];
                adjacency_t *adj = &net->adj[u];
                for (int e = 0; e < adj->degree; e++) {
                    int v = adj->edges[e].target;
                    if (dist[v] < 0) {
                        dist[v] = dist[u] + 1;
                        sum_dist += dist[v];
                        queue[qt++] = v;
                    }
                }
            }
            closeness[s] = (sum_dist > 0) ? (double)(N - 1) / (double)sum_dist : 0.0;
        }
        free(dist); free(queue);

        typedef struct { int idx; double val; } dpair_t;
        dpair_t *pairs = (dpair_t*)malloc((size_t)N * sizeof(dpair_t));
        if (!pairs) { free(closeness); free(ranked); return NULL; }
        for (int i = 0; i < N; i++) { pairs[i].idx = i; pairs[i].val = closeness[i]; }
        for (int i = 1; i < N; i++) {
            dpair_t key = pairs[i];
            int j = i - 1;
            while (j >= 0 && pairs[j].val < key.val) {
                pairs[j+1] = pairs[j]; j--;
            }
            pairs[j+1] = key;
        }
        for (int i = 0; i < N; i++) ranked[i] = pairs[i].idx;
        free(pairs); free(closeness);
    } else {
        /* Default: identity order */
        for (int i = 0; i < N; i++) ranked[i] = i;
    }

    return ranked;
}

/* =========================================================================
 * Natural connectivity (Wu et al. 2010)
 * ========================================================================= */

double robustness_natural_connectivity(const network_graph_t *net) {
    if (!net || net->n_nodes == 0) return 0.0;

    /* Build adjacency matrix as double* for eigenvalue computation */
    int N = net->n_nodes;
    double *A = (double*)calloc((size_t)(N * N), sizeof(double));
    if (!A) return 0.0;

    for (int i = 0; i < N; i++) {
        adjacency_t *adj = &net->adj[i];
        for (int e = 0; e < adj->degree; e++) {
            int j = adj->edges[e].target;
            A[i * N + j] = 1.0;
            A[j * N + i] = 1.0;
        }
    }

    /* Power iteration for largest eigenvalue (Perron-Frobenius) */
    double *v = (double*)malloc((size_t)N * sizeof(double));
    double *w = (double*)malloc((size_t)N * sizeof(double));
    if (!v || !w) { free(A); free(v); free(w); return 0.0; }

    /* Initialize with ones */
    for (int i = 0; i < N; i++) v[i] = 1.0;

    double lambda_max = 0.0;
    int max_iter = 1000;
    double tol = 1e-8;

    for (int iter = 0; iter < max_iter; iter++) {
        /* w = A * v */
        double norm_v = 0.0;
        for (int i = 0; i < N; i++) norm_v += v[i] * v[i];
        norm_v = sqrt(norm_v);
        if (norm_v < 1e-15) break;

        for (int i = 0; i < N; i++) v[i] /= norm_v;

        /* Matrix-vector multiply */
        for (int i = 0; i < N; i++) {
            w[i] = 0.0;
            for (int j = 0; j < N; j++) {
                w[i] += A[i * N + j] * v[j];
            }
        }

        /* Rayleigh quotient */
        double num = 0.0, den = 0.0;
        for (int i = 0; i < N; i++) {
            num += v[i] * w[i];
            den += v[i] * v[i];
        }
        double lambda_new = (den > 0.0) ? num / den : 0.0;

        if (fabs(lambda_new - lambda_max) < tol) {
            lambda_max = lambda_new;
            break;
        }
        lambda_max = lambda_new;

        /* Swap */
        double *tmp = v; v = w; w = tmp;
    }

    free(A); free(v); free(w);

    /* Natural connectivity: lambda_bar = ln( (1/N) * sum_i e^{lambda_i} )
     * Approximate using only largest eigenvalue (dominant contribution):
     * lambda_bar ~ ln( (1/N) * e^{lambda_max} ) ~ lambda_max - ln(N) */
    /* For better approximation, we use the exact formula if N is small,
     * or estimate using the trace: tr(e^A) >= e^{lambda_max} */
    double trace_exp = exp(lambda_max); /* dominant term */
    /* Add contributions from negative eigenvalues approximated by trace */
    /* tr(A) = 0 for simple graphs, so second order: tr(A^2)/2! */
    double trace_A2 = 0.0;
    for (int i = 0; i < N; i++) {
        trace_A2 += (double)(net->degree[i]); /* tr(A^2) = sum(k_i) = 2E */
    }
    trace_exp += 0.5 * trace_A2; /* rough correction */

    double lambda_bar = log(trace_exp / (double)N);
    return (lambda_bar > 0.0) ? lambda_bar : 0.0;
}

/* =========================================================================
 * Fragility measures
 * ========================================================================= */

double robustness_fragility_index(const robustness_curve_t *curve) {
    if (!curve || !curve->points || curve->n_points < 2) return 0.0;

    double max_deriv = 0.0;
    for (int i = 0; i < curve->n_points - 1; i++) {
        double df = curve->points[i+1].f - curve->points[i].f;
        if (df <= 0.0) continue;
        double dS = fabs(curve->points[i+1].S - curve->points[i].S);
        double deriv = dS / df;
        if (deriv > max_deriv) max_deriv = deriv;
    }
    return max_deriv;
}

int robustness_transition_order(const robustness_curve_t *curve,
                                 double gap_threshold)
{
    if (!curve || !curve->points || curve->n_points < 2) return -1;

    /* Find the maximum drop in S between consecutive points */
    double max_gap = 0.0;
    for (int i = 0; i < curve->n_points - 1; i++) {
        double gap = curve->points[i].S - curve->points[i+1].S;
        if (gap > max_gap) max_gap = gap;
    }

    if (max_gap > gap_threshold) return 1;  /* first-order */
    return 0;  /* second-order */
}

double robustness_half_destruction_threshold(const robustness_curve_t *curve) {
    if (!curve || !curve->points || curve->n_points < 2) return 1.0;

    double initial_S = curve->points[0].S;
    double target_S = initial_S * 0.5;

    for (int i = 0; i < curve->n_points; i++) {
        if (curve->points[i].S <= target_S) {
            if (i == 0) return curve->points[0].f;
            double f0 = curve->points[i-1].f;
            double f1 = curve->points[i].f;
            double S0 = curve->points[i-1].S;
            double S1 = curve->points[i].S;
            if (fabs(S1 - S0) < 1e-12) return f0;
            double alpha = (target_S - S0) / (S1 - S0);
            return f0 + alpha * (f1 - f0);
        }
    }
    return 1.0; /* never reaches half destruction */
}

void robustness_curve_destroy(robustness_curve_t *curve) {
    if (!curve) return;
    free(curve->points);
    curve->points = NULL;
    curve->n_points = 0;
}
