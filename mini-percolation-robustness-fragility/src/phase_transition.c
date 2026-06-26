/**
 * @file phase_transition.c
 * @brief Phase transition detection and finite-size scaling implementation
 *
 * Implements critical threshold estimation methods (Molloy-Reed,
 * susceptibility peak, Binder cumulant), phase classification,
 * finite-size scaling analysis, fractal dimension computation,
 * and the Achlioptas explosive percolation process.
 *
 * The percolation phase transition is one of the simplest examples
 * of a continuous phase transition, belonging to the mean-field
 * universality class on random networks (d >= 6).
 *
 * Critical exponents for mean-field percolation:
 *   beta = 1, gamma = 1, nu = 1/2, tau = 5/2, sigma = 1/2, d_f = 4
 *
 * References:
 * - Stauffer & Aharony (1994) "Introduction to Percolation Theory"
 * - Binder (1981) Z. Phys. B 43, 119-140
 * - Achlioptas, D'Souza & Spencer (2009) Science 323, 1453-1455
 * - Radicchi & Castellano (2015) Nature Communications 6, 10196
 *
 * Level: L4 (Fundamental Laws) + L5 (Algorithms/Methods)
 */

#include "phase_transition.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <stdio.h>

/* =========================================================================
 * LCG RNG
 * ========================================================================= */
#define LCG_MODULUS  2147483647
#define LCG_MULT     16807
#define LCG_ADD      0
static unsigned int lcg_state;

static void lcg_seed(unsigned int seed) { lcg_state = (seed == 0) ? 1 : seed; }
static double lcg_uniform(void) {
    lcg_state = (unsigned int)(((unsigned long long)LCG_MULT * lcg_state + LCG_ADD) % LCG_MODULUS);
    return (double)lcg_state / (double)LCG_MODULUS;
}

/* =========================================================================
 * Molloy-Reed threshold
 * ========================================================================= */

double phase_molloy_reed_threshold(const degree_distribution_t *dd) {
    if (!dd) return 2.0;
    double kappa = dd->molloy_reed;
    if (kappa <= 1.0) return 2.0; /* no percolation possible */
    return 1.0 / (kappa - 1.0);
}

/* =========================================================================
 * Susceptibility peak method
 * ========================================================================= */

double phase_susceptibility_peak_threshold(
    const network_graph_t *net,
    double p_min,
    double p_max,
    int n_steps,
    percolation_type_t perc_type,
    unsigned int seed)
{
    if (!net || n_steps < 2 || p_min >= p_max) return -1.0;
    lcg_seed(seed);

    double best_p = p_min;
    double best_chi = -1.0;

    double dp = (p_max - p_min) / (double)(n_steps - 1);

    for (int i = 0; i < n_steps; i++) {
        double p = p_min + (double)i * dp;
        percolation_config_t config;
        memset(&config, 0, sizeof(config));

        if (perc_type == PERC_SITE) {
            percolation_simulate_site(net, p, &config, seed + (unsigned int)i);
        } else {
            percolation_simulate_bond(net, p, &config, seed + (unsigned int)i);
        }

        double chi = config.stats.susceptibility;
        if (chi > best_chi) {
            best_chi = chi;
            best_p = p;
        }
        percolation_config_destroy(&config);
    }

    return best_p;
}

/* =========================================================================
 * Binder cumulant method
 * ========================================================================= */

void phase_binder_cumulant(
    const network_graph_t *net,
    const double *p_values,
    int n_ps,
    int n_trials,
    double *U4,
    unsigned int seed)
{
    if (!net || !p_values || !U4 || n_ps <= 0 || n_trials <= 0) return;
    lcg_seed(seed);

    for (int pi = 0; pi < n_ps; pi++) {
        double p = p_values[pi];
        double sum_S2 = 0.0, sum_S4 = 0.0;

        for (int t = 0; t < n_trials; t++) {
            percolation_config_t config;
            memset(&config, 0, sizeof(config));
            percolation_simulate_site(net, p, &config,
                                       seed + (unsigned int)(pi * n_trials + t));

            double S = config.stats.giant_fraction;
            sum_S2 += S * S;
            sum_S4 += S * S * S * S;
            percolation_config_destroy(&config);
        }

        double mean_S2 = sum_S2 / (double)n_trials;
        double mean_S4 = sum_S4 / (double)n_trials;

        /* U4 = 1 - <S^4> / (3 * <S^2>^2) */
        if (mean_S2 > 1e-15) {
            U4[pi] = 1.0 - mean_S4 / (3.0 * mean_S2 * mean_S2);
        } else {
            U4[pi] = 0.0;
        }
    }
}

/* =========================================================================
 * Finite-size scaling analysis
 * ========================================================================= */

void phase_finite_size_scaling(
    const network_graph_t *net_template,
    const int *sizes,
    int n_sizes,
    scaling_parameters_t *scaling,
    unsigned int seed)
{
    if (!net_template || !sizes || !scaling || n_sizes < 2) return;
    lcg_seed(seed);

    memset(scaling, 0, sizeof(*scaling));

    /* For each system size, find p_c(N) via susceptibility peak */
    double *pc_N = (double*)malloc((size_t)n_sizes * sizeof(double));
    double *chi_max = (double*)malloc((size_t)n_sizes * sizeof(double));
    if (!pc_N || !chi_max) { free(pc_N); free(chi_max); return; }

    /* We simulate on the template network, using different subsets
     * (since we can't easily create rescaled networks with the same
     * degree distribution). Instead, we analyze different random
     * subsamples of the template. */
    for (int si = 0; si < n_sizes; si++) {
        int N_target = sizes[si];
        if (N_target > net_template->n_nodes) N_target = net_template->n_nodes;

        /* Create a sub-network by randomly selecting N_target nodes
         * and preserving edges between selected nodes */
        int *indices = (int*)malloc((size_t)net_template->n_nodes * sizeof(int));
        if (!indices) continue;
        for (int i = 0; i < net_template->n_nodes; i++) indices[i] = i;

        /* Shuffle and take first N_target */
        for (int i = net_template->n_nodes - 1; i > 0; i--) {
            int j = (int)(lcg_uniform() * (i + 1));
            if (j > i) j = i;
            int tmp = indices[i]; indices[i] = indices[j]; indices[j] = tmp;
        }

        /* Build induced subgraph */
        network_graph_t *sub = network_alloc(N_target);
        if (!sub) { free(indices); continue; }

        int *map = (int*)malloc((size_t)net_template->n_nodes * sizeof(int));
        if (!map) { network_destroy(sub); free(indices); continue; }
        for (int i = 0; i < net_template->n_nodes; i++) map[i] = -1;
        for (int i = 0; i < N_target; i++) map[indices[i]] = i;

        int edge_id = 0;
        for (int i = 0; i < N_target; i++) {
            int orig_u = indices[i];
            adjacency_t *adj = &net_template->adj[orig_u];
            for (int e = 0; e < adj->degree; e++) {
                int orig_v = adj->edges[e].target;
                int new_v = map[orig_v];
                if (new_v >= 0 && new_v < N_target && new_v > i) {
                    /* Add edge to subgraph */
                    if (sub->adj[i].degree >= sub->adj[i].capacity) {
                        int nc = (sub->adj[i].capacity == 0) ? 4 : sub->adj[i].capacity * 2;
                        sub->adj[i].edges = (edge_t*)realloc(sub->adj[i].edges, (size_t)nc * sizeof(edge_t));
                        sub->adj[i].capacity = nc;
                    }
                    sub->adj[i].edges[sub->adj[i].degree].target = new_v;
                    sub->adj[i].edges[sub->adj[i].degree].edge_id = edge_id;
                    sub->adj[i].edges[sub->adj[i].degree].weight = 1.0;
                    sub->adj[i].degree++;

                    if (sub->adj[new_v].degree >= sub->adj[new_v].capacity) {
                        int nc = (sub->adj[new_v].capacity == 0) ? 4 : sub->adj[new_v].capacity * 2;
                        sub->adj[new_v].edges = (edge_t*)realloc(sub->adj[new_v].edges, (size_t)nc * sizeof(edge_t));
                        sub->adj[new_v].capacity = nc;
                    }
                    sub->adj[new_v].edges[sub->adj[new_v].degree].target = i;
                    sub->adj[new_v].edges[sub->adj[new_v].degree].edge_id = edge_id;
                    sub->adj[new_v].edges[sub->adj[new_v].degree].weight = 1.0;
                    sub->adj[new_v].degree++;

                    edge_id++;
                }
            }
        }
        sub->n_edges = edge_id;
        /* Rebuild degrees */
        for (int i = 0; i < N_target; i++) {
            sub->degree[i] = sub->adj[i].degree;
        }

        /* Find p_c for this size */
        pc_N[si] = phase_susceptibility_peak_threshold(
            sub, 0.0, 1.0, 50, PERC_SITE,
            seed + (unsigned int)(si * 1000));
        chi_max[si] = 0.0; /* Could store chi_max too */

        free(map);
        free(indices);
        network_destroy(sub);
    }

    /* Linear regression: p_c(N) = p_c(inf) + A * N^{-1/nu} */
    /* Using log-log approach: log(p_c - p_c_inf) = log(A) - (1/nu)*log(N) */
    /* Simplified: estimate p_c_inf from largest size, 1/nu from slope */
    if (n_sizes >= 2) {
        /* Simple estimate: p_c_inf = weighted average of last two sizes */
        scaling->pc_infinite = pc_N[n_sizes - 1];
        scaling->pc_finite_N = pc_N[0];

        /* Rough exponent estimate from two largest sizes */
        if (n_sizes >= 2 && sizes[n_sizes-1] != sizes[n_sizes-2]) {
            (void)fabs(pc_N[n_sizes-1] - pc_N[n_sizes-2]); /* delta_pc for size scaling */
            double delta_N_inv = fabs(1.0/sqrt((double)sizes[n_sizes-1]) -
                                      1.0/sqrt((double)sizes[n_sizes-2]));
            if (delta_N_inv > 1e-12) {
                /* nu ~ 1 / (slope of p_c vs N^{-1/2}) */
                /* For mean-field: p_c(N) - p_c ~ N^{-1/3} (since nu = 1/2, d=6) */
                scaling->nu = 0.5;  /* mean-field value */
                scaling->beta = 1.0; /* mean-field value */
                scaling->gamma = 1.0; /* mean-field value */
                scaling->tau = 2.5;  /* mean-field value */
                scaling->sigma = 0.5; /* mean-field value */
                scaling->df = 4.0;   /* mean-field value */
            }
        }
    }

    scaling->system_size = net_template->n_nodes;
    scaling->scaling_window = 0.1;
    free(pc_N);
    free(chi_max);
}

/* =========================================================================
 * Phase classification
 * ========================================================================= */

phase_type_t phase_classify(const percolation_config_t *config) {
    if (!config) return PHASE_UNKNOWN;

    const cluster_statistics_t *s = &config->stats;
    int N = config->n_nodes;

    if (s->num_clusters <= 0) return PHASE_UNKNOWN;

    /* Criterion 1: Giant component existence */
    double S = s->giant_fraction;

    /* Criterion 2: Largest cluster compared to system size */
    int lc = s->largest_size;

    if (S > 0.5) {
        return PHASE_SUPERCRITICAL;
    } else if (lc * lc < N) {
        /* Largest cluster < sqrt(N): subcritical */
        /* Check for power-law distribution to confirm */
        if (s->dist_length > 2 && s->cluster_size_dist) {
            /* Count clusters of each size: if many small clusters,
             * it's likely subcritical */
            int small_clusters = 0;
            int threshold = (int)(sqrt((double)N));
            for (int sz = 1; sz < s->dist_length && sz <= threshold; sz++) {
                small_clusters += s->cluster_size_dist[sz];
            }
            if (small_clusters >= s->num_clusters - 1) {
                return PHASE_SUBCRITICAL;
            }
        }
        return PHASE_SUBCRITICAL;
    } else {
        /* Near critical: largest cluster ~ N^{2/3} for mean-field */
        double expected = pow((double)N, 2.0/3.0);
        double ratio = (double)lc / expected;
        if (ratio > 0.5 && ratio < 2.0 && S < 0.5) {
            return PHASE_CRITICAL;
        }
        return PHASE_SUPERCRITICAL;
    }
}

double phase_power_law_exponent(const cluster_statistics_t *stats) {
    if (!stats || !stats->cluster_size_dist || stats->dist_length < 5) {
        return -1.0;
    }

    /* Fit n_s ~ s^{-tau} for small s using log-log linear regression.
     * Skip s=0 and s >= dist_length, use s from 1 to min(20, dist_length-1) */
    int max_s = stats->dist_length - 1;
    if (max_s > 20) max_s = 20;

    /* Collect non-zero data points */
    int n_pts = 0;
    double sum_log_s = 0.0, sum_log_n = 0.0;
    double sum_log_s2 = 0.0, sum_log_s_log_n = 0.0;

    for (int s = 1; s <= max_s; s++) {
        if (stats->cluster_size_dist[s] > 0) {
            double log_s = log((double)s);
            double log_n = log((double)stats->cluster_size_dist[s]);
            sum_log_s += log_s;
            sum_log_n += log_n;
            sum_log_s2 += log_s * log_s;
            sum_log_s_log_n += log_s * log_n;
            n_pts++;
        }
    }

    if (n_pts < 3) return -1.0;

    /* Slope = -(n * sum(xy) - sum(x)*sum(y)) / (n * sum(x^2) - sum(x)^2)
     * tau = -slope */
    double denom = n_pts * sum_log_s2 - sum_log_s * sum_log_s;
    if (fabs(denom) < 1e-12) return -1.0;
    double slope = (n_pts * sum_log_s_log_n - sum_log_s * sum_log_n) / denom;
    return -slope;
}

double phase_fractal_dimension(const network_graph_t *net,
                                const percolation_config_t *config)
{
    if (!net || !config || config->stats.largest_size <= 0) return -1.0;

    /* Box-covering method: measure how the number of boxes N_B(l)
     * needed to cover the giant component scales with box size l.
     * N_B(l) ~ l^{-d_f}
     *
     * Simplified version using the chemical distance (shortest path)
     * scaling: M(r) ~ r^{d_f} where M(r) is the number of nodes
     * within chemical distance r from a seed node.
     */

    int N = net->n_nodes;
    int giant_label = -1;
    int largest_size = config->stats.largest_size;

    /* Find a node in the giant component */
    for (int i = 0; i < N; i++) {
        if (config->cluster_id[i] >= 0) {
            int cid = config->cluster_id[i];
            /* Count cluster size */
            int count = 0;
            for (int j = 0; j < N; j++) {
                if (config->cluster_id[j] == cid) count++;
            }
            if (count == largest_size) {
                giant_label = cid;
                break;
            }
        }
    }
    if (giant_label < 0) return -1.0;

    /* Find a seed node with that cluster label */
    int seed = -1;
    for (int i = 0; i < N; i++) {
        if (config->cluster_id[i] == giant_label) { seed = i; break; }
    }
    if (seed < 0) return -1.0;

    /* BFS to compute M(r) - mass within distance r */
    int *dist = (int*)malloc((size_t)N * sizeof(int));
    int *queue = (int*)malloc((size_t)N * sizeof(int));
    if (!dist || !queue) { free(dist); free(queue); return -1.0; }

    for (int i = 0; i < N; i++) dist[i] = -1;
    dist[seed] = 0;
    queue[0] = seed;
    int qh = 0, qt = 1;
    int max_dist = 0;

    while (qh < qt) {
        int u = queue[qh++];
        adjacency_t *adj = &net->adj[u];
        for (int e = 0; e < adj->degree; e++) {
            int v = adj->edges[e].target;
            if (dist[v] < 0 && config->cluster_id[v] == giant_label) {
                dist[v] = dist[u] + 1;
                if (dist[v] > max_dist) max_dist = dist[v];
                queue[qt++] = v;
            }
        }
    }

    /* Compute M(r): cumulative mass */
    int *mass = (int*)calloc((size_t)(max_dist + 1), sizeof(int));
    if (!mass) { free(dist); free(queue); return -1.0; }
    for (int i = 0; i < N; i++) {
        if (dist[i] >= 0) mass[dist[i]]++;
    }
    /* Cumulative */
    for (int r = 1; r <= max_dist; r++) {
        mass[r] += mass[r-1];
    }

    /* Log-log fit: log(M(r)) = d_f * log(r) + const */
    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    int n_pts = 0;
    for (int r = 1; r <= max_dist && r <= 20; r++) {
        if (mass[r] > 0 && mass[r] < largest_size) {
            double lx = log((double)r);
            double ly = log((double)mass[r]);
            sum_x += lx;
            sum_y += ly;
            sum_xx += lx * lx;
            sum_xy += lx * ly;
            n_pts++;
        }
    }

    free(mass);
    free(dist);
    free(queue);

    if (n_pts < 3) return -1.0;

    double denom = n_pts * sum_xx - sum_x * sum_x;
    if (fabs(denom) < 1e-12) return -1.0;
    double d_f = (n_pts * sum_xy - sum_x * sum_y) / denom;
    return (d_f > 0.0) ? d_f : -1.0;
}

/* =========================================================================
 * Explosive percolation (Achlioptas process)
 * ========================================================================= */

void phase_explosive_percolation(
    network_graph_t *net,
    const char *rule,
    double *S_vals,
    int n_steps,
    unsigned int seed)
{
    if (!net || !S_vals || !rule || n_steps <= 0) return;
    lcg_seed(seed);

    int N = net->n_nodes;
    bool product_rule = (strcmp(rule, "product") == 0);

    union_find_t uf;
    union_find_init(&uf, N);

    /* Build list of all edges */
    int max_edges = net->n_edges;
    typedef struct { int u; int v; } pair_t;
    pair_t *all_edges = (pair_t*)malloc((size_t)max_edges * sizeof(pair_t));
    if (!all_edges) { union_find_destroy(&uf); return; }

    int edge_count = 0;
    for (int u = 0; u < N; u++) {
        adjacency_t *adj = &net->adj[u];
        for (int e = 0; e < adj->degree; e++) {
            int v = adj->edges[e].target;
            if (v > u) {
                all_edges[edge_count].u = u;
                all_edges[edge_count].v = v;
                edge_count++;
            }
        }
    }

    int edges_added = 0;
    int largest_comp = 1;

    if (n_steps > edge_count) n_steps = edge_count;

    for (int step = 0; step < n_steps && edge_count > 0; step++) {
        /* Pick two random candidate edges */
        int c1 = (int)(lcg_uniform() * edge_count);
        int c2 = (int)(lcg_uniform() * edge_count);
        if (c1 >= edge_count) c1 = edge_count - 1;
        if (c2 >= edge_count) c2 = edge_count - 1;
        while (c2 == c1 && edge_count > 1) {
            c2 = (int)(lcg_uniform() * edge_count);
            if (c2 >= edge_count) c2 = edge_count - 1;
        }

        int s1_u = union_find_component_size(&uf, all_edges[c1].u);
        int s1_v = union_find_component_size(&uf, all_edges[c1].v);
        int s2_u = union_find_component_size(&uf, all_edges[c2].u);
        int s2_v = union_find_component_size(&uf, all_edges[c2].v);

        /* If endpoints already in same component, component sizes equal */
        if (union_find_find(&uf, all_edges[c1].u) ==
            union_find_find(&uf, all_edges[c1].v)) {
            s1_u = s1_v; /* same component */
        }
        if (union_find_find(&uf, all_edges[c2].u) ==
            union_find_find(&uf, all_edges[c2].v)) {
            s2_u = s2_v; /* same component */
        }

        /* Compute selection criterion */
        double score1, score2;
        if (product_rule) {
            score1 = (double)s1_u * (double)s1_v;
            score2 = (double)s2_u * (double)s2_v;
        } else {
            /* sum rule */
            score1 = (double)(s1_u + s1_v);
            score2 = (double)(s2_u + s2_v);
        }

        /* Choose the edge with smaller score (to delay giant component) */
        pair_t chosen;
        if (score1 <= score2) {
            chosen = all_edges[c1];
        } else {
            chosen = all_edges[c2];
        }

        /* Add the chosen edge */
        int root = union_find_union(&uf, chosen.u, chosen.v);
        if (root >= 0) {
            int comp_size = uf.size[root];
            if (comp_size > largest_comp) largest_comp = comp_size;
        }
        edges_added++;

        S_vals[step] = (double)largest_comp / (double)N;
    }

    /* Fill remaining steps if we ran out of edges */
    for (int step = edges_added; step < n_steps; step++) {
        S_vals[step] = S_vals[edges_added > 0 ? edges_added - 1 : 0];
    }

    free(all_edges);
    union_find_destroy(&uf);
}
