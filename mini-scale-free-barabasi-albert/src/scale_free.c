/**
 * @file scale_free.c
 * @brief Core graph data structure implementation for scale-free network analysis.
 *
 * Implements CSR (Compressed Sparse Row) graph representation, degree
 * distribution computation, and power-law fitting algorithms.
 *
 * References:
 *   [AB02] Albert, R., & Barabási, A.-L. (2002). "Statistical mechanics
 *          of complex networks." Reviews of Modern Physics, 74(1), 47-97.
 *   [CSN09] Clauset, A., Shalizi, C. R., & Newman, M. E. J. (2009).
 *          "Power-law distributions in empirical data." SIAM Review, 51(4), 661-703.
 *   [BA99] Barabási, A.-L., & Albert, R. (1999). "Emergence of scaling
 *          in random networks." Science, 286(5439), 509-512.
 *
 * Curriculum mapping:
 *   L1: Definitions — sf_graph_t, sf_node_t, sf_edge_t, sf_degree_dist_t
 *   L2: Core Concepts — graph adjacency, degree, edge operations
 *   L3: Math Structures — CSR representation, binned distributions
 *   L4: Fundamental Laws — power-law degree distribution
 *   L5: Algorithms — degree distribution, MLE fitting, KS test
 *   L6: Canonical Problems — power-law fitting and validation
 */

#include "scale_free.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ========================================================================
 * SECTION 1: Graph Allocation and Lifecycle
 * ======================================================================== */

sf_graph_t *sf_graph_alloc(int32_t num_nodes, bool directed) {
    sf_graph_t *g = (sf_graph_t *)calloc(1, sizeof(sf_graph_t));
    if (!g) return NULL;

    g->directed = directed;
    g->capacity_nodes = (num_nodes > 0) ? num_nodes : 64;
    g->num_nodes = num_nodes;
    g->num_edges = 0;
    g->csr_valid = false;

    g->offset   = (int32_t *)calloc(g->capacity_nodes + 1, sizeof(int32_t));
    g->degree   = (int32_t *)calloc(g->capacity_nodes, sizeof(int32_t));
    g->capacity_edges = g->capacity_nodes * 4;
    g->adjacency = (int32_t *)malloc(g->capacity_edges * sizeof(int32_t));
    g->edge_u    = (int32_t *)malloc(g->capacity_edges * sizeof(int32_t));
    g->edge_v    = (int32_t *)malloc(g->capacity_edges * sizeof(int32_t));
    g->weight    = (double  *)malloc(g->capacity_edges * sizeof(double));
    g->next_edge_slot = 0;

    if (!g->offset || !g->degree || !g->adjacency ||
        !g->edge_u || !g->edge_v  || !g->weight) {
        sf_graph_free(g);
        return NULL;
    }

    for (int32_t i = 0; i <= g->capacity_nodes; i++) g->offset[i] = 0;

    return g;
}

void sf_graph_free(sf_graph_t *g) {
    if (!g) return;
    free(g->offset);
    free(g->adjacency);
    free(g->degree);
    free(g->weight);
    free(g->edge_u);
    free(g->edge_v);
    free(g);
}

/* ========================================================================
 * SECTION 2: Graph Manipulation
 * ======================================================================== */

static int32_t sf_graph_grow_nodes(sf_graph_t *g) {
    int32_t new_cap = g->capacity_nodes * 2;
    if (new_cap > SF_MAX_NODES) return -1;

    int32_t *new_off = (int32_t *)realloc(g->offset, (new_cap + 1) * sizeof(int32_t));
    int32_t *new_deg = (int32_t *)realloc(g->degree, new_cap * sizeof(int32_t));
    if (!new_off || !new_deg) { free(new_off); free(new_deg); return -1; }

    for (int32_t i = g->capacity_nodes + 1; i <= new_cap; i++)
        new_off[i] = new_off[g->capacity_nodes];
    memset(&new_deg[g->capacity_nodes], 0, (new_cap - g->capacity_nodes) * sizeof(int32_t));

    g->offset = new_off;
    g->degree = new_deg;
    g->capacity_nodes = new_cap;
    return 0;
}

static int32_t sf_graph_grow_edges(sf_graph_t *g) {
    int32_t new_cap = g->capacity_edges * 2;
    int32_t *na = (int32_t *)realloc(g->adjacency, new_cap * sizeof(int32_t));
    int32_t *nu = (int32_t *)realloc(g->edge_u,    new_cap * sizeof(int32_t));
    int32_t *nv = (int32_t *)realloc(g->edge_v,    new_cap * sizeof(int32_t));
    double  *nw = (double  *)realloc(g->weight,    new_cap * sizeof(double));
    if (!na || !nu || !nv || !nw) {
        free(na); free(nu); free(nv); free(nw); return -1;
    }
    g->adjacency = na;
    g->edge_u    = nu;
    g->edge_v    = nv;
    g->weight    = nw;
    g->capacity_edges = new_cap;
    return 0;
}

int32_t sf_graph_add_node(sf_graph_t *g) {
    if (g->num_nodes >= g->capacity_nodes) {
        if (sf_graph_grow_nodes(g) != 0) return -1;
    }
    int32_t id = g->num_nodes;
    g->offset[id + 1] = g->offset[id];
    g->degree[id] = 0;
    g->num_nodes++;
    return id;
}

/* Build CSR representation from raw edge list (internal).
 * After this call, adjacency[] contains contiguous per-node neighbor lists
 * and offset[i+1]-offset[i] == degree[i]. */
static void sf_build_csr_internal(sf_graph_t *g) {
    /* reset adjacency buffer */
    g->next_edge_slot = 0;

    /* compute offsets from degrees */
    for (int32_t i = 0; i <= g->num_nodes; i++) {
        g->offset[i] = g->next_edge_slot;
        if (i < g->num_nodes) g->next_edge_slot += g->degree[i];
    }

    /* ensure capacity */
    while (g->next_edge_slot > g->capacity_edges) {
        if (sf_graph_grow_edges(g) != 0) return;
    }

    /* reset per-node write pointers */
    int32_t *write_pos = (int32_t *)calloc(g->num_nodes, sizeof(int32_t));
    for (int32_t i = 0; i < g->num_nodes; i++) {
        write_pos[i] = g->offset[i];
    }

    /* iterate raw edges, copy to CSR positions */
    int32_t raw_edges = g->num_edges;
    for (int32_t e = 0; e < raw_edges; e++) {
        int32_t u = g->edge_u[e];
        int32_t v = g->edge_v[e];
        if (u >= 0 && u < g->num_nodes && v >= 0 && v < g->num_nodes) {
            /* forward: u → v */
            int32_t pos_u = write_pos[u];
            if (pos_u < g->offset[u + 1]) {
                g->adjacency[pos_u] = v;
                g->weight[pos_u] = 1.0;
                write_pos[u]++;
            }
            /* reverse: v → u (for undirected; for directed, store only forward) */
            if (!g->directed) {
                int32_t pos_v = write_pos[v];
                if (pos_v < g->offset[v + 1]) {
                    g->adjacency[pos_v] = u;
                    g->weight[pos_v] = 1.0;
                    write_pos[v]++;
                }
            }
        }
    }

    g->csr_valid = true;
    free(write_pos);
}

void sf_graph_build_adjacency(sf_graph_t *g) {
    if (g && !g->csr_valid) sf_build_csr_internal(g);
}

int32_t sf_graph_add_edge(sf_graph_t *g, int32_t u, int32_t v) {
    if (u < 0 || u >= g->num_nodes || v < 0 || v >= g->num_nodes) return -1;
    if (u == v) return -1;

    if (!g->directed && u > v) { int32_t tmp = u; u = v; v = tmp; }

    /* Check for duplicates against raw edge list */
    for (int32_t e = 0; e < g->num_edges; e++) {
        if ((g->edge_u[e] == u && g->edge_v[e] == v) ||
            (!g->directed && g->edge_u[e] == v && g->edge_v[e] == u)) {
            return 0;
        }
    }

    /* grow if needed */
    while (g->num_edges + 1 >= g->capacity_edges) {
        if (sf_graph_grow_edges(g) != 0) return -1;
    }

    /* store raw edge */
    g->edge_u[g->num_edges] = u;
    g->edge_v[g->num_edges] = v;
    g->num_edges++;

    /* update degrees */
    g->degree[u]++;
    if (!g->directed) g->degree[v]++;

    /* invalidate CSR */
    g->csr_valid = false;

    return 0;
}

/* Ensure CSR is built for adjacency-based queries */
static void sf_ensure_csr(sf_graph_t *g) {
    if (!g->csr_valid) sf_build_csr_internal(g);
}

bool sf_graph_has_edge(const sf_graph_t *g, int32_t u, int32_t v) {
    if (u < 0 || u >= g->num_nodes || v < 0 || v >= g->num_nodes) return false;

    /* Check raw edge list (always valid) */
    for (int32_t e = 0; e < g->num_edges; e++) {
        if ((g->edge_u[e] == u && g->edge_v[e] == v) ||
            (!g->directed && g->edge_u[e] == v && g->edge_v[e] == u)) {
            return true;
        }
    }
    return false;
}

int32_t sf_graph_degree(const sf_graph_t *g, int32_t i) {
    if (i < 0 || i >= g->num_nodes) return -1;
    return g->degree[i];
}

sf_graph_t *sf_graph_clone(const sf_graph_t *g) {
    sf_graph_t *cpy = sf_graph_alloc(g->num_nodes, g->directed);
    if (!cpy) return NULL;

    cpy->num_nodes = g->num_nodes;
    cpy->num_edges = g->num_edges;

    while (cpy->capacity_nodes < g->capacity_nodes) sf_graph_grow_nodes(cpy);
    while (cpy->capacity_edges < g->capacity_edges) sf_graph_grow_edges(cpy);

    memcpy(cpy->degree, g->degree, g->num_nodes * sizeof(int32_t));
    memcpy(cpy->edge_u, g->edge_u, g->num_edges * sizeof(int32_t));
    memcpy(cpy->edge_v, g->edge_v, g->num_edges * sizeof(int32_t));

    cpy->csr_valid = false;
    /* Build CSR if original has it */
    if (g->csr_valid) sf_build_csr_internal(cpy);

    return cpy;
}

/* ========================================================================
 * SECTION 3: Degree Distribution Computation
 * ======================================================================== */

#define DD_MIN_BINS 8
#define DD_LOG_BASE 1.25

int32_t sf_compute_degree_distribution(const sf_graph_t *g,
                                       sf_degree_dist_t *dist) {
    if (!g || !dist || g->num_nodes == 0) return -1;

    /* find max degree */
    int32_t max_k = 0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        if (g->degree[i] > max_k) max_k = g->degree[i];
    }
    dist->max_degree = max_k;
    dist->num_nodes = g->num_nodes;

    /* choose binning strategy: log binning for broad distributions */
    int32_t n_bins;
    if (max_k <= 16) {
        /* linear binning: one bin per degree value */
        n_bins = max_k + 1;
        dist->method = 0;
    } else {
        /* logarithmic binning */
        n_bins = (int32_t)(log((double)max_k + 1.0) / log(DD_LOG_BASE)) + 1;
        if (n_bins < DD_MIN_BINS) n_bins = DD_MIN_BINS;
        dist->method = 1;
    }
    dist->num_bins = n_bins;

    /* allocate bin arrays */
    dist->bin_edges = (double *)malloc((n_bins + 1) * sizeof(double));
    dist->pk = (double *)calloc(n_bins, sizeof(double));
    dist->pk_cumulative = (double *)calloc(n_bins, sizeof(double));
    dist->log_k = (double *)malloc(n_bins * sizeof(double));
    dist->log_pk = (double *)malloc(n_bins * sizeof(double));

    if (!dist->bin_edges || !dist->pk || !dist->pk_cumulative ||
        !dist->log_k || !dist->log_pk) {
        sf_degree_dist_free(dist);
        return -1;
    }

    /* set bin edges */
    if (dist->method == 0) {
        /* linear: bin i covers degree i */
        for (int32_t k = 0; k <= n_bins; k++) {
            dist->bin_edges[k] = (double)k;
        }
    } else {
        /* log: bin i covers [base^i, base^(i+1)) */
        dist->bin_edges[0] = 0.0;
        for (int32_t b = 1; b <= n_bins; b++) {
            dist->bin_edges[b] = pow(DD_LOG_BASE, (double)(b - 1));
        }
        dist->bin_edges[n_bins] = (double)(max_k + 1);
    }

    /* accumulate counts into bins */
    for (int32_t i = 0; i < g->num_nodes; i++) {
        int32_t k = g->degree[i];
        int32_t bin;
        if (dist->method == 0) {
            bin = k;
        } else {
            bin = (k == 0) ? 0 :
                  (int32_t)(log((double)k) / log(DD_LOG_BASE)) + 1;
            if (bin >= n_bins) bin = n_bins - 1;
        }
        dist->pk[bin] += 1.0;
    }

    /* normalize to probability */
    for (int32_t b = 0; b < n_bins; b++) {
        double bin_width = dist->bin_edges[b + 1] - dist->bin_edges[b];
        if (bin_width < 1.0) bin_width = 1.0;
        dist->pk[b] /= (double)g->num_nodes * bin_width;
    }

    /* compute log values for regression */
    for (int32_t b = 0; b < n_bins; b++) {
        double center = 0.5 * (dist->bin_edges[b] + dist->bin_edges[b + 1]);
        if (center < 0.5) center = 0.5;
        dist->log_k[b] = log10(center);
        dist->log_pk[b] = (dist->pk[b] > 0.0) ? log10(dist->pk[b]) : -12.0;
    }

    /* compute CCDF */
    sf_compute_ccdf(dist);

    return 0;
}

int32_t sf_compute_ccdf(sf_degree_dist_t *dist) {
    if (!dist || !dist->pk || !dist->pk_cumulative) return -1;

    /* cumulative from tail: C(k) = sum_{j >= k} P(j) */
    double cumsum = 0.0;
    for (int32_t b = dist->num_bins - 1; b >= 0; b--) {
        double bin_width = dist->bin_edges[b + 1] - dist->bin_edges[b];
        if (bin_width < 1.0) bin_width = 1.0;
        cumsum += dist->pk[b] * bin_width;
        dist->pk_cumulative[b] = cumsum;
    }
    return 0;
}

void sf_degree_dist_free(sf_degree_dist_t *dist) {
    if (!dist) return;
    free(dist->bin_edges);
    free(dist->pk);
    free(dist->pk_cumulative);
    free(dist->log_k);
    free(dist->log_pk);
    /* zero out to prevent double-free */
    dist->bin_edges = NULL;
    dist->pk = NULL;
    dist->pk_cumulative = NULL;
    dist->log_k = NULL;
    dist->log_pk = NULL;
}

/* ========================================================================
 * SECTION 4: Power-Law Fitting (MLE)
 *
 * For a discrete power-law distribution:
 *   P(k) = k^(-gamma) / zeta(gamma, k_min)
 * where zeta is the Hurwitz zeta function.
 *
 * The continuous approximation (valid for k_min >= 6):
 *   gamma = 1 + n / sum_i ln(k_i / (k_min - 0.5))
 *
 * [CSN09] Section 3.1, Equation (3.7)
 * ======================================================================== */

double sf_estimate_exponent_mle(const sf_graph_t *g, int32_t k_min) {
    if (!g || g->num_nodes == 0 || k_min < 1) return 0.0;

    double sum_log = 0.0;
    int32_t count = 0;

    for (int32_t i = 0; i < g->num_nodes; i++) {
        if (g->degree[i] >= k_min) {
            /* continuous approximation correction: k - 0.5 */
            sum_log += log((double)g->degree[i] / ((double)k_min - 0.5));
            count++;
        }
    }

    if (count < 2) return 0.0;

    /* MLE estimate: gamma = 1 + count / sum_log */
    double gamma = 1.0 + (double)count / sum_log;

    /* sanity bounds: gamma > 1 required for normalization */
    if (gamma < 1.1) gamma = 1.1;
    if (gamma > 6.0) gamma = 6.0;

    return gamma;
}

/* ========================================================================
 * SECTION 5: Power-Law Fitting with k_min Selection
 *
 * Uses a grid search over candidate k_min values, selecting the one
 * that minimizes the KS statistic between the empirical CDF and the
 * theoretical power-law CDF.
 *
 * Theoretical CDF for power law:  F(k) = 1 - (k/k_min)^(1-gamma)
 * ======================================================================== */

int32_t sf_fit_powerlaw(const sf_graph_t *g, sf_powerlaw_fit_t *fit,
                        int32_t n_bootstrap) {
    if (!g || !fit || g->num_nodes < 10) return -1;

    /* collect sorted degree list */
    int32_t *degrees = (int32_t *)malloc(g->num_nodes * sizeof(int32_t));
    if (!degrees) return -1;

    for (int32_t i = 0; i < g->num_nodes; i++) {
        degrees[i] = g->degree[i];
    }

    /* sort ascending for CDF computation */
    /* insertion sort (fine for moderate N; qsort would be overkill here) */
    for (int32_t i = 1; i < g->num_nodes; i++) {
        int32_t key = degrees[i];
        int32_t j = i - 1;
        while (j >= 0 && degrees[j] > key) {
            degrees[j + 1] = degrees[j];
            j--;
        }
        degrees[j + 1] = key;
    }

    /* find unique degree values for candidate k_min */
    int32_t max_degree = degrees[g->num_nodes - 1];
    int32_t n_candidates = 0;
    int32_t *candidates = (int32_t *)malloc((max_degree + 1) * sizeof(int32_t));
    if (!candidates) { free(degrees); return -1; }

    int32_t prev = -1;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        if (degrees[i] != prev && degrees[i] >= 1) {
            candidates[n_candidates++] = degrees[i];
            prev = degrees[i];
        }
    }

    /* cap candidates (too many is wasteful) */
    if (n_candidates > 50) n_candidates = 50;

    /* grid search for best k_min */
    int32_t best_kmin = candidates[0];
    double best_gamma = sf_estimate_exponent_mle(g, best_kmin);
    double best_KS = 1.0;
    int32_t best_idx = 0;

    for (int32_t c = 0; c < n_candidates; c++) {
        int32_t k_min = candidates[c];

        /* need sufficient tail data */
        int32_t n_tail = 0;
        for (int32_t i = 0; i < g->num_nodes; i++) {
            if (degrees[i] >= k_min) n_tail++;
        }
        if (n_tail < 10) continue;

        double gamma = sf_estimate_exponent_mle(g, k_min);

        /* compute KS statistic: max difference between empirical and
         * theoretical CDF for k >= k_min */
        double KS = 0.0;
        int32_t rank = 0;
        for (int32_t i = 0; i < g->num_nodes; i++) {
            if (degrees[i] >= k_min) rank++;
        }
        /* cumulative count from large to small */
        int32_t cum = 0;
        for (int32_t i = g->num_nodes - 1; i >= 0; i--) {
            if (degrees[i] >= k_min) {
                cum++;
                double empirical_cdf = (double)cum / (double)rank;
                double theoretical_cdf = pow((double)degrees[i] / (double)k_min,
                                             1.0 - gamma);
                /* handle edge: P(K >= k) = (k/k_min)^(1-gamma) */
                if (theoretical_cdf > 1.0) theoretical_cdf = 1.0;
                double diff = fabs(empirical_cdf - theoretical_cdf);
                if (diff > KS) KS = diff;
            }
        }

        if (KS < best_KS) {
            best_KS = KS;
            best_gamma = gamma;
            best_kmin = k_min;
            best_idx = c;
        }
    }

    /* fill output */
    fit->exponent = best_gamma;
    fit->xmin = (double)best_kmin;
    fit->xmin_idx = best_idx;
    fit->ks_statistic = best_KS;
    fit->passes_test = (best_KS < 0.10);  /* preliminary heuristic */

    /* compute log-likelihood */
    double logL = 0.0;
    int32_t n_fit = 0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        if (g->degree[i] >= best_kmin) {
            logL += -(double)best_gamma * log((double)g->degree[i]);
            n_fit++;
        }
    }
    /* subtract log of Hurwitz zeta normalization (continuous approx) */
    /* log Z ≈ -(gamma-1) * log(k_min - 0.5) */
    double logZ = -(best_gamma - 1.0) * log((double)best_kmin - 0.5);
    logL += (double)n_fit * logZ;
    fit->log_likelihood = logL;

    /* AIC = 2 * k - 2 * log L, where k = 2 parameters (gamma, k_min) */
    fit->aic = 4.0 - 2.0 * logL;

    /* bootstrap p-value if requested */
    if (n_bootstrap > 0) {
        fit->p_value = sf_powerlaw_bootstrap_pvalue(g, fit, n_bootstrap);
        fit->passes_test = (fit->p_value > 0.10);
    } else {
        fit->p_value = 1.0;
    }

    free(degrees);
    free(candidates);
    return 0;
}

/* ========================================================================
 * SECTION 6: Bootstrap p-value for Power-Law Fit
 *
 * Parametric bootstrap:
 *   1. Fit power-law model to data → (gamma, k_min)
 *   2. Generate n_samples synthetic datasets from fitted model
 *   3. Re-fit each synthetic dataset → synthetic KS distances
 *   4. p-value = fraction of synthetic KS >= observed KS
 * ======================================================================== */

static double uniform_rand(int32_t *seed) {
    /* LCG with 64-bit intermediate to avoid signed overflow.
     * Uses Numerical Recipes ranqd1 constants, 31-bit output. */
    uint64_t s = (uint64_t)(*seed);
    s = s * 1664525u + 1013904223u;
    *seed = (int32_t)(s & 0x7FFFFFFFu);
    return (double)(*seed) / 2147483647.0;
}

double sf_powerlaw_bootstrap_pvalue(const sf_graph_t *g,
                                    const sf_powerlaw_fit_t *fit,
                                    int32_t n_samples) {
    if (!g || !fit || n_samples < 1 || g->num_nodes < 10) return 1.0;

    int32_t n_tail = 0;
    for (int32_t i = 0; i < g->num_nodes; i++) {
        if (g->degree[i] >= fit->xmin) n_tail++;
    }
    if (n_tail < 5) return 1.0;

    int32_t seed = 123456789;
    int32_t n_better = 0;  /* count synthetic KS >= observed KS */

    for (int32_t s = 0; s < n_samples; s++) {
        /* generate synthetic degree sequence from power-law */
        /* inverse transform: k = floor(k_min * u^(-1/(gamma-1)) + 0.5) */
        double inv_exp = -1.0 / (fit->exponent - 1.0);
        int32_t *synth_deg = (int32_t *)malloc(n_tail * sizeof(int32_t));
        if (!synth_deg) continue;

        for (int32_t i = 0; i < n_tail; i++) {
            double u = uniform_rand(&seed);
            if (u < 1e-10) u = 1e-10;
            double k = (fit->xmin - 0.5) * pow(u, inv_exp) + 0.5;
            if (k < fit->xmin) k = fit->xmin;
            synth_deg[i] = (int32_t)k;
        }

        /* fit synthetic data */
        double sum_log = 0.0;
        for (int32_t i = 0; i < n_tail; i++) {
            sum_log += log((double)synth_deg[i] / (fit->xmin - 0.5));
        }
        double gamma_synth = 1.0 + (double)n_tail / sum_log;

        /* compute synthetic KS */
        int32_t *sorted = (int32_t *)malloc(n_tail * sizeof(int32_t));
        if (!sorted) { free(synth_deg); continue; }
        memcpy(sorted, synth_deg, n_tail * sizeof(int32_t));
        /* insertion sort */
        for (int32_t i = 1; i < n_tail; i++) {
            int32_t key = sorted[i];
            int32_t j = i - 1;
            while (j >= 0 && sorted[j] > key) {
                sorted[j + 1] = sorted[j];
                j--;
            }
            sorted[j + 1] = key;
        }

        double KS_synth = 0.0;
        for (int32_t i = 0; i < n_tail; i++) {
            double empirical = (double)(i + 1) / (double)n_tail;
            double theoretical = pow((double)sorted[i] / fit->xmin,
                                     1.0 - gamma_synth);
            if (theoretical > 1.0) theoretical = 1.0;
            double diff = fabs(empirical - theoretical);
            if (diff > KS_synth) KS_synth = diff;
        }

        if (KS_synth >= fit->ks_statistic) n_better++;

        free(synth_deg);
        free(sorted);
    }

    return (double)(n_better + 1) / (double)(n_samples + 1);
}

/* ========================================================================
 * SECTION 7: Distribution Comparison (Vuong's Test)
 *
 * Compare power-law against alternative distributions using
 * likelihood ratio test.
 *
 * R = sum_i [ ln P_1(k_i) - ln P_2(k_i) ]
 * Standardized: r = R / (sigma * sqrt(n))
 * sigma^2 = (1/n) * sum_i [ln(P_1/P_2)]^2 - [(1/n)*sum_i ln(P_1/P_2)]^2
 * ======================================================================== */

static double ln_powerlaw_pdf(int32_t k, double gamma, double k_min) {
    /* ln P(k) = -gamma * ln(k) - ln(zeta(gamma, k_min)) */
    /* continuous approximation for normalization */
    double logZ = (gamma - 1.0) * log(k_min - 0.5);
    return -gamma * log((double)k) - logZ;
}

static double ln_exponential_pdf(int32_t k, double lambda) {
    /* ln P(k) = ln(lambda) - lambda * k */
    return log(lambda) - lambda * (double)k;
}

static double ln_lognormal_pdf(int32_t k, double mu, double sigma) {
    /* ln P(k) = -ln(k) - ln(sigma) - 0.5*(ln(k)-mu)^2/sigma^2 - 0.5*ln(2*pi) */
    double lnk = log((double)k);
    double z = (lnk - mu) / sigma;
    return -lnk - log(sigma) - 0.5 * z * z - 0.9189385332046727;  /* 0.5*ln(2π) */
}

static double ln_stretchedexp_pdf(int32_t k, double lambda, double beta) {
    /* P(k) ∝ k^(beta-1) * exp(-lambda * k^beta) */
    return (beta - 1.0) * log((double)k) - lambda * pow((double)k, beta);
}

double sf_compare_distributions(const sf_graph_t *g,
                                const sf_powerlaw_fit_t *fit,
                                int32_t alternative, double *p_value) {
    if (!g || !fit || g->num_nodes < 10) {
        if (p_value) *p_value = 1.0;
        return 0.0;
    }

    /* collect tail degrees */
    int32_t n_tail = 0;
    int32_t *tail_deg = (int32_t *)malloc(g->num_nodes * sizeof(int32_t));
    if (!tail_deg) {
        if (p_value) *p_value = 1.0;
        return 0.0;
    }
    for (int32_t i = 0; i < g->num_nodes; i++) {
        if (g->degree[i] >= fit->xmin) {
            tail_deg[n_tail++] = g->degree[i];
        }
    }
    if (n_tail < 10) {
        free(tail_deg);
        if (p_value) *p_value = 1.0;
        return 0.0;
    }

    /* estimate alternative distribution parameters */
    double sum_log = 0.0, sum_k = 0.0;
    for (int32_t i = 0; i < n_tail; i++) {
        sum_log += log((double)tail_deg[i]);
        sum_k += (double)tail_deg[i];
    }

    double R = 0.0;  /* log-likelihood ratio */
    double sigma2 = 0.0;
    double *lr = (double *)malloc(n_tail * sizeof(double));

    if (alternative == 0) {
        /* exponential: lambda = 1 / (mean(k) - k_min + 1) */
        double mean_k = sum_k / (double)n_tail;
        double lambda = 1.0 / (mean_k - fit->xmin + 1.0);

        for (int32_t i = 0; i < n_tail; i++) {
            double ln_P1 = ln_powerlaw_pdf(tail_deg[i], fit->exponent,
                                           fit->xmin);
            double ln_P2 = ln_exponential_pdf(tail_deg[i], lambda);
            lr[i] = ln_P1 - ln_P2;
            R += lr[i];
        }
    } else if (alternative == 1) {
        /* log-normal */
        double mu = sum_log / (double)n_tail;
        double var = 0.0;
        for (int32_t i = 0; i < n_tail; i++) {
            double d = log((double)tail_deg[i]) - mu;
            var += d * d;
        }
        double sigma = sqrt(var / (double)n_tail);
        if (sigma < 0.01) sigma = 0.01;

        for (int32_t i = 0; i < n_tail; i++) {
            double ln_P1 = ln_powerlaw_pdf(tail_deg[i], fit->exponent,
                                           fit->xmin);
            double ln_P2 = ln_lognormal_pdf(tail_deg[i], mu, sigma);
            lr[i] = ln_P1 - ln_P2;
            R += lr[i];
        }
    } else if (alternative == 2) {
        /* stretched exponential: P(k) ∝ k^(beta-1) * exp(-lambda * k^beta) */
        double beta = 0.5;  /* typical for sub-exponential */
        double sum_kb = 0.0;
        for (int32_t i = 0; i < n_tail; i++) {
            sum_kb += pow((double)tail_deg[i], beta);
        }
        double lambda_strexp = beta * (double)n_tail / sum_kb;

        for (int32_t i = 0; i < n_tail; i++) {
            double ln_P1 = ln_powerlaw_pdf(tail_deg[i], fit->exponent,
                                           fit->xmin);
            double ln_P2 = ln_stretchedexp_pdf(tail_deg[i], lambda_strexp, beta);
            lr[i] = ln_P1 - ln_P2;
            R += lr[i];
        }
    } else {
        /* power-law with exponential cutoff:
         * P(k) ∝ k^(-gamma) * exp(-k/k_cut) */
        double k_cut = 3.0 * sum_k / (double)n_tail;  /* rough estimate */
        for (int32_t i = 0; i < n_tail; i++) {
            double ln_P1 = ln_powerlaw_pdf(tail_deg[i], fit->exponent,
                                           fit->xmin);
            double ln_P2 = -fit->exponent * log((double)tail_deg[i])
                           - (double)tail_deg[i] / k_cut;
            lr[i] = ln_P1 - ln_P2;
            R += lr[i];
        }
    }

    /* compute standard deviation of LR */
    double mean_lr = R / (double)n_tail;
    for (int32_t i = 0; i < n_tail; i++) {
        double d = lr[i] - mean_lr;
        sigma2 += d * d;
    }
    sigma2 /= (double)n_tail;
    double sigma_lr = sqrt(sigma2);
    if (sigma_lr < 1e-10) sigma_lr = 1e-10;

    /* Vuong's test statistic */
    double z = R / (sigma_lr * sqrt((double)n_tail));

    /* two-sided p-value from normal approximation */
    double p = 2.0 * (1.0 - 0.5 * (1.0 + erf(fabs(z) / sqrt(2.0))));
    if (p_value) *p_value = p;

    /* normalized ratio */
    double R_norm = R / (double)n_tail;

    free(tail_deg);
    free(lr);
    return R_norm;
}
