/**
 * @file barabasi_albert.c
 * @brief Barabási-Albert scale-free network generation algorithms.
 *
 * Implements multiple algorithms for generating BA networks:
 *   - Classic cumulative-sampling method (O(N*m*log N))
 *   - Linear "ball" method (O(N*m))
 *   - Extended models (nonlinear, fitness, aging)
 *
 * Key theoretical properties verified by this code:
 *   - Degree distribution P(k) ~ 2*m^2 * k^(-3)
 *   - gamma = 3 independent of m (classic BA)
 *   - First-mover advantage: older nodes have higher degrees
 *   - Average path length ~ ln N / ln ln N
 *
 * References:
 *   [BA99] Barabási & Albert, Science 286, 509 (1999)
 *   [BRST01] Bollobás, Riordan, Spencer, Tusnády, Random Struct. Alg. 18, 279 (2001)
 *   [BB01] Bianconi & Barabási, Europhys. Lett. 54, 436 (2001)
 *
 * Curriculum mapping:
 *   L4: Fundamental Laws — gamma = 3 theorem, preferential attachment
 *   L5: Algorithms — cumulative sampling, linear method, extended models
 *   L6: Canonical Problems — BA network generation
 */

#include "scale_free.h"
#include "barabasi_albert.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

/* ========================================================================
 * SECTION 1: PRNG — Simple LCG and Utility Functions
 * ======================================================================== */

static uint32_t prng_seed = 123456789u;

void ba_set_seed(int32_t seed) {
    prng_seed = (seed != 0) ? (uint32_t)seed : (uint32_t)time(NULL);
}

int32_t ba_get_seed(void) {
    return (int32_t)prng_seed;
}

/* LCG with 64-bit intermediate to avoid overflow.
 * Uses standard glibc constants for compatibility. */
static inline double prng_uniform(void) {
    prng_seed = (uint32_t)(((uint64_t)prng_seed * 1103515245u + 12345u) & 0x7FFFFFFFu);
    return (double)prng_seed / 2147483647.0;
}

static inline int32_t prng_range(int32_t lo, int32_t hi) {
    if (lo >= hi) return lo;
    return lo + (int32_t)(prng_uniform() * (double)(hi - lo));
}

/* ========================================================================
 * SECTION 2: Cumulative Sampling (Roulette Wheel)
 *
 * Maintains an array where cum[i] = sum of degrees of nodes 0..i.
 * To sample a node with probability proportional to degree:
 *   1. Pick r in [0, total_degree)
 *   2. Binary search for smallest i such that cum[i] > r
 * ======================================================================== */

typedef struct {
    int32_t *cum;        /* cumulative degree sums */
    int32_t *degree;     /* current degree of each node */
    int32_t  size;       /* allocated size */
    int32_t  total_deg;  /* sum of all degrees */
} cum_sampler_t;

static cum_sampler_t *cum_sampler_alloc(int32_t capacity) {
    cum_sampler_t *cs = (cum_sampler_t *)calloc(1, sizeof(cum_sampler_t));
    if (!cs) return NULL;
    cs->cum = (int32_t *)calloc(capacity, sizeof(int32_t));
    cs->degree = (int32_t *)calloc(capacity, sizeof(int32_t));
    if (!cs->cum || !cs->degree) {
        free(cs->cum); free(cs->degree); free(cs); return NULL;
    }
    cs->size = capacity;
    cs->total_deg = 0;
    return cs;
}

static void cum_sampler_free(cum_sampler_t *cs) {
    if (!cs) return;
    free(cs->cum);
    free(cs->degree);
    free(cs);
}

static int32_t cum_sampler_sample(cum_sampler_t *cs, int32_t num_active) {
    if (cs->total_deg == 0) {
        /* all nodes have equal probability */
        int32_t active = 0;
        for (int32_t i = 0; i < num_active; i++) {
            if (cs->degree[i] >= 0) active++;
        }
        if (active == 0) return 0;
        int32_t r = prng_range(0, active);
        int32_t count = 0;
        for (int32_t i = 0; i < num_active; i++) {
            if (cs->degree[i] >= 0) {
                if (count == r) return i;
                count++;
            }
        }
        return 0;
    }

    int32_t r = prng_range(0, cs->total_deg);
    /* binary search in cumulative array, limited to active nodes */
    int32_t lo = 0, hi = num_active - 1;
    while (lo < hi) {
        int32_t mid = (lo + hi) / 2;
        if (cs->cum[mid] <= r) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    return lo;
}

static void cum_sampler_rebuild(cum_sampler_t *cs, int32_t num_active) {
    cs->total_deg = 0;
    int32_t accum = 0;
    for (int32_t i = 0; i < num_active; i++) {
        int32_t d = cs->degree[i];
        if (d < 0) d = 0;
        accum += d;
        cs->cum[i] = accum;
    }
    cs->total_deg = accum;
}

/* Increment one node's degree in the sampler.
 * After modification, rebuild cumulative array via cum_sampler_rebuild().
 * For O(log N) updates, replace with a Fenwick/BIT tree.
 * Optimized for callers that manage rebuild frequency separately. */
__attribute__((unused))
static void cum_sampler_increment(cum_sampler_t *cs, int32_t node_id) {
    cs->degree[node_id]++;
}

/* Bump a node's degree with active-count tracking (reserved). */
__attribute__((unused))
static void cum_sampler_bump(cum_sampler_t *cs, int32_t node_id,
                              int32_t num_active) {
    (void)num_active;
    cs->degree[node_id]++;
}

/* ========================================================================
 * SECTION 3: Classic BA Generation (Cumulative Sampling)
 * ======================================================================== */

sf_graph_t *ba_generate(const ba_params_t *params) {
    if (!params) return NULL;
    int32_t m0 = params->m0;
    int32_t m  = params->m;
    int32_t N  = params->N;

    if (m0 < 1 || m < 1 || m > m0 || N < m0) return NULL;
    if (params->seed != 0) ba_set_seed(params->seed);

    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;

    /* Step 1: Create initial complete graph K_{m0} */
    for (int32_t i = 0; i < m0; i++) {
        sf_graph_add_node(g);
    }
    for (int32_t i = 0; i < m0; i++) {
        for (int32_t j = i + 1; j < m0; j++) {
            sf_graph_add_edge(g, i, j);
        }
    }

    /* Maintain cumulative sampler for O(log N) node selection */
    cum_sampler_t *cs = cum_sampler_alloc(N);
    if (!cs) { sf_graph_free(g); return NULL; }

    /* Initialize sampler with initial graph */
    for (int32_t i = 0; i < m0; i++) {
        cs->degree[i] = g->degree[i];
    }
    cum_sampler_rebuild(cs, m0);

    /* Step 2: Grow the network */
    for (int32_t t = m0; t < N; t++) {
        /* Add new node */
        sf_graph_add_node(g);

        /* Initialize its sampler entry */
        cs->degree[t] = 0;

        /* Attach m edges via preferential attachment */
        int32_t new_edges = 0;
        int32_t max_attempts = m * 10;  /* prevent infinite loop */
        int32_t attempts = 0;

        while (new_edges < m && attempts < max_attempts) {
            attempts++;

            /* Rebuild cumulative array every edge (O(N) each).
             * Faster would be Fenwick tree O(log N), but N is manageable. */
            cum_sampler_rebuild(cs, t + 1);

            int32_t target = cum_sampler_sample(cs, t + 1);

            /* Avoid self-loops and duplicates */
            if (target == t) continue;
            if (sf_graph_has_edge(g, t, target)) continue;

            sf_graph_add_edge(g, t, target);
            cs->degree[t]++;
            cs->degree[target]++;
            new_edges++;
        }
    }

    cum_sampler_free(cs);
    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 4: Linear (Ball / Copying) Method
 *
 * Uses the "redirection" method for O(N*m) generation:
 *   For each new edge, pick a random edge endpoint from existing edges.
 *   This is equivalent to degree-proportional sampling.
 *
 * Algorithm (Kleinberg et al., 1999):
 *   Maintain a list of edge endpoints. Each time a node i receives a new
 *   edge, append i to the list. Then:
 *     target = endpoint_list[random_index]
 *   Since each node appears k_i times, selection probability ∝ k_i.
 * ======================================================================== */

sf_graph_t *ba_generate_linear(const ba_params_t *params) {
    if (!params) return NULL;
    int32_t m0 = params->m0;
    int32_t m  = params->m;
    int32_t N  = params->N;

    if (m0 < 1 || m < 1 || m > m0 || N < m0) return NULL;
    if (params->seed != 0) ba_set_seed(params->seed);

    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;

    /* initialize complete graph */
    for (int32_t i = 0; i < m0; i++) {
        sf_graph_add_node(g);
    }
    for (int32_t i = 0; i < m0; i++) {
        for (int32_t j = i + 1; j < m0; j++) {
            sf_graph_add_edge(g, i, j);
        }
    }

    /* endpoint list: each edge contributes 2 entries */
    int32_t ep_capacity = 2 * m0 * m0 + 2 * N * m;
    int32_t *endpoints = (int32_t *)malloc(ep_capacity * sizeof(int32_t));
    if (!endpoints) { sf_graph_free(g); return NULL; }

    int32_t ep_count = 0;
    /* populate initial endpoints */
    for (int32_t i = 0; i < m0; i++) {
        for (int32_t j = 0; j < g->degree[i]; j++) {
            if (ep_count < ep_capacity) {
                endpoints[ep_count++] = i;
            }
        }
    }

    /* grow the network */
    for (int32_t t = m0; t < N; t++) {
        sf_graph_add_node(g);

        for (int32_t e = 0; e < m; e++) {
            if (ep_count == 0) break;

            /* Pick random edge endpoint */
            int32_t r = prng_range(0, ep_count);
            int32_t target = endpoints[r];

            /* Avoid duplicates and self-loops */
            int32_t retries = 0;
            while ((target == t || sf_graph_has_edge(g, t, target))
                   && retries < 100) {
                r = prng_range(0, ep_count);
                target = endpoints[r];
                retries++;
            }

            if (target != t && !sf_graph_has_edge(g, t, target)) {
                sf_graph_add_edge(g, t, target);

                /* Update endpoint list: each new edge adds both endpoints */
                if (ep_count + 1 < ep_capacity) {
                    endpoints[ep_count++] = t;
                }
                if (ep_count + 1 < ep_capacity) {
                    endpoints[ep_count++] = target;
                }
            }
        }
    }

    free(endpoints);
    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 5: Extended BA Models
 *
 * Nonlinear:  Pi ∝ ki^alpha
 *   alpha < 1: stretched exponential degree distribution
 *   alpha = 1: classic BA, P(k) ~ k^(-3)
 *   alpha > 1: "winner-takes-all" (gelation, one node gets most edges)
 *
 * Fitness (Bianconi-Barabási):
 *   Pi ∝ eta_i * ki
 *   where eta_i ~ rho(eta) is node fitness
 *
 * Aging:
 *   Pi ∝ ki * (t - ti)^(-nu)
 *   where nu = aging_rate, ti = birth time of node i
 * ======================================================================== */

sf_graph_t *ba_generate_extended(const ba_params_t *base_params,
                                 const ba_extended_params_t *ext_params) {
    if (!base_params || !ext_params) return NULL;

    int32_t m0 = base_params->m0;
    int32_t m  = base_params->m;
    int32_t N  = base_params->N;

    if (m0 < 1 || m < 1 || m > m0 || N < m0) return NULL;
    if (base_params->seed != 0) ba_set_seed(base_params->seed);

    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;

    /* initialize complete graph */
    for (int32_t i = 0; i < m0; i++) sf_graph_add_node(g);
    for (int32_t i = 0; i < m0; i++)
        for (int32_t j = i + 1; j < m0; j++)
            sf_graph_add_edge(g, i, j);

    /* allocate birth times (for aging model) */
    int32_t *birth_time = (int32_t *)calloc(N, sizeof(int32_t));
    double  *fitness    = NULL;
    if (ext_params->variant == BA_FITNESS || ext_params->fitness) {
        fitness = (double *)malloc(N * sizeof(double));
        if (ext_params->fitness) {
            memcpy(fitness, ext_params->fitness, N * sizeof(double));
        } else {
            /* draw from uniform distribution on [0.5, 1.5] */
            for (int32_t i = 0; i < m0; i++) {
                fitness[i] = 0.5 + prng_uniform();
            }
        }
    }

    for (int32_t i = 0; i < m0; i++) birth_time[i] = 0;

    /* growth loop */
    for (int32_t t = m0; t < N; t++) {
        sf_graph_add_node(g);
        birth_time[t] = t;

        if (fitness && (ext_params->variant == BA_FITNESS)) {
            fitness[t] = 0.5 + prng_uniform();
        }

        int32_t edges_added = 0;
        int32_t attempts = 0;
        int32_t max_attempts = m * 20;

        while (edges_added < m && attempts < max_attempts) {
            attempts++;

            /* compute attachment probabilities */
            /* use rejection sampling (approximate) */
            double total_weight = 0.0;
            for (int32_t i = 0; i < t; i++) {
                double w = 1.0;
                double ki = (double)g->degree[i];

                switch (ext_params->variant) {
                case BA_CLASSIC:
                    w = ki;
                    break;
                case BA_NONLINEAR:
                    if (ki > 0) w = pow(ki, ext_params->alpha);
                    else w = (ext_params->alpha > 0) ? 0.0 : 1.0;
                    break;
                case BA_FITNESS:
                    w = fitness[i] * ki;
                    break;
                case BA_AGING:
                    if (ki > 0) {
                        double age = pow((double)(t - birth_time[i]),
                                         ext_params->aging_rate);
                        if (age > 0.0) w = ki / age;
                        else w = ki;
                    }
                    break;
                case BA_INITIAL_ATTRACTIVE:
                    w = ki + ext_params->A;
                    break;
                }
                if (w < 0.0) w = 0.0;
                total_weight += w;
            }

            if (total_weight <= 0.0) break;

            /* select target via roulette wheel */
            double r = prng_uniform() * total_weight;
            double accum = 0.0;
            int32_t target = -1;

            for (int32_t i = 0; i < t; i++) {
                double w = 1.0;
                double ki = (double)g->degree[i];

                switch (ext_params->variant) {
                case BA_CLASSIC:
                    w = ki;
                    break;
                case BA_NONLINEAR:
                    if (ki > 0) w = pow(ki, ext_params->alpha);
                    else w = (ext_params->alpha > 0) ? 0.0 : 1.0;
                    break;
                case BA_FITNESS:
                    w = fitness[i] * ki;
                    break;
                case BA_AGING:
                    if (ki > 0) {
                        double age = pow((double)(t - birth_time[i]),
                                         ext_params->aging_rate);
                        if (age > 0.0) w = ki / age;
                        else w = ki;
                    }
                    break;
                case BA_INITIAL_ATTRACTIVE:
                    w = ki + ext_params->A;
                    break;
                }
                if (w < 0.0) w = 0.0;
                accum += w;
                if (accum >= r) { target = i; break; }
            }

            if (target < 0 || target == t) continue;
            if (sf_graph_has_edge(g, t, target)) continue;

            sf_graph_add_edge(g, t, target);
            edges_added++;
        }
    }

    free(birth_time);
    free(fitness);
    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 6: Theoretical Degree Distributions
 *
 * For classic BA with parameter m:
 *   P(k) = 2 * m * (m + 1) / [k * (k + 1) * (k + 2)]
 *
 * This can be derived from the continuum theory:
 *   ∂k_i/∂t = m * k_i / (2*t)
 *   → k_i(t) = m * sqrt(t/ti)
 *   → P(k) = 2 * m^2 / k^3    (for large k)
 *
 * The exact discrete form was derived by Dorogovtsev et al. (2000) and
 * Krapivsky et al. (2000) from the master equation approach.
 *
 * Cumulative: P_cum(k) = sum_{i=k}^inf P(i) ≈ 2*m*(m+1)/(k*(k+1))
 * ======================================================================== */

void ba_theoretical_pk(int32_t k_min, int32_t k_max, int32_t m, double *pk) {
    if (!pk || k_min < 0 || k_max < k_min) return;

    for (int32_t k = k_min; k <= k_max; k++) {
        if (k < m) {
            pk[k - k_min] = 0.0;  /* nodes have minimum degree m in BA */
        } else {
            double num = 2.0 * (double)m * (double)(m + 1);
            double denom = (double)k * (double)(k + 1) * (double)(k + 2);
            pk[k - k_min] = num / denom;
        }
    }
}

void ba_theoretical_cumulative(int32_t k_min, int32_t k_max, int32_t m,
                                double *pcum) {
    if (!pcum || k_min < 0 || k_max < k_min) return;

    /* P_cum(k) = sum_{i=k}^{inf} 2*m*(m+1)/(i*(i+1)*(i+2))
     * Using partial fractions:
     * 2m(m+1)/(i(i+1)(i+2)) = m(m+1) * [1/(i(i+1)) - 1/((i+1)(i+2))]
     *
     * So the sum telescopes:
     * P_cum(k) = m(m+1) / (k(k+1))
     */

    for (int32_t k = k_min; k <= k_max; k++) {
        if (k < 1) {
            pcum[k - k_min] = 1.0;
        } else {
            double val = (double)m * (double)(m + 1) /
                         ((double)k * (double)(k + 1));
            if (val > 1.0) val = 1.0;
            pcum[k - k_min] = val;
        }
    }
}
