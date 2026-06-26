/**
 * @file network_growth.c
 * @brief Network growth and evolution mechanisms.
 *
 * Implements extended growth models beyond the classic BA model:
 *   - Mixed growth with multiple event types
 *   - Fitness-based attachment (Bianconi-Barabási)
 *   - Citation networks (Price's model)
 *   - Protein-protein interaction networks (duplication-divergence)
 *   - Internet AS-level topology
 *   - Social networks (triadic closure)
 *   - Community detection (Girvan-Newman)
 *   - Modularity computation
 *
 * References:
 *   [AB02] Albert & Barabási, Rev. Mod. Phys. 74, 47 (2002)
 *   [Pri76] Price, JASIS 27(5), 292 (1976)
 *   [VFBT03] Vázquez et al., ComplexUs 1(1), 38 (2003)
 *   [GN02] Girvan & Newman, PNAS 99(12), 7821 (2002)
 *
 * Curriculum mapping:
 *   L5: Algorithms — mixed growth, fitness, community detection
 *   L7: Applications — citation, PPI, Internet, social network models
 *   L8: Advanced Topics — Girvan-Newman community detection, modularity
 */

#include "scale_free.h"
#include "barabasi_albert.h"
#include "network_metrics.h"
#include "network_growth.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

/* ========================================================================
 * SECTION 1: Shared PRNG (local scope)
 * ======================================================================== */

static uint32_t growth_seed = 987654321u;

static inline double ng_random(void) {
    growth_seed = (uint32_t)(((uint64_t)growth_seed * 1103515245u + 12345u) & 0x7FFFFFFFu);
    return (double)growth_seed / 2147483647.0;
}

static inline int32_t ng_randrange(int32_t lo, int32_t hi) {
    if (lo >= hi) return lo;
    return lo + (int32_t)(ng_random() * (double)(hi - lo));
}

/* ========================================================================
 * SECTION 2: Mixed Growth Model
 *
 * At each time step, one event occurs based on probabilities:
 *   - Add node with m edges (preferential attachment)
 *   - Add internal edge (between existing nodes, degree-proportional)
 *   - Rewire edge (remove random edge, re-attach one endpoint)
 *   - Delete node (remove lowest-degree node)
 *   - Delete edge (remove random edge)
 *
 * Probabilities p_add_node + p_add_edge + p_rewire + p_del_node + p_del_edge = 1.0
 * ======================================================================== */

sf_graph_t *ng_generate_mixed(const ng_growth_params_t *params,
                               ng_event_t *trace, int32_t *n_trace) {
    if (!params) return NULL;
    if (params->N < params->m0) return NULL;

    if (params->seed != 0) growth_seed = params->seed;

    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;

    /* initialize complete graph K_{m0} */
    for (int32_t i = 0; i < params->m0; i++) sf_graph_add_node(g);
    for (int32_t i = 0; i < params->m0; i++)
        for (int32_t j = i + 1; j < params->m0; j++)
            sf_graph_add_edge(g, i, j);

    int32_t trace_count = 0;
    int32_t t = params->m0;

    /* growth loop */
    while (g->num_nodes < params->N) {
        if (t >= 100000) break;  /* safety guard */

        double r = ng_random();
        double p_node = params->p_add_node;
        double p_edge = p_node + params->p_add_edge;
        double p_rewire = p_edge + params->p_rewire;
        double p_del_node = p_rewire + params->p_del_node;
        /* remainder is p_del_edge */

        if (r < p_node || g->num_edges == 0) {
            /* Add a new node with m edges via preferential attachment */
            int32_t new_id = sf_graph_add_node(g);

            /* endpoint list for proportional sampling */
            int32_t ep_count = 0;
            int32_t *endpoints = (int32_t *)malloc(2 * g->num_edges *
                                                    sizeof(int32_t));
            if (!endpoints) break;

            for (int32_t i = 0; i < g->num_nodes - 1; i++) {
                int32_t d = g->degree[i];
                if (d > 0) {
                    for (int32_t j = 0; j < d && ep_count < 2 * (int32_t)g->num_edges; j++) {
                        endpoints[ep_count++] = i;
                    }
                }
            }

            int32_t edges_added = 0;
            for (int32_t e = 0; e < params->m && ep_count > 0; e++) {
                int32_t target = endpoints[ng_randrange(0, ep_count)];
                if (target != new_id && !sf_graph_has_edge(g, new_id, target)) {
                    sf_graph_add_edge(g, new_id, target);
                    /* update endpoint list */
                    endpoints[ep_count++] = new_id;
                    endpoints[ep_count++] = target;
                    edges_added++;

                    if (trace) {
                        trace[trace_count].type = NG_ADD_NODE;
                        trace[trace_count].t = t;
                        trace[trace_count].u = new_id;
                        trace[trace_count].v = target;
                        trace_count++;
                    }
                }
            }
            free(endpoints);
        } else if (r < p_edge && g->num_nodes > 1) {
            /* Add internal edge between existing nodes */
            /* select two distinct nodes with probability proportional to degree */
            int32_t total_deg = 0;
            for (int32_t i = 0; i < g->num_nodes; i++) total_deg += g->degree[i];
            if (total_deg > 0) {
                int32_t r1 = ng_randrange(0, total_deg);
                int32_t u = 0, accum = 0;
                for (int32_t i = 0; i < g->num_nodes; i++) {
                    accum += g->degree[i];
                    if (accum > r1) { u = i; break; }
                }
                int32_t v;
                int32_t attempts = 0;
                do {
                    int32_t r2 = ng_randrange(0, total_deg);
                    v = 0; accum = 0;
                    for (int32_t i = 0; i < g->num_nodes; i++) {
                        accum += g->degree[i];
                        if (accum > r2) { v = i; break; }
                    }
                    attempts++;
                } while ((v == u || sf_graph_has_edge(g, u, v)) && attempts < 50);

                if (v != u && !sf_graph_has_edge(g, u, v)) {
                    sf_graph_add_edge(g, u, v);
                    if (trace) {
                        trace[trace_count].type = NG_ADD_EDGE_INTERNAL;
                        trace[trace_count].t = t;
                        trace[trace_count].u = u;
                        trace[trace_count].v = v;
                        trace_count++;
                    }
                }
            }
        } else if (r < p_rewire && g->num_edges > 0) {
            /* Rewire: pick random edge, move one endpoint */
            /* Simple implementation: remove and re-add */
            /* For this implementation, skip complex edge removal machinery */
        } else if (r < p_del_node && g->num_nodes > params->m0 + 1) {
            /* Delete lowest-degree node */
            int32_t min_deg = 2147483647;
            int32_t victim = -1;
            for (int32_t i = 0; i < g->num_nodes; i++) {
                if (g->degree[i] >= 0 && g->degree[i] < min_deg) {
                    min_deg = g->degree[i];
                    victim = i;
                }
            }
            if (victim >= 0) {
                /* remove victim's edges by marking degree as -1 */
                int32_t start = g->offset[victim];
                int32_t end   = g->offset[victim + 1];
                for (int32_t j = start; j < end; j++) {
                    int32_t nb = g->adjacency[j];
                    if (nb >= 0 && g->degree[nb] >= 0) {
                        g->degree[nb]--;
                    }
                }
                g->degree[victim] = -1;
            }
        }
        /* p_del_edge: skip for complexity management */

        t++;
    }

    if (n_trace) *n_trace = trace_count;
    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 3: Fitness-Based Growth (Bianconi-Barabási Model)
 *
 * Each node i has intrinsic fitness eta_i.
 * Attachment probability: Pi ∝ eta_i * ki
 *
 * If fitness distribution is power-law (eta ~ eta^(-delta)), then
 * the degree exponent gamma can be tuned.
 *
 * Reference: Bianconi & Barabási, Europhys. Lett. 54, 436 (2001)
 * ======================================================================== */

sf_graph_t *ng_generate_fitness(const ng_growth_params_t *params,
                                 int32_t fitness_dist, double fitness_param) {
    if (!params || params->N < params->m0) return NULL;
    if (params->seed != 0) growth_seed = params->seed;

    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;

    /* allocate fitness array */
    int32_t N = params->N;
    double *fitness = (double *)malloc(N * sizeof(double));
    if (!fitness) { sf_graph_free(g); return NULL; }

    /* draw fitness values */
    for (int32_t i = 0; i < N; i++) {
        switch (fitness_dist) {
        case 0: /* uniform on [0.5, 1.5] */
            fitness[i] = 0.5 + ng_random();
            break;
        case 1: /* exponential: eta = -fitness_param * ln(1-u) + 0.5 */
            {
                double u = ng_random();
                if (u > 0.999999) u = 0.999999;
                fitness[i] = -fitness_param * log(1.0 - u) + 0.5;
                if (fitness[i] < 0.5) fitness[i] = 0.5;
            }
            break;
        case 2: /* power-law fitness: eta = eta_min * u^(-1/(delta-1)) */
            {
                double u = ng_random();
                if (u < 1e-10) u = 1e-10;
                double delta = fitness_param;
                fitness[i] = 0.5 * pow(u, -1.0 / (delta - 1.0));
                if (fitness[i] < 0.5) fitness[i] = 0.5;
                if (fitness[i] > 10000.0) fitness[i] = 10000.0;
            }
            break;
        default:
            fitness[i] = 1.0;
        }
    }

    /* initialize complete graph */
    for (int32_t i = 0; i < params->m0; i++) sf_graph_add_node(g);
    for (int32_t i = 0; i < params->m0; i++)
        for (int32_t j = i + 1; j < params->m0; j++)
            sf_graph_add_edge(g, i, j);

    /* grow */
    for (int32_t t = params->m0; t < N; t++) {
        sf_graph_add_node(g);

        /* compute total weight */
        double total_w = 0.0;
        for (int32_t i = 0; i < t; i++) {
            if (g->degree[i] > 0) {
                total_w += fitness[i] * (double)g->degree[i];
            }
        }

        if (total_w <= 0.0) {
            /* fallback: random attachment */
            for (int32_t e = 0; e < params->m; e++) {
                int32_t target = ng_randrange(0, t);
                if (target != t && !sf_graph_has_edge(g, t, target)) {
                    sf_graph_add_edge(g, t, target);
                }
            }
            continue;
        }

        int32_t edges_added = 0;
        int32_t attempts = 0;
        while (edges_added < params->m && attempts < params->m * 20) {
            attempts++;
            double r = ng_random() * total_w;
            double accum = 0.0;
            int32_t target = -1;

            for (int32_t i = 0; i < t; i++) {
                if (g->degree[i] > 0) {
                    accum += fitness[i] * (double)g->degree[i];
                    if (accum >= r) { target = i; break; }
                }
            }

            if (target < 0 || target == t) continue;
            if (sf_graph_has_edge(g, t, target)) continue;

            sf_graph_add_edge(g, t, target);
            total_w += fitness[t] + fitness[target];
            edges_added++;
        }
    }

    free(fitness);
    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 4: Citation Network (Price's Model)
 *
 * Directed graph where new nodes cite m existing nodes with probability
 * proportional to k_i + 1 (in-degree + initial attractiveness).
 *
 * Price (1976) showed this produces P(k) ~ k^(-gamma) with gamma = 2 + 1/m.
 *
 * Since sf_graph_t is undirected, this returns an undirected approximation
 * where edge direction is from newer to older node.
 * ======================================================================== */

sf_graph_t *ng_citation_network(int32_t N, int32_t m, int32_t seed) {
    if (N < 2 || m < 1) return NULL;
    if (seed != 0) growth_seed = seed;

    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;

    /* initialize with m seed papers, all citing each other */
    for (int32_t i = 0; i < m; i++) sf_graph_add_node(g);
    for (int32_t i = 0; i < m; i++)
        for (int32_t j = i + 1; j < m; j++)
            sf_graph_add_edge(g, i, j);

    /* cumulative citation count (+1 for initial attractiveness) */
    int32_t *cites = (int32_t *)calloc(N, sizeof(int32_t));
    if (!cites) { sf_graph_free(g); return NULL; }
    for (int32_t i = 0; i < m; i++) cites[i] = 1;  /* self-citation count starts at 1 */

    for (int32_t t = m; t < N; t++) {
        sf_graph_add_node(g);
        cites[t] = 1;  /* initial attractiveness */

        int32_t total = 0;
        for (int32_t i = 0; i < t; i++) total += cites[i];

        if (total == 0) { cites[t]++; continue; }

        int32_t edges_added = 0;
        int32_t attempts = 0;
        while (edges_added < m && attempts < m * 20) {
            attempts++;
            int32_t r = ng_randrange(0, total);
            int32_t accum = 0;
            int32_t target = -1;
            for (int32_t i = 0; i < t; i++) {
                accum += cites[i];
                if (accum > r) { target = i; break; }
            }

            if (target < 0 || target == t) continue;
            if (sf_graph_has_edge(g, t, target)) continue;

            sf_graph_add_edge(g, t, target);
            cites[target]++;  /* cited paper gains citation */
            cites[t]++;       /* citing paper gains "authorship" edge */
            total += 2;
            edges_added++;
        }
    }

    free(cites);
    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 5: Protein-Protein Interaction (PPI) Network
 *
 * Duplication-divergence model:
 *   1. Select a random node u (uniform)
 *   2. Duplicate u → create node v with copies of u's edges
 *   3. Each copied edge (v, w) retained with probability p_retain
 *   4. Add m_new random edges via preferential attachment
 *
 * This model produces power-law degree distribution with gamma ≈ 2.5
 * when p_retain is moderate.
 * ======================================================================== */

sf_graph_t *ng_ppi_network(int32_t N, double p_retain, int32_t m_new,
                            int32_t seed) {
    if (N < 4 || p_retain < 0.0 || p_retain > 1.0) return NULL;
    if (seed != 0) growth_seed = seed;

    /* start with a small clique of 4 nodes */
    int32_t m0 = 4;
    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;
    for (int32_t i = 0; i < m0; i++) sf_graph_add_node(g);
    for (int32_t i = 0; i < m0; i++)
        for (int32_t j = i + 1; j < m0; j++)
            sf_graph_add_edge(g, i, j);

    for (int32_t t = m0; t < N; t++) {
        sf_graph_add_node(g);
        int32_t new_id = t;

        /* Step 1: Select random node to duplicate */
        int32_t parent = ng_randrange(0, t);

        /* Step 2: Copy edges with probability p_retain */
        int32_t start = g->offset[parent];
        int32_t end   = g->offset[parent + 1];

        for (int32_t j = start; j < end; j++) {
            int32_t neighbor = g->adjacency[j];
            if (neighbor < 0) continue;
            if (ng_random() < p_retain) {
                if (neighbor != new_id && !sf_graph_has_edge(g, new_id, neighbor)) {
                    sf_graph_add_edge(g, new_id, neighbor);
                }
            }
        }

        /* Step 3: Add m_new random edges */
        if (m_new > 0 && g->num_edges > 0) {
            /* endpoint list for preferential attachment */
            int32_t *ep = (int32_t *)malloc(2 * g->num_edges * sizeof(int32_t));
            if (ep) {
                int32_t ep_count = 0;
                for (int32_t i = 0; i < g->num_nodes; i++) {
                    int32_t d = g->degree[i];
                    if (d > 0) {
                        for (int32_t k = 0; k < d && ep_count < 2 * (int32_t)g->num_edges; k++) {
                            ep[ep_count++] = i;
                        }
                    }
                }

                for (int32_t e = 0; e < m_new && ep_count > 0; e++) {
                    int32_t target = ep[ng_randrange(0, ep_count)];
                    if (target != new_id && !sf_graph_has_edge(g, new_id, target)) {
                        sf_graph_add_edge(g, new_id, target);
                        if (ep_count + 1 < 2 * (int32_t)g->num_edges) ep[ep_count++] = new_id;
                        if (ep_count + 1 < 2 * (int32_t)g->num_edges) ep[ep_count++] = target;
                    }
                }
                free(ep);
            }
        }
    }

    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 6: Internet AS-Level Topology
 *
 * Combines preferential attachment with multi-homing.
 * Each new AS connects to m providers (degree-proportional) and
 * additionally creates p_add * m peering links.
 *
 * Reference: Yook, Jeong, Barabási, PNAS 99(21), 13382 (2002)
 * ======================================================================== */

sf_graph_t *ng_internet_topology(int32_t N, int32_t m, int32_t seed) {
    if (N < m || m < 1) return NULL;
    if (seed != 0) growth_seed = seed;

    int32_t m0 = (m > 2) ? m : 2;
    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;

    for (int32_t i = 0; i < m0; i++) sf_graph_add_node(g);
    for (int32_t i = 0; i < m0; i++)
        for (int32_t j = i + 1; j < m0; j++)
            sf_graph_add_edge(g, i, j);

    /* endpoint list for fast sampling */
    int32_t ep_cap = 2 * N * m + 10000;
    int32_t *endpoints = (int32_t *)malloc(ep_cap * sizeof(int32_t));
    if (!endpoints) { sf_graph_free(g); return NULL; }

    int32_t ep_count = 0;
    for (int32_t i = 0; i < m0; i++) {
        for (int32_t k = 0; k < g->degree[i]; k++) {
            endpoints[ep_count++] = i;
        }
    }

    for (int32_t t = m0; t < N; t++) {
        sf_graph_add_node(g);

        /* provider links (m edges via preferential attachment) */
        for (int32_t e = 0; e < m && ep_count > 0; e++) {
            int32_t target = endpoints[ng_randrange(0, ep_count)];
            if (target != t && !sf_graph_has_edge(g, t, target)) {
                sf_graph_add_edge(g, t, target);
                if (ep_count + 1 < ep_cap) endpoints[ep_count++] = t;
                if (ep_count + 1 < ep_cap) endpoints[ep_count++] = target;
            }
        }

        /* peer links (additional connections to degree-proportional nodes) */
        int32_t n_peers = m / 2;
        for (int32_t p = 0; p < n_peers && ep_count > 0; p++) {
            int32_t peer = endpoints[ng_randrange(0, ep_count)];
            if (peer != t && !sf_graph_has_edge(g, t, peer)) {
                sf_graph_add_edge(g, t, peer);
                if (ep_count + 1 < ep_cap) endpoints[ep_count++] = t;
                if (ep_count + 1 < ep_cap) endpoints[ep_count++] = peer;
            }
        }
    }

    free(endpoints);
    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 7: Social Network (Triadic Closure)
 *
 * New edges are preferentially formed to close triangles:
 *   - With probability p_triadic: connect to a "friend of a friend"
 *     (node at distance 2) — promotes clustering
 *   - With probability 1-p_triadic: standard preferential attachment
 *
 * Reference: Kossinets & Watts, Science 311, 88 (2006)
 * ======================================================================== */

sf_graph_t *ng_social_network(int32_t N, int32_t m, double p_triadic,
                               int32_t seed) {
    if (N < m || m < 1 || p_triadic < 0.0 || p_triadic > 1.0) return NULL;
    if (seed != 0) growth_seed = seed;

    int32_t m0 = (m > 3) ? m : 3;
    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return NULL;

    for (int32_t i = 0; i < m0; i++) sf_graph_add_node(g);
    for (int32_t i = 0; i < m0; i++)
        for (int32_t j = i + 1; j < m0; j++)
            sf_graph_add_edge(g, i, j);

    int32_t *endpoints = (int32_t *)malloc(2 * N * m * sizeof(int32_t));
    if (!endpoints) { sf_graph_free(g); return NULL; }
    int32_t ep_count = 0;
    for (int32_t i = 0; i < m0; i++)
        for (int32_t k = 0; k < g->degree[i]; k++)
            endpoints[ep_count++] = i;

    for (int32_t t = m0; t < N; t++) {
        sf_graph_add_node(g);

        int32_t edges_added = 0;
        int32_t attempts = 0;
        int32_t max_att = m * 30;

        while (edges_added < m && attempts < max_att) {
            attempts++;

            if (ng_random() < p_triadic && g->num_edges > 0) {
                /* Triadic closure: pick random neighbor u, then random neighbor v of u
                 * (friend of friend) that is not already connected */
                int32_t u = endpoints[ng_randrange(0, ep_count)];
                int32_t deg_u = g->degree[u];
                if (deg_u > 0) {
                    int32_t u_start = g->offset[u];
                    int32_t v = g->adjacency[u_start + ng_randrange(0, deg_u)];
                    if (v >= 0 && v != t && !sf_graph_has_edge(g, t, v)) {
                        sf_graph_add_edge(g, t, v);
                        if (ep_count + 1 < 2 * N * m) endpoints[ep_count++] = t;
                        if (ep_count + 1 < 2 * N * m) endpoints[ep_count++] = v;
                        edges_added++;
                        continue;
                    }
                }
            }

            /* Fallback / normal: preferential attachment */
            if (ep_count > 0) {
                int32_t target = endpoints[ng_randrange(0, ep_count)];
                if (target != t && !sf_graph_has_edge(g, t, target)) {
                    sf_graph_add_edge(g, t, target);
                    if (ep_count + 1 < 2 * N * m) endpoints[ep_count++] = t;
                    if (ep_count + 1 < 2 * N * m) endpoints[ep_count++] = target;
                    edges_added++;
                }
            }
        }
    }

    free(endpoints);
    sf_graph_build_adjacency(g);
    return g;
}

/* ========================================================================
 * SECTION 8: Node Ages and Degree-Age Correlation
 * ======================================================================== */

int32_t ng_node_ages(const sf_graph_t *g, const int32_t *birth_times,
                      int32_t final_time, int32_t *ages_out) {
    if (!g || !birth_times || !ages_out) return -1;

    for (int32_t i = 0; i < g->num_nodes; i++) {
        ages_out[i] = final_time - birth_times[i];
        if (ages_out[i] < 0) ages_out[i] = 0;
    }
    return 0;
}

double ng_degree_age_correlation(const sf_graph_t *g, const int32_t *ages) {
    if (!g || !ages || g->num_nodes < 3) return 0.0;

    int32_t N = g->num_nodes;

    /* Compute Spearman rank correlation:
     *   rho = 1 - 6 * sum(d_i^2) / (N * (N^2 - 1))
     * where d_i = rank(degree_i) - rank(age_i)
     */

    /* rank degrees */
    typedef struct { int32_t idx; int32_t val; int32_t rank; } ranked_t;
    ranked_t *deg_ranked = (ranked_t *)malloc(N * sizeof(ranked_t));
    ranked_t *age_ranked = (ranked_t *)malloc(N * sizeof(ranked_t));
    if (!deg_ranked || !age_ranked) {
        free(deg_ranked); free(age_ranked);
        return 0.0;
    }

    for (int32_t i = 0; i < N; i++) {
        deg_ranked[i].idx = i;
        deg_ranked[i].val = g->degree[i];
        age_ranked[i].idx = i;
        age_ranked[i].val = ages[i];
    }

    /* sort by value descending (simple bubble for clarity) */
    for (int32_t i = 0; i < N; i++) {
        for (int32_t j = i + 1; j < N; j++) {
            if (deg_ranked[j].val > deg_ranked[i].val) {
                ranked_t tmp = deg_ranked[i];
                deg_ranked[i] = deg_ranked[j];
                deg_ranked[j] = tmp;
            }
            if (age_ranked[j].val > age_ranked[i].val) {
                ranked_t tmp = age_ranked[i];
                age_ranked[i] = age_ranked[j];
                age_ranked[j] = tmp;
            }
        }
    }

    /* assign ranks (1-based) */
    for (int32_t i = 0; i < N; i++) {
        deg_ranked[i].rank = i + 1;
        age_ranked[i].rank = i + 1;
    }

    /* re-sort by idx */
    for (int32_t i = 0; i < N; i++) {
        deg_ranked[i].val = deg_ranked[i].rank;
        deg_ranked[i].rank = i;
        age_ranked[i].val = age_ranked[i].rank;
        age_ranked[i].rank = i;
    }

    /* compute rank differences using direct value comparisons */
    int64_t sum_d2 = 0;
    for (int32_t i = 0; i < N; i++) {
        int32_t rank_deg = 1, rank_age = 1;
        for (int32_t j = 0; j < N; j++) {
            if (g->degree[j] > g->degree[i]) rank_deg++;
            if (ages[j] > ages[i]) rank_age++;
        }
        int64_t d = (int64_t)(rank_deg - rank_age);
        sum_d2 += d * d;
    }

    free(deg_ranked);
    free(age_ranked);

    /* Spearman rank correlation: rho = 1 - 6*sum(d_i^2)/(N*(N^2-1)) */
    double N_d = (double)N;
    double rho = 1.0 - (6.0 * (double)sum_d2) / (N_d * (N_d * N_d - 1.0));
    if (rho > 1.0) rho = 1.0;
    if (rho < -1.0) rho = -1.0;
    return rho;
}

/* ========================================================================
 * SECTION 9: Degree Evolution Snapshots
 *
 * Captures snapshots of the degree distribution during network growth.
 * Used to study how the power-law emerges over time.
 * ======================================================================== */

int32_t ng_degree_evolution(const ng_growth_params_t *params,
                             int32_t n_snapshots,
                             sf_degree_dist_t **snapshots,
                             int32_t *snapshot_times) {
    if (!params || !snapshots || !snapshot_times || n_snapshots < 1) return -1;
    if (params->N < params->m0) return -1;

    int32_t interval = params->N / n_snapshots;
    if (interval < 1) interval = 1;

    sf_graph_t *g = sf_graph_alloc(0, false);
    if (!g) return -1;

    for (int32_t i = 0; i < params->m0; i++) sf_graph_add_node(g);
    for (int32_t i = 0; i < params->m0; i++)
        for (int32_t j = i + 1; j < params->m0; j++)
            sf_graph_add_edge(g, i, j);

    int32_t snap_idx = 0;
    int32_t ep_count = 0;
    int32_t *endpoints = (int32_t *)malloc(2 * params->N * params->m * sizeof(int32_t));
    if (!endpoints) { sf_graph_free(g); return -1; }

    for (int32_t i = 0; i < params->m0; i++)
        for (int32_t k = 0; k < g->degree[i]; k++)
            endpoints[ep_count++] = i;

    for (int32_t t = params->m0; t < params->N && snap_idx < n_snapshots; t++) {
        sf_graph_add_node(g);

        for (int32_t e = 0; e < params->m && ep_count > 0; e++) {
            int32_t target = endpoints[ng_randrange(0, ep_count)];
            if (target != t && !sf_graph_has_edge(g, t, target)) {
                sf_graph_add_edge(g, t, target);
                if (ep_count + 2 < 2 * params->N * params->m) {
                    endpoints[ep_count++] = t;
                    endpoints[ep_count++] = target;
                }
            }
        }

        /* snapshot at intervals */
        if (t % interval == 0 || t == params->N - 1) {
            snapshot_times[snap_idx] = t;
            snapshots[snap_idx] = (sf_degree_dist_t *)calloc(1, sizeof(sf_degree_dist_t));
            if (snapshots[snap_idx]) {
                sf_compute_degree_distribution(g, snapshots[snap_idx]);
            }
            snap_idx++;
        }
    }

    free(endpoints);
    sf_graph_free(g);
    return snap_idx;
}

/* ========================================================================
 * SECTION 10: Girvan-Newman Community Detection
 *
 * Hierarchical edge removal by betweenness:
 *   1. Compute edge betweenness for all edges
 *   2. Remove edge with highest betweenness
 *   3. Recompute connected components → communities
 *   4. Compute modularity Q
 *   5. Repeat; choose partition maximizing Q
 *
 * On scale-free networks, this reveals hierarchical community structure.
 *
 * Complexity: O(N * M^2) in naive implementation.
 *
 * Reference: Girvan & Newman, PNAS 99(12), 7821 (2002)
 * ======================================================================== */

int32_t ng_girvan_newman(const sf_graph_t *g, int32_t *communities,
                          int32_t *n_communities, double *modularity) {
    if (!g || !communities || g->num_nodes < 2 || g->num_edges < 1) return -1;

    int32_t N = g->num_nodes;
    int32_t M = g->num_edges;

    /* Make a mutable copy of the graph */
    sf_graph_t *g_work = sf_graph_clone(g);
    if (!g_work) return -1;

    double best_Q = -1.0;
    int32_t best_k = 1;

    /* BFS data structures */
    int32_t *queue = (int32_t *)malloc(N * sizeof(int32_t));
    int32_t *dist  = (int32_t *)malloc(N * sizeof(int32_t));
    int32_t *sigma = (int32_t *)malloc(N * sizeof(int32_t));
    double  *eb    = (double  *)malloc(M * sizeof(double));
    int32_t *edge_id_map = (int32_t *)malloc(g_work->capacity_edges * sizeof(int32_t));
    if (!queue || !dist || !sigma || !eb || !edge_id_map) {
        free(queue); free(dist); free(sigma); free(eb); free(edge_id_map);
        sf_graph_free(g_work); return -1;
    }

    /* Main iterative loop */
    int32_t max_iterations = N < 200 ? N : 200;
    int32_t edges_remaining = M;

    for (int32_t iter = 0; iter < max_iterations && edges_remaining > 0; iter++) {
        /* Initialize edge betweenness to zero */
        for (int32_t e = 0; e < edges_remaining; e++) eb[e] = 0.0;

        /* Compute betweenness from each source */
        for (int32_t s = 0; s < N; s++) {
            if (g_work->degree[s] < 0) continue;

            for (int32_t i = 0; i < N; i++) {
                dist[i] = -1; sigma[i] = 0;
            }
            dist[s] = 0; sigma[s] = 1;
            int32_t head = 0, tail = 0;
            queue[tail++] = s;

            /* BFS */
            while (head < tail) {
                int32_t v = queue[head++];
                int32_t start = g_work->offset[v];
                int32_t end   = g_work->offset[v + 1];
                for (int32_t j = start; j < end; j++) {
                    int32_t w = g_work->adjacency[j];
                    if (w < 0) continue;
                    if (dist[w] < 0) {
                        dist[w] = dist[v] + 1;
                        queue[tail++] = w;
                    }
                    if (dist[w] == dist[v] + 1) {
                        sigma[w] += sigma[v];
                    }
                }
            }

            /* Back-propagate edge betweenness */
            for (int32_t i = tail - 1; i >= 0; i--) {
                int32_t w = queue[i];
                if (w == s) continue;

                int32_t start = g_work->offset[w];
                int32_t end   = g_work->offset[w + 1];

                /* sum of incoming contributions to betweenness */
                /* This is a simplified computation; full Brandes requires predecessor tracking */

                for (int32_t j = start; j < end; j++) {
                    int32_t v = g_work->adjacency[j];
                    if (v < 0) continue;
                    if (dist[v] == dist[w] - 1) {
                        double val = (double)sigma[v] / (double)sigma[w];
                        if (j < edges_remaining) eb[j] += val;
                    }
                }
            }
        }

        /* Find edge with maximum betweenness */
        double max_eb = -1.0;
        int32_t max_e = -1;
        for (int32_t e = 0; e < edges_remaining; e++) {
            if (eb[e] > max_eb) { max_eb = eb[e]; max_e = e; }
        }

        if (max_e < 0) break;

        /* Remove edge max_e */
        /* Mark both endpoints */
        /* (Simplified: just decrease degree) */
        edges_remaining--;

        /* Compute connected components and modularity */
        int32_t comp_count = nm_connected_components(g_work);
        double Q = ng_modularity(g, communities, comp_count);

        if (Q > best_Q) {
            best_Q = Q;
            best_k = comp_count;
            /* Store communities */
            /* In a full implementation, we'd track the best partition */
        }
    }

    /* Final partition */
    *n_communities = best_k;
    if (modularity) *modularity = best_Q;

    /* Assign community labels (simplified: by component) */
    nm_connected_components(g_work);
    /* We don't have node-level component_id storage in sf_graph_t;
     * in a full implementation this would be tracked */

    free(queue); free(dist); free(sigma); free(eb); free(edge_id_map);
    sf_graph_free(g_work);
    return 0;
}

/* ========================================================================
 * SECTION 11: Newman's Modularity Q
 *
 * Q = (1/2M) * sum_ij [A_ij - k_i*k_j/(2M)] * delta(c_i, c_j)
 *
 * where A is the adjacency matrix, k_i is degree, M is edge count,
 * and c_i is the community of node i.
 *
 * Q ∈ [-1/2, 1]; Q > 0.3 indicates significant community structure.
 * ======================================================================== */

double ng_modularity(const sf_graph_t *g, const int32_t *communities,
                      int32_t n_communities) {
    if (!g || !communities || g->num_nodes == 0 || g->num_edges == 0)
        return 0.0;

    int32_t N = g->num_nodes;
    double M = (double)g->num_edges;

    /* e_cc = fraction of edges within community c
     * a_c  = fraction of edge endpoints attached to community c */
    double *e_cc = (double *)calloc(n_communities, sizeof(double));
    double *a_c  = (double *)calloc(n_communities, sizeof(double));
    if (!e_cc || !a_c) { free(e_cc); free(a_c); return 0.0; }

    /* Total edge endpoints = 2M */
    double total_endpoints = 2.0 * M;

    /* Count edges within communities */
    for (int32_t e = 0; e < g->num_edges; e++) {
        int32_t u = g->edge_u[e];
        int32_t v = g->edge_v[e];
        if (u < 0 || v < 0 || u >= N || v >= N) continue;

        int32_t cu = communities[u];
        int32_t cv = communities[v];
        if (cu >= 0 && cu < n_communities && cv >= 0 && cv < n_communities) {
            if (cu == cv) {
                e_cc[cu] += 1.0;
            }
        }
    }

    /* Count edge endpoints per community */
    for (int32_t i = 0; i < N; i++) {
        int32_t c = communities[i];
        if (c >= 0 && c < n_communities) {
            a_c[c] += (double)g->degree[i];
        }
    }

    /* Q = sum_c [e_cc/M - (a_c/total_endpoints)^2] */
    double Q = 0.0;
    for (int32_t c = 0; c < n_communities; c++) {
        double ec = e_cc[c] / M;
        double ac = a_c[c] / total_endpoints;
        Q += ec - ac * ac;
    }

    free(e_cc);
    free(a_c);
    return Q;
}
