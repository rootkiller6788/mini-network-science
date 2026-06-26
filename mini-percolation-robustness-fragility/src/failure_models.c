/**
 * @file failure_models.c
 * @brief Failure and attack model implementations
 *
 * Implements the Motter-Lai cascading overload model, Watts threshold
 * model of social contagion, interdependent network failure propagation
 * (Buldyrev et al. 2010), and age-dependent Weibull failure model.
 *
 * These models demonstrate how local failures can propagate through
 * networks, causing global cascades. The interplay between network
 * topology and failure dynamics is central to understanding the
 * fragility of complex infrastructure systems.
 *
 * References:
 * - Motter & Lai (2002) Phys. Rev. E 66, 065102
 * - Watts (2002) PNAS 99, 5766-5771
 * - Buldyrev et al. (2010) Nature 464, 1025-1028
 * - Crucitti et al. (2004) Phys. Rev. E 69, 045104
 *
 * Level: L5 (Algorithms/Methods) + L7 (Applications)
 */

#include "failure_models.h"
#include "robustness_metrics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* LCG */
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
 * Motter-Lai cascading overload model
 * ========================================================================= */

void failure_motter_lai_init(const network_graph_t *net, double alpha,
                              cascade_state_t *state)
{
    if (!net || !state) return;
    int N = net->n_nodes;

    memset(state, 0, sizeof(*state));
    state->tolerance = alpha;

    state->initial_load = (double*)malloc((size_t)N * sizeof(double));
    state->capacity = (double*)malloc((size_t)N * sizeof(double));
    state->current_load = (double*)malloc((size_t)N * sizeof(double));
    state->failed_nodes = (int*)malloc((size_t)N * sizeof(int));

    if (!state->initial_load || !state->capacity ||
        !state->current_load || !state->failed_nodes) {
        failure_cascade_state_destroy(state);
        return;
    }

    /* Initial load = node betweenness centrality */
    double *betweenness = (double*)malloc((size_t)N * sizeof(double));
    if (!betweenness) {
        failure_cascade_state_destroy(state);
        return;
    }
    robustness_betweenness_centrality(net, betweenness);

    /* Scale betweenness to represent load:
     * L_i(0) = C_B(i) * N (unscaled betweenness gives small numbers) */
    for (int i = 0; i < N; i++) {
        state->initial_load[i] = betweenness[i] * (double)N;
        state->capacity[i] = state->initial_load[i] * (1.0 + alpha);
        state->current_load[i] = state->initial_load[i];
    }
    free(betweenness);

    state->failed_count = 0;
    state->cascade_steps = 0;
}

int failure_motter_lai_trigger(
    const network_graph_t *net,
    cascade_state_t *state,
    const int *seed_nodes,
    int n_seeds)
{
    if (!net || !state || !seed_nodes || n_seeds <= 0) return 0;

    int N = net->n_nodes;
    bool *failed = (bool*)calloc((size_t)N, sizeof(bool));
    if (!failed) return 0;

    /* Mark initial failures */
    for (int i = 0; i < n_seeds; i++) {
        int node = seed_nodes[i];
        if (node >= 0 && node < N) {
            failed[node] = true;
        }
    }

    /* Iteratively propagate cascade */
    int total_failed = n_seeds;
    bool new_failures = true;
    int max_steps = 100;

    while (new_failures && state->cascade_steps < max_steps) {
        new_failures = false;
        state->cascade_steps++;

        /* Recompute loads on the surviving network */
        /* Build subgraph of non-failed nodes */
        int *node_map = (int*)malloc((size_t)N * sizeof(int));
        if (!node_map) break;
        int n_active = 0;
        for (int i = 0; i < N; i++) {
            if (!failed[i]) {
                node_map[i] = n_active++;
            } else {
                node_map[i] = -1;
            }
        }

        if (n_active <= 1) {
            /* Almost all nodes failed */
            free(node_map);
            for (int i = 0; i < N; i++) {
                if (!failed[i]) {
                    failed[i] = true;
                    total_failed++;
                }
            }
            break;
        }

        /* Compute betweenness on the active subgraph using a simplified approach */
        /* For efficiency, we approximate: load on node i ~ sum of shortest paths */
        /* This is a significant simplification that still captures the essence */

        /* Check each active node for overload */
        for (int i = 0; i < N; i++) {
            if (failed[i]) continue;

            /* Simplified overload check:
             * If the node was connected to many failed nodes,
             * its effective load increases */
            double extra_load = 0.0;
            adjacency_t *adj = &net->adj[i];
            for (int e = 0; e < adj->degree; e++) {
                int neighbor = adj->edges[e].target;
                if (failed[neighbor]) {
                    extra_load += state->initial_load[neighbor] /
                                  (double)(net->degree[neighbor] + 1);
                }
            }

            state->current_load[i] = state->initial_load[i] + extra_load;

            if (state->current_load[i] > state->capacity[i]) {
                failed[i] = true;
                total_failed++;
                new_failures = true;
            }
        }

        free(node_map);
    }

    /* Record failed nodes */
    int count = 0;
    for (int i = 0; i < N; i++) {
        if (failed[i] && count < N) {
            state->failed_nodes[count++] = i;
        }
    }
    state->failed_count = count;

    free(failed);
    return total_failed;
}

void failure_cascade_state_destroy(cascade_state_t *state) {
    if (!state) return;
    free(state->initial_load);
    free(state->capacity);
    free(state->current_load);
    free(state->failed_nodes);
    memset(state, 0, sizeof(*state));
}

/* =========================================================================
 * Watts threshold model
 * ========================================================================= */

int failure_watts_threshold(
    const network_graph_t *net,
    const double *thresholds,
    const int *seed_nodes,
    int n_seeds,
    int *failed)
{
    if (!net || !thresholds || !failed || n_seeds <= 0) return 0;

    int N = net->n_nodes;
    bool *is_failed = (bool*)calloc((size_t)N, sizeof(bool));
    if (!is_failed) return 0;

    /* Mark seeds */
    for (int i = 0; i < n_seeds; i++) {
        int node = seed_nodes[i];
        if (node >= 0 && node < N) {
            is_failed[node] = true;
        }
    }

    bool new_failures = true;
    int max_steps = 100;
    int steps = 0;

    while (new_failures && steps < max_steps) {
        new_failures = false;
        steps++;

        for (int i = 0; i < N; i++) {
            if (is_failed[i]) continue;

            /* Count fraction of failed neighbors */
            adjacency_t *adj = &net->adj[i];
            if (adj->degree == 0) continue;

            int failed_neighbors = 0;
            for (int e = 0; e < adj->degree; e++) {
                int neighbor = adj->edges[e].target;
                if (is_failed[neighbor]) failed_neighbors++;
            }

            double frac_failed = (double)failed_neighbors / (double)adj->degree;
            if (frac_failed > thresholds[i]) {
                is_failed[i] = true;
                new_failures = true;
            }
        }
    }

    int total_failed = 0;
    for (int i = 0; i < N; i++) {
        failed[i] = is_failed[i] ? 1 : 0;
        if (is_failed[i]) total_failed++;
    }

    free(is_failed);
    return total_failed;
}

double* failure_generate_uniform_thresholds(int n_nodes, unsigned int seed) {
    if (n_nodes <= 0) return NULL;
    lcg_seed(seed);
    double *thresholds = (double*)malloc((size_t)n_nodes * sizeof(double));
    if (!thresholds) return NULL;
    for (int i = 0; i < n_nodes; i++) {
        thresholds[i] = lcg_uniform();
    }
    return thresholds;
}

double* failure_generate_degree_thresholds(
    const network_graph_t *net, double base_phi)
{
    if (!net) return NULL;
    int N = net->n_nodes;
    double *thresholds = (double*)malloc((size_t)N * sizeof(double));
    if (!thresholds) return NULL;
    for (int i = 0; i < N; i++) {
        if (net->degree[i] > 0) {
            thresholds[i] = base_phi / (double)net->degree[i];
        } else {
            thresholds[i] = 1.0; /* isolated node, can't be influenced */
        }
    }
    return thresholds;
}

/* =========================================================================
 * Interdependent network failure (Buldyrev et al. 2010)
 * ========================================================================= */

int failure_interdependent_networks(
    const network_graph_t *netA,
    const network_graph_t *netB,
    const int *dependency_A_to_B,
    int n_deps_A,
    const int *seed_fail_A,
    int n_seeds_A,
    int *failed_A,
    int *failed_B)
{
    if (!netA || !netB || !dependency_A_to_B || !failed_A || !failed_B) {
        return 0;
    }

    int NA = netA->n_nodes;
    int NB = netB->n_nodes;

    bool *failA = (bool*)calloc((size_t)NA, sizeof(bool));
    bool *failB = (bool*)calloc((size_t)NB, sizeof(bool));
    if (!failA || !failB) { free(failA); free(failB); return 0; }

    /* Initial failures in A */
    for (int i = 0; i < n_seeds_A; i++) {
        int node = seed_fail_A[i];
        if (node >= 0 && node < NA) failA[node] = true;
    }

    bool new_failures = true;
    int max_steps = 50;

    while (new_failures && max_steps-- > 0) {
        new_failures = false;

        /* Step 1: Failures in A propagate to B via dependency links */
        for (int i = 0; i < NA; i++) {
            if (failA[i] && i < n_deps_A) {
                int dep = dependency_A_to_B[i];
                if (dep >= 0 && dep < NB && !failB[dep]) {
                    failB[dep] = true;
                    new_failures = true;
                }
            }
        }

        /* Step 2: Nodes in B disconnected from the giant component fail */
        /* Compute giant component of B among non-failed nodes */
        /* Build adjacency for surviving nodes in B */
        int *comp_id_B = (int*)malloc((size_t)NB * sizeof(int));
        if (!comp_id_B) break;
        for (int i = 0; i < NB; i++) comp_id_B[i] = -1;

        int *queue = (int*)malloc((size_t)NB * sizeof(int));
        if (!queue) { free(comp_id_B); break; }

        int comp_count = 0;
        int *comp_size = (int*)calloc((size_t)NB, sizeof(int));
        if (!comp_size) { free(comp_id_B); free(queue); break; }

        for (int s = 0; s < NB; s++) {
            if (failB[s] || comp_id_B[s] >= 0) continue;
            int qh = 0, qt = 0;
            queue[qt++] = s;
            comp_id_B[s] = comp_count;
            int sz = 0;
            while (qh < qt) {
                int u = queue[qh++];
                sz++;
                adjacency_t *adj = &netB->adj[u];
                for (int e = 0; e < adj->degree; e++) {
                    int v = adj->edges[e].target;
                    if (!failB[v] && comp_id_B[v] < 0) {
                        comp_id_B[v] = comp_count;
                        queue[qt++] = v;
                    }
                }
            }
            comp_size[comp_count] = sz;
            comp_count++;
        }

        /* Find the giant component in B */
        int giant_comp_B = -1, max_sz_B = 0;
        for (int c = 0; c < comp_count; c++) {
            if (comp_size[c] > max_sz_B) {
                max_sz_B = comp_size[c];
                giant_comp_B = c;
            }
        }

        /* Nodes not in the giant component of B fail */
        for (int i = 0; i < NB; i++) {
            if (!failB[i] && comp_id_B[i] != giant_comp_B) {
                failB[i] = true;
                new_failures = true;
            }
        }

        free(comp_id_B);
        free(queue);
        free(comp_size);

        /* Step 3: Failures in B cause dependency failures back to A (simplified) */
        /* In full model, dependencies go both ways. Here we just propagate
         * the cascade in A based on its own giant component among non-failed nodes */
        int *comp_id_A = (int*)malloc((size_t)NA * sizeof(int));
        if (!comp_id_A) break;
        for (int i = 0; i < NA; i++) comp_id_A[i] = -1;

        queue = (int*)malloc((size_t)NA * sizeof(int));
        if (!queue) { free(comp_id_A); break; }

        comp_count = 0;
        comp_size = (int*)calloc((size_t)NA, sizeof(int));
        if (!comp_size) { free(comp_id_A); free(queue); break; }

        for (int s = 0; s < NA; s++) {
            if (failA[s] || comp_id_A[s] >= 0) continue;
            int qh = 0, qt = 0;
            queue[qt++] = s;
            comp_id_A[s] = comp_count;
            int sz = 0;
            while (qh < qt) {
                int u = queue[qh++];
                sz++;
                adjacency_t *adj = &netA->adj[u];
                for (int e = 0; e < adj->degree; e++) {
                    int v = adj->edges[e].target;
                    if (!failA[v] && comp_id_A[v] < 0) {
                        comp_id_A[v] = comp_count;
                        queue[qt++] = v;
                    }
                }
            }
            comp_size[comp_count] = sz;
            comp_count++;
        }

        int giant_comp_A = -1, max_sz_A = 0;
        for (int c = 0; c < comp_count; c++) {
            if (comp_size[c] > max_sz_A) {
                max_sz_A = comp_size[c];
                giant_comp_A = c;
            }
        }

        for (int i = 0; i < NA; i++) {
            if (!failA[i] && comp_id_A[i] != giant_comp_A) {
                failA[i] = true;
                new_failures = true;
            }
        }

        free(comp_id_A);
        free(queue);
        free(comp_size);
    }

    /* Record results */
    int total = 0;
    for (int i = 0; i < NA; i++) {
        failed_A[i] = failA[i] ? 1 : 0;
        if (failA[i]) total++;
    }
    for (int i = 0; i < NB; i++) {
        failed_B[i] = failB[i] ? 1 : 0;
        if (failB[i]) total++;
    }

    free(failA);
    free(failB);
    return total;
}

int* failure_generate_random_dependencies(int n_nodes, unsigned int seed) {
    if (n_nodes <= 0) return NULL;
    int *deps = (int*)malloc((size_t)n_nodes * sizeof(int));
    if (!deps) return NULL;

    lcg_seed(seed);
    /* Create random permutation */
    int *perm = (int*)malloc((size_t)n_nodes * sizeof(int));
    if (!perm) { free(deps); return NULL; }
    for (int i = 0; i < n_nodes; i++) perm[i] = i;

    /* Fisher-Yates shuffle */
    for (int i = n_nodes - 1; i > 0; i--) {
        int j = (int)(lcg_uniform() * (i + 1));
        if (j > i) j = i;
        int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
    }

    for (int i = 0; i < n_nodes; i++) deps[i] = perm[i];
    free(perm);
    return deps;
}

/* =========================================================================
 * Age-dependent failure model (Weibull reliability)
 * ========================================================================= */

int failure_age_dependent(
    const double *ages,
    const double *shapes,
    const double *scales,
    int n_nodes,
    int *failed,
    unsigned int seed)
{
    if (!ages || !shapes || !scales || !failed || n_nodes <= 0) return 0;
    lcg_seed(seed);

    int n_failed = 0;
    for (int i = 0; i < n_nodes; i++) {
        if (scales[i] <= 0.0 || ages[i] < 0.0) {
            failed[i] = 0;
            continue;
        }
        /* Weibull failure probability:
         * F(t) = 1 - exp(-(t/lambda)^k)
         * where t = age, k = shape, lambda = scale */
        double ratio = ages[i] / scales[i];
        double p_fail = 1.0 - exp(-pow(ratio, shapes[i]));

        /* Monte Carlo: fail with probability p_fail */
        if (lcg_uniform() < p_fail) {
            failed[i] = 1;
            n_failed++;
        } else {
            failed[i] = 0;
        }
    }
    return n_failed;
}
