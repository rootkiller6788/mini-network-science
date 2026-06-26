/**
 * @file network_model.c
 * @brief Implementation of network model generation and manipulation
 *
 * Implements generation of various random graph models used in
 * percolation and robustness studies: Erdos-Renyi, configuration model,
 * Barabasi-Albert scale-free, square lattice, and random regular graphs.
 *
 * Each network model illustrates a distinct concept in random graph theory
 * and provides the substrate for percolation simulations.
 *
 * References:
 * - Erdos & Renyi (1959) "On Random Graphs I"
 * - Molloy & Reed (1995) "A Critical Point for Random Graphs"
 * - Barabasi & Albert (1999) "Emergence of Scaling in Random Networks"
 * - Newman (2010) "Networks: An Introduction"
 *
 * Level: L5 (Algorithms/Methods) + L3 (Mathematical Structures)
 */

#include "network_model.h"
#include "robustness_metrics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* Simple linear congruential generator (L'Ecuyer style for reproducibility) */
#define LCG_MODULUS  2147483647
#define LCG_MULT     16807
#define LCG_ADD      0

static unsigned int lcg_state;

static void lcg_seed(unsigned int seed) {
    lcg_state = (seed == 0) ? 1 : seed;
}

static unsigned int lcg_rand(void) {
    lcg_state = (unsigned int)(((unsigned long long)LCG_MULT * lcg_state + LCG_ADD) % LCG_MODULUS);
    return lcg_state;
}

static double lcg_uniform(void) {
    return (double)lcg_rand() / (double)LCG_MODULUS;
}

/* Swap two integers */
static void swap_int(int *a, int *b) {
    int tmp = *a; *a = *b; *b = tmp;
}

/* Fisher-Yates shuffle of an integer array */
static void shuffle_int_array(int *arr, int n) {
    for (int i = n - 1; i > 0; i--) {
        int j = (int)(lcg_uniform() * (i + 1));
        if (j > i) j = i;
        swap_int(&arr[i], &arr[j]);
    }
}

/* =========================================================================
 * Internal: adjacency list helpers
 * ========================================================================= */

/* Add an undirected edge between u and v to the network graph */
static void network_add_edge(network_graph_t *net, int u, int v, int edge_id) {
    if (u < 0 || v < 0 || u >= net->n_nodes || v >= net->n_nodes) return;
    if (u == v) return; /* no self-loops */

    /* Add v to u's adjacency list */
    adjacency_t *adj_u = &net->adj[u];
    if (adj_u->degree >= adj_u->capacity) {
        int new_cap = (adj_u->capacity == 0) ? 4 : adj_u->capacity * 2;
        adj_u->edges = (edge_t*)realloc(adj_u->edges, (size_t)new_cap * sizeof(edge_t));
        adj_u->capacity = new_cap;
    }
    adj_u->edges[adj_u->degree].target = v;
    adj_u->edges[adj_u->degree].edge_id = edge_id;
    adj_u->edges[adj_u->degree].weight = 1.0;
    adj_u->degree++;

    /* Add u to v's adjacency list */
    adjacency_t *adj_v = &net->adj[v];
    if (adj_v->degree >= adj_v->capacity) {
        int new_cap = (adj_v->capacity == 0) ? 4 : adj_v->capacity * 2;
        adj_v->edges = (edge_t*)realloc(adj_v->edges, (size_t)new_cap * sizeof(edge_t));
        adj_v->capacity = new_cap;
    }
    adj_v->edges[adj_v->degree].target = u;
    adj_v->edges[adj_v->degree].edge_id = edge_id;
    adj_v->edges[adj_v->degree].weight = 1.0;
    adj_v->degree++;
}

/* Check if an edge already exists between u and v */
static bool network_has_edge(const network_graph_t *net, int u, int v) {
    if (u < 0 || v < 0 || u >= net->n_nodes || v >= net->n_nodes) return false;
    adjacency_t *adj = &net->adj[u];
    for (int i = 0; i < adj->degree; i++) {
        if (adj->edges[i].target == v) return true;
    }
    return false;
}

/* Allocate and initialize an empty network graph */
network_graph_t* network_alloc(int n_nodes) {
    network_graph_t *net = (network_graph_t*)calloc(1, sizeof(network_graph_t));
    if (!net) return NULL;
    net->n_nodes = n_nodes;
    net->n_edges = 0;
    net->adj = (adjacency_t*)calloc((size_t)n_nodes, sizeof(adjacency_t));
    net->degree = (int*)calloc((size_t)n_nodes, sizeof(int));
    net->betweenness = NULL;
    if (!net->adj || !net->degree) {
        network_destroy(net);
        return NULL;
    }
    return net;
}

/* Rebuild the cached degree array from adjacency lists */
static void network_rebuild_degrees(network_graph_t *net) {
    for (int i = 0; i < net->n_nodes; i++) {
        net->degree[i] = net->adj[i].degree;
    }
}

/* =========================================================================
 * Public API: Network creation
 * ========================================================================= */

network_graph_t* network_create_erdos_renyi(int n_nodes, double p, unsigned int seed) {
    if (n_nodes <= 0) return NULL;
    lcg_seed(seed);
    network_graph_t *net = network_alloc(n_nodes);
    if (!net) return NULL;

    int edge_id = 0;
    for (int i = 0; i < n_nodes; i++) {
        for (int j = i + 1; j < n_nodes; j++) {
            if (lcg_uniform() < p) {
                network_add_edge(net, i, j, edge_id++);
            }
        }
    }
    net->n_edges = edge_id;
    network_rebuild_degrees(net);
    return net;
}

network_graph_t* network_create_configuration_model(
    const int *degree_seq, int n_nodes, unsigned int seed)
{
    if (n_nodes <= 0 || !degree_seq) return NULL;

    /* Validate: sum of degrees must be even */
    int sum_deg = 0;
    for (int i = 0; i < n_nodes; i++) {
        if (degree_seq[i] < 0) return NULL;
        sum_deg += degree_seq[i];
    }
    if (sum_deg % 2 != 0) return NULL;

    lcg_seed(seed);

    /* Create stub list: each node contributes degree_seq[i] stubs */
    int *stubs = (int*)malloc((size_t)sum_deg * sizeof(int));
    if (!stubs) return NULL;
    int idx = 0;
    for (int i = 0; i < n_nodes; i++) {
        for (int d = 0; d < degree_seq[i]; d++) {
            stubs[idx++] = i;
        }
    }

    /* Shuffle stubs and pair them up */
    shuffle_int_array(stubs, sum_deg);

    network_graph_t *net = network_alloc(n_nodes);
    if (!net) { free(stubs); return NULL; }

    int half = sum_deg / 2;
    int edge_id = 0;
    for (int k = 0; k < half; k++) {
        int u = stubs[2 * k];
        int v = stubs[2 * k + 1];
        /* Avoid self-loops and multi-edges by skipping (simple version) */
        if (u != v && !network_has_edge(net, u, v)) {
            network_add_edge(net, u, v, edge_id++);
        }
        /* Note: rejected edges reduce the final edge count from the target;
         * this is the standard configuration model approach */
    }
    free(stubs);
    net->n_edges = edge_id;
    network_rebuild_degrees(net);
    return net;
}

network_graph_t* network_create_barabasi_albert(
    int n_nodes, int m0, int m, unsigned int seed)
{
    if (n_nodes <= 0 || m0 <= 0 || m <= 0 || m > m0) return NULL;
    if (m0 > n_nodes) m0 = n_nodes;

    lcg_seed(seed);
    network_graph_t *net = network_alloc(n_nodes);
    if (!net) return NULL;

    /* Step 1: Create initial complete graph of m0 nodes */
    int edge_id = 0;
    for (int i = 0; i < m0; i++) {
        for (int j = i + 1; j < m0; j++) {
            network_add_edge(net, i, j, edge_id++);
        }
    }

    /* Step 2: Add remaining nodes with preferential attachment */
    /* Maintain cumulative degree sum for roulette-wheel selection */
    int *degree_cumulative = (int*)malloc((size_t)n_nodes * sizeof(int));
    if (!degree_cumulative) { network_destroy(net); return NULL; }

    int cum_sum = 0;
    for (int i = 0; i < m0; i++) {
        cum_sum += net->adj[i].degree;
        degree_cumulative[i] = cum_sum;
    }

    for (int new_node = m0; new_node < n_nodes; new_node++) {
        /* Select m distinct existing nodes with probability ~ degree */
        int added = 0;
        bool *already_selected = (bool*)calloc((size_t)new_node, sizeof(bool));
        if (!already_selected) continue;

        while (added < m && added < new_node) {
            /* Roulette wheel: pick random number in [0, cum_sum) */
            int r = (int)(lcg_uniform() * cum_sum);
            int selected = 0;
            /* Binary search in cumulative array for the selected node */
            int lo = 0, hi = new_node - 1;
            while (lo < hi) {
                int mid = lo + (hi - lo) / 2;
                if (degree_cumulative[mid] > r) {
                    hi = mid;
                } else {
                    lo = mid + 1;
                }
            }
            selected = lo;

            if (!already_selected[selected]) {
                network_add_edge(net, new_node, selected, edge_id++);
                already_selected[selected] = true;
                added++;
            }
        }
        free(already_selected);

        /* Update cumulative degree array for the new node */
        cum_sum += net->adj[new_node].degree;
        degree_cumulative[new_node] = cum_sum;
    }

    free(degree_cumulative);
    net->n_edges = edge_id;
    network_rebuild_degrees(net);
    return net;
}

network_graph_t* network_create_square_lattice(int L, unsigned int seed) {
    if (L < 2) return NULL;
    (void)seed;  /* deterministic structure, seed unused */
    int n_nodes = L * L;
    network_graph_t *net = network_alloc(n_nodes);
    if (!net) return NULL;

    int edge_id = 0;
    for (int i = 0; i < L; i++) {
        for (int j = 0; j < L; j++) {
            int node = i * L + j;
            /* Right neighbor (periodic) */
            int right = i * L + ((j + 1) % L);
            /* Down neighbor (periodic) */
            int down = ((i + 1) % L) * L + j;

            if (node < right && !network_has_edge(net, node, right)) {
                network_add_edge(net, node, right, edge_id++);
            }
            if (node < down && !network_has_edge(net, node, down)) {
                network_add_edge(net, node, down, edge_id++);
            }
        }
    }
    net->n_edges = edge_id;
    network_rebuild_degrees(net);
    return net;
}

network_graph_t* network_create_random_regular(int n_nodes, int d, unsigned int seed) {
    if (n_nodes <= 0 || d < 0 || d >= n_nodes) return NULL;
    if (n_nodes * d % 2 != 0) return NULL;  /* degree sum must be even */

    /* For d=0: empty graph */
    if (d == 0) {
        network_graph_t *net = network_alloc(n_nodes);
        return net;
    }

    int max_attempts = 100;
    for (int attempt = 0; attempt < max_attempts; attempt++) {
        /* Create degree sequence of all d's */
        int *deg_seq = (int*)malloc((size_t)n_nodes * sizeof(int));
        if (!deg_seq) return NULL;
        for (int i = 0; i < n_nodes; i++) deg_seq[i] = d;

        network_graph_t *net = network_create_configuration_model(
            deg_seq, n_nodes, seed + (unsigned int)attempt);
        free(deg_seq);

        if (!net) continue;

        /* Verify all nodes have correct degree */
        bool valid = true;
        for (int i = 0; i < n_nodes; i++) {
            if (net->adj[i].degree != d) {
                valid = false;
                break;
            }
        }
        if (valid) return net;
        network_destroy(net);
    }
    return NULL;  /* failed after max attempts */
}

/* =========================================================================
 * Public API: Network query operations
 * ========================================================================= */

degree_distribution_t* network_degree_distribution(const network_graph_t *net) {
    if (!net) return NULL;
    degree_distribution_t *dd = (degree_distribution_t*)calloc(1, sizeof(degree_distribution_t));
    if (!dd) return NULL;

    /* Find max degree */
    int max_d = 0;
    for (int i = 0; i < net->n_nodes; i++) {
        if (net->degree[i] > max_d) max_d = net->degree[i];
    }
    dd->max_degree = max_d;
    dd->total_nodes = net->n_nodes;

    /* Count degree frequencies */
    dd->pk = (int*)calloc((size_t)(max_d + 1), sizeof(int));
    dd->pk_norm = (double*)calloc((size_t)(max_d + 1), sizeof(double));
    if (!dd->pk || !dd->pk_norm) {
        degree_dist_destroy(dd);
        return NULL;
    }

    for (int i = 0; i < net->n_nodes; i++) {
        int d = net->degree[i];
        if (d <= max_d) dd->pk[d]++;
    }

    /* Normalize and compute moments */
    double inv_N = 1.0 / (double)net->n_nodes;
    dd->mean_degree = 0.0;
    dd->mean_degree_sq = 0.0;
    for (int k = 0; k <= max_d; k++) {
        dd->pk_norm[k] = (double)dd->pk[k] * inv_N;
        dd->mean_degree += (double)k * dd->pk_norm[k];
        dd->mean_degree_sq += (double)(k * k) * dd->pk_norm[k];
    }
    dd->molloy_reed = (dd->mean_degree > 0.0)
        ? dd->mean_degree_sq / dd->mean_degree : 0.0;

    return dd;
}

double network_molloy_reed_kappa(const network_graph_t *net) {
    if (!net || net->n_nodes == 0) return 0.0;
    double sum_k = 0.0, sum_k2 = 0.0;
    for (int i = 0; i < net->n_nodes; i++) {
        double k = (double)net->degree[i];
        sum_k += k;
        sum_k2 += k * k;
    }
    return (sum_k > 0.0) ? sum_k2 / sum_k : 0.0;
}

double network_giant_component_fraction(const network_graph_t *net) {
    if (!net || net->n_nodes == 0) return 0.0;

    bool *visited = (bool*)calloc((size_t)net->n_nodes, sizeof(bool));
    if (!visited) return -1.0;

    int largest_comp = 0;
    int *queue = (int*)malloc((size_t)net->n_nodes * sizeof(int));
    if (!queue) { free(visited); return -1.0; }

    for (int start = 0; start < net->n_nodes; start++) {
        if (visited[start]) continue;

        /* BFS from start */
        int qhead = 0, qtail = 0;
        queue[qtail++] = start;
        visited[start] = true;
        int comp_size = 0;

        while (qhead < qtail) {
            int u = queue[qhead++];
            comp_size++;
            adjacency_t *adj = &net->adj[u];
            for (int e = 0; e < adj->degree; e++) {
                int v = adj->edges[e].target;
                if (!visited[v]) {
                    visited[v] = true;
                    queue[qtail++] = v;
                }
            }
        }
        if (comp_size > largest_comp) largest_comp = comp_size;
    }

    free(queue);
    free(visited);
    return (double)largest_comp / (double)net->n_nodes;
}

bool network_is_connected(const network_graph_t *net) {
    if (!net || net->n_nodes <= 1) return true;
    double gc = network_giant_component_fraction(net);
    return gc >= 0.9999; /* allow small numerical error */
}

int network_count_components(const network_graph_t *net) {
    if (!net) return 0;

    bool *visited = (bool*)calloc((size_t)net->n_nodes, sizeof(bool));
    if (!visited) return -1;

    int n_comps = 0;
    int *queue = (int*)malloc((size_t)net->n_nodes * sizeof(int));
    if (!queue) { free(visited); return -1; }

    for (int start = 0; start < net->n_nodes; start++) {
        if (visited[start]) continue;
        n_comps++;
        int qhead = 0, qtail = 0;
        queue[qtail++] = start;
        visited[start] = true;
        while (qhead < qtail) {
            int u = queue[qhead++];
            adjacency_t *adj = &net->adj[u];
            for (int e = 0; e < adj->degree; e++) {
                int v = adj->edges[e].target;
                if (!visited[v]) {
                    visited[v] = true;
                    queue[qtail++] = v;
                }
            }
        }
    }
    free(queue);
    free(visited);
    return n_comps;
}

/* =========================================================================
 * Public API: Network manipulation
 * ========================================================================= */

/* Comparison function for sorting nodes by degree (descending) */
typedef struct { int index; int value; } indexed_int_t;

static int compare_indexed_int_desc(const void *a, const void *b) {
    const indexed_int_t *ia = (const indexed_int_t *)a;
    const indexed_int_t *ib = (const indexed_int_t *)b;
    if (ib->value != ia->value) return ib->value - ia->value;
    return ia->index - ib->index;
}

int network_remove_nodes(network_graph_t *net, double f,
                          failure_strategy_t strategy, unsigned int seed)
{
    if (!net || f <= 0.0 || net->n_nodes == 0) return 0;
    if (f > 1.0) f = 1.0;

    int n_remove = (int)(f * net->n_nodes);
    if (n_remove <= 0) return 0;
    if (n_remove > net->n_nodes) n_remove = net->n_nodes;

    lcg_seed(seed);

    /* Determine removal order */
    int *remove_list = NULL;

    switch (strategy) {
        case FAILURE_RANDOM: {
            /* Create sequential array and shuffle */
            remove_list = (int*)malloc((size_t)net->n_nodes * sizeof(int));
            if (!remove_list) return 0;
            for (int i = 0; i < net->n_nodes; i++) remove_list[i] = i;
            /* Shuffle only the first n_remove positions efficiently */
            for (int i = 0; i < n_remove; i++) {
                int j = i + (int)(lcg_uniform() * (net->n_nodes - i));
                if (j >= net->n_nodes) j = net->n_nodes - 1;
                swap_int(&remove_list[i], &remove_list[j]);
            }
            break;
        }
        case FAILURE_TARGETED_DEGREE: {
            indexed_int_t *ranked = (indexed_int_t*)malloc(
                (size_t)net->n_nodes * sizeof(indexed_int_t));
            if (!ranked) return 0;
            for (int i = 0; i < net->n_nodes; i++) {
                ranked[i].index = i;
                ranked[i].value = net->degree[i];
            }
            qsort(ranked, (size_t)net->n_nodes, sizeof(indexed_int_t),
                  compare_indexed_int_desc);
            remove_list = (int*)malloc((size_t)n_remove * sizeof(int));
            if (!remove_list) { free(ranked); return 0; }
            for (int i = 0; i < n_remove; i++) {
                remove_list[i] = ranked[i].index;
            }
            free(ranked);
            break;
        }
        case FAILURE_TARGETED_BETWEENNESS: {
            /* Compute betweenness first, then rank by it */
            double *cb = (double*)malloc((size_t)net->n_nodes * sizeof(double));
            if (!cb) return 0;
            robustness_betweenness_centrality(net, cb);
            indexed_int_t *ranked = (indexed_int_t*)malloc(
                (size_t)net->n_nodes * sizeof(indexed_int_t));
            if (!ranked) { free(cb); return 0; }
            for (int i = 0; i < net->n_nodes; i++) {
                ranked[i].index = i;
                /* Scale to int for sorting: betweenness is non-negative */
                ranked[i].value = (int)(cb[i] * 1e9);
            }
            qsort(ranked, (size_t)net->n_nodes, sizeof(indexed_int_t),
                  compare_indexed_int_desc);
            remove_list = (int*)malloc((size_t)n_remove * sizeof(int));
            if (!remove_list) { free(ranked); free(cb); return 0; }
            for (int i = 0; i < n_remove; i++) {
                remove_list[i] = ranked[i].index;
            }
            free(cb);
            free(ranked);
            break;
        }
        default:
            return 0;
    }

    if (!remove_list) return 0;

    /* Perform removal */
    int removed = network_remove_specific_nodes(net, remove_list, n_remove);
    free(remove_list);
    return removed;
}

int network_remove_specific_nodes(network_graph_t *net,
                                   const int *node_indices, int n_remove)
{
    if (!net || !node_indices || n_remove <= 0) return 0;

    /* Mark nodes to remove */
    bool *to_remove = (bool*)calloc((size_t)net->n_nodes, sizeof(bool));
    if (!to_remove) return 0;
    for (int i = 0; i < n_remove; i++) {
        int idx = node_indices[i];
        if (idx >= 0 && idx < net->n_nodes) to_remove[idx] = true;
    }

    /* For each removed node, decrement neighbor degrees and clear edges */
    int edges_removed = 0;
    for (int i = 0; i < net->n_nodes; i++) {
        if (!to_remove[i]) continue;
        /* Remove all edges incident to this node */
        adjacency_t *adj = &net->adj[i];
        for (int e = 0; e < adj->degree; e++) {
            int neighbor = adj->edges[e].target;
            if (neighbor >= 0 && neighbor < net->n_nodes && !to_remove[neighbor]) {
                /* Remove i from neighbor's adjacency list */
                adjacency_t *nadj = &net->adj[neighbor];
                for (int ne = 0; ne < nadj->degree; ne++) {
                    if (nadj->edges[ne].target == i) {
                        /* Swap with last and decrement */
                        nadj->edges[ne] = nadj->edges[nadj->degree - 1];
                        nadj->degree--;
                        edges_removed++;
                        break;
                    }
                }
            }
        }
        /* Clear the removed node's own list */
        free(adj->edges);
        adj->edges = NULL;
        adj->degree = 0;
        adj->capacity = 0;
    }

    /* Update edge count and degree cache */
    net->n_edges -= edges_removed;
    network_rebuild_degrees(net);

    free(to_remove);
    return n_remove;
}

network_graph_t* network_clone(const network_graph_t *net) {
    if (!net) return NULL;
    network_graph_t *clone = network_alloc(net->n_nodes);
    if (!clone) return NULL;

    clone->n_edges = net->n_edges;
    for (int i = 0; i < net->n_nodes; i++) {
        const adjacency_t *src = &net->adj[i];
        adjacency_t *dst = &clone->adj[i];
        dst->capacity = src->degree;
        dst->degree = src->degree;
        if (src->degree > 0) {
            dst->edges = (edge_t*)malloc((size_t)src->degree * sizeof(edge_t));
            if (!dst->edges) { network_destroy(clone); return NULL; }
            memcpy(dst->edges, src->edges, (size_t)src->degree * sizeof(edge_t));
        }
    }
    network_rebuild_degrees(clone);
    return clone;
}

/* =========================================================================
 * Public API: Degree distribution utilities
 * ========================================================================= */

void degree_dist_destroy(degree_distribution_t *dd) {
    if (!dd) return;
    free(dd->pk);
    free(dd->pk_norm);
    free(dd);
}

double* degree_dist_poisson(int max_k, double lambda) {
    if (max_k < 0 || lambda <= 0.0) return NULL;
    double *pk = (double*)malloc((size_t)(max_k + 1) * sizeof(double));
    if (!pk) return NULL;

    /* Compute Poisson probabilities iteratively:
     * P(0) = e^{-lambda}
     * P(k) = P(k-1) * lambda / k */
    double p0 = exp(-lambda);
    pk[0] = p0;
    double sum = p0;
    for (int k = 1; k <= max_k; k++) {
        pk[k] = pk[k-1] * lambda / (double)k;
        sum += pk[k];
    }

    /* Normalize to ensure sum = 1 (accounts for truncation at max_k) */
    if (sum > 0.0) {
        for (int k = 0; k <= max_k; k++) {
            pk[k] /= sum;
        }
    }
    return pk;
}

double* degree_dist_power_law(int k_min, int max_k, double gamma) {
    if (k_min < 1 || max_k < k_min || gamma <= 1.0) return NULL;
    double *pk = (double*)malloc((size_t)(max_k + 1) * sizeof(double));
    if (!pk) return NULL;

    for (int k = 0; k < k_min; k++) pk[k] = 0.0;

    double sum = 0.0;
    for (int k = k_min; k <= max_k; k++) {
        pk[k] = pow((double)k, -gamma);
        sum += pk[k];
    }

    /* Normalize */
    if (sum > 0.0) {
        for (int k = k_min; k <= max_k; k++) {
            pk[k] /= sum;
        }
    }
    return pk;
}

double* degree_dist_exponential(int max_k, double kappa) {
    if (max_k < 0 || kappa <= 0.0) return NULL;
    double *pk = (double*)malloc((size_t)(max_k + 1) * sizeof(double));
    if (!pk) return NULL;

    double sum = 0.0;
    for (int k = 0; k <= max_k; k++) {
        pk[k] = exp(-(double)k / kappa);
        sum += pk[k];
    }
    if (sum > 0.0) {
        for (int k = 0; k <= max_k; k++) {
            pk[k] /= sum;
        }
    }
    return pk;
}

/* =========================================================================
 * Network destruction
 * ========================================================================= */

void network_destroy(network_graph_t *net) {
    if (!net) return;
    if (net->adj) {
        for (int i = 0; i < net->n_nodes; i++) {
            free(net->adj[i].edges);
        }
        free(net->adj);
    }
    free(net->degree);
    free(net->betweenness);
    free(net);
}
