/**
 * @file percolation_sim.c
 * @brief Core percolation simulation algorithms implementation
 *
 * Implements site and bond percolation simulations, the Hoshen-Kopelman
 * cluster labeling algorithm, the Newman-Ziff incremental algorithm,
 * union-find data structure, and Monte Carlo ensemble averaging.
 *
 * Key algorithms:
 * 1. Hoshen-Kopelman (1976): Classic cluster labeling via union-find
 * 2. Newman-Ziff (2000, 2001): Fast incremental percolation
 * 3. BFS-based cluster identification for verification
 *
 * References:
 * - Hoshen & Kopelman (1976) "Percolation and cluster distribution"
 * - Newman & Ziff (2000) "Efficient Monte Carlo Algorithm for Percolation"
 * - Sedgewick & Wayne (2011) "Algorithms" (Union-Find chapter)
 *
 * Level: L5 (Algorithms/Methods)
 */

#include "percolation_algorithms.h"
#include "phase_transition.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* =========================================================================
 * LCG random number generator (consistent across all source files)
 * ========================================================================= */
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

static void shuffle_int_array(int *arr, int n) {
    for (int i = n - 1; i > 0; i--) {
        int j = (int)(lcg_uniform() * (i + 1));
        if (j > i) j = i;
        int tmp = arr[i]; arr[i] = arr[j]; arr[j] = tmp;
    }
}

/* =========================================================================
 * Union-Find (Disjoint Set Union) implementation
 * ========================================================================= */

void union_find_init(union_find_t *uf, int n) {
    uf->n = n;
    uf->n_sets = n;
    uf->parent = (int*)malloc((size_t)n * sizeof(int));
    uf->size = (int*)malloc((size_t)n * sizeof(int));
    if (uf->parent && uf->size) {
        for (int i = 0; i < n; i++) {
            uf->parent[i] = i;
            uf->size[i] = 1;
        }
    }
}

int union_find_find(union_find_t *uf, int x) {
    if (!uf->parent || x < 0 || x >= uf->n) return -1;
    /* Path compression: make all nodes on path point directly to root */
    int root = x;
    while (root != uf->parent[root]) {
        root = uf->parent[root];
    }
    while (x != root) {
        int next = uf->parent[x];
        uf->parent[x] = root;
        x = next;
    }
    return root;
}

int union_find_union(union_find_t *uf, int x, int y) {
    int rx = union_find_find(uf, x);
    int ry = union_find_find(uf, y);
    if (rx < 0 || ry < 0) return -1;
    if (rx == ry) return rx;

    /* Union by size: attach smaller tree under larger tree */
    if (uf->size[rx] < uf->size[ry]) {
        int tmp = rx; rx = ry; ry = tmp;
    }
    uf->parent[ry] = rx;
    uf->size[rx] += uf->size[ry];
    uf->n_sets--;
    return rx;
}

int union_find_component_size(union_find_t *uf, int x) {
    int rx = union_find_find(uf, x);
    if (rx < 0) return 0;
    return uf->size[rx];
}

void union_find_destroy(union_find_t *uf) {
    free(uf->parent);
    free(uf->size);
    uf->parent = NULL;
    uf->size = NULL;
}

/* =========================================================================
 * Percolation configuration lifecycle
 * ========================================================================= */

void percolation_config_init(percolation_config_t *config,
                              const network_graph_t *net,
                              percolation_type_t type,
                              double p)
{
    if (!config || !net) return;
    memset(config, 0, sizeof(*config));
    config->type = type;
    config->n_nodes = net->n_nodes;
    config->n_edges = net->n_edges;
    config->probability = p;
    config->phase = PHASE_UNKNOWN;

    config->node_states = (node_state_t*)malloc((size_t)net->n_nodes * sizeof(node_state_t));
    config->edge_states = (edge_state_t*)malloc((size_t)net->n_edges * sizeof(edge_state_t));
    config->cluster_id = (int*)malloc((size_t)net->n_nodes * sizeof(int));

    if (config->node_states) {
        for (int i = 0; i < net->n_nodes; i++) {
            config->node_states[i] = NODE_VACANT;
        }
    }
    if (config->edge_states) {
        for (int i = 0; i < net->n_edges; i++) {
            config->edge_states[i] = EDGE_ABSENT;
        }
    }
    if (config->cluster_id) {
        for (int i = 0; i < net->n_nodes; i++) {
            config->cluster_id[i] = -1;
        }
    }
}

void percolation_config_destroy(percolation_config_t *config) {
    if (!config) return;
    free(config->node_states);
    free(config->edge_states);
    free(config->cluster_id);
    free(config->stats.cluster_size_dist);
    config->node_states = NULL;
    config->edge_states = NULL;
    config->cluster_id = NULL;
    config->stats.cluster_size_dist = NULL;
}

/* =========================================================================
 * Site and Bond Percolation Simulation
 * ========================================================================= */

void percolation_simulate_site(
    const network_graph_t *net,
    double p,
    percolation_config_t *config,
    unsigned int seed)
{
    if (!net || !config || p < 0.0 || p > 1.0) return;
    lcg_seed(seed);

    percolation_config_init(config, net, PERC_SITE, p);

    /* Occupy each node independently with probability p */
    for (int i = 0; i < net->n_nodes; i++) {
        config->node_states[i] = (lcg_uniform() < p) ? NODE_OCCUPIED : NODE_VACANT;
    }

    /* Build flat edge list of edges connecting occupied nodes */
    int max_edges = net->n_edges;
    int *occ_edges = (int*)malloc((size_t)(2 * max_edges) * sizeof(int));
    if (!occ_edges) return;

    int n_occ_edges = 0;
    for (int u = 0; u < net->n_nodes; u++) {
        if (config->node_states[u] != NODE_OCCUPIED) continue;
        adjacency_t *adj = &net->adj[u];
        for (int e = 0; e < adj->degree; e++) {
            int v = adj->edges[e].target;
            if (v > u && config->node_states[v] == NODE_OCCUPIED) {
                occ_edges[2 * n_occ_edges] = u;
                occ_edges[2 * n_occ_edges + 1] = v;
                n_occ_edges++;
            }
        }
    }

    /* Cluster using union-find */
    percolation_cluster_unionfind(config, occ_edges, n_occ_edges);
    free(occ_edges);

    /* Compute statistics */
    percolation_compute_statistics(config);
    config->phase = phase_classify(config);
}

void percolation_simulate_bond(
    const network_graph_t *net,
    double p,
    percolation_config_t *config,
    unsigned int seed)
{
    if (!net || !config || p < 0.0 || p > 1.0) return;
    lcg_seed(seed);

    percolation_config_init(config, net, PERC_BOND, p);

    /* Mark each edge present with probability p */
    for (int i = 0; i < net->n_edges; i++) {
        config->edge_states[i] = (lcg_uniform() < p) ? EDGE_PRESENT : EDGE_ABSENT;
    }

    /* In bond percolation, all nodes are occupied */
    for (int i = 0; i < net->n_nodes; i++) {
        config->node_states[i] = NODE_OCCUPIED;
    }

    /* Build edge list of present edges only */
    int *present_edges = (int*)malloc((size_t)(2 * net->n_edges) * sizeof(int));
    if (!present_edges) return;

    int n_present = 0;
    int edge_counter = 0;
    for (int u = 0; u < net->n_nodes; u++) {
        adjacency_t *adj = &net->adj[u];
        for (int e = 0; e < adj->degree; e++) {
            int v = adj->edges[e].target;
            if (v > u) {
                if (edge_counter < net->n_edges &&
                    config->edge_states[edge_counter] == EDGE_PRESENT) {
                    present_edges[2 * n_present] = u;
                    present_edges[2 * n_present + 1] = v;
                    n_present++;
                }
                edge_counter++;
            }
        }
    }

    percolation_cluster_unionfind(config, present_edges, n_present);
    free(present_edges);

    percolation_compute_statistics(config);
    config->phase = phase_classify(config);
}

/* =========================================================================
 * Cluster labeling algorithms
 * ========================================================================= */

void percolation_cluster_unionfind(
    percolation_config_t *config,
    const int *edges,
    int n_edges)
{
    if (!config || !edges || n_edges <= 0) return;

    union_find_t uf;
    union_find_init(&uf, config->n_nodes);

    /* Merge components for each edge connecting two occupied nodes */
    for (int i = 0; i < n_edges; i++) {
        int u = edges[2 * i];
        int v = edges[2 * i + 1];
        if (config->node_states[u] == NODE_OCCUPIED &&
            config->node_states[v] == NODE_OCCUPIED) {
            union_find_union(&uf, u, v);
        }
    }

    /* Assign cluster IDs: unoccupied nodes get -1 */
    int next_cluster = 0;
    int *root_to_cluster = (int*)malloc((size_t)config->n_nodes * sizeof(int));
    if (!root_to_cluster) { union_find_destroy(&uf); return; }
    for (int i = 0; i < config->n_nodes; i++) root_to_cluster[i] = -1;

    for (int i = 0; i < config->n_nodes; i++) {
        if (config->node_states[i] != NODE_OCCUPIED) {
            config->cluster_id[i] = -1;
            continue;
        }
        int root = union_find_find(&uf, i);
        if (root_to_cluster[root] < 0) {
            root_to_cluster[root] = next_cluster++;
        }
        config->cluster_id[i] = root_to_cluster[root];
    }
    free(root_to_cluster);
    union_find_destroy(&uf);
}

void percolation_cluster_bfs(
    percolation_config_t *config,
    const int *edges,
    int n_edges)
{
    if (!config || !edges || n_edges <= 0) return;

    /* Build adjacency for occupied subgraph */
    /* First pass: count degrees in occupied subgraph */
    int *occ_degree = (int*)calloc((size_t)config->n_nodes, sizeof(int));
    int **occ_neighbors = (int**)malloc((size_t)config->n_nodes * sizeof(int*));
    int *occ_capacity = (int*)calloc((size_t)config->n_nodes, sizeof(int));
    if (!occ_degree || !occ_neighbors || !occ_capacity) {
        free(occ_degree); free(occ_neighbors); free(occ_capacity);
        return;
    }

    for (int i = 0; i < n_edges; i++) {
        int u = edges[2 * i], v = edges[2 * i + 1];
        if (config->node_states[u] == NODE_OCCUPIED &&
            config->node_states[v] == NODE_OCCUPIED) {
            occ_degree[u]++;
            occ_degree[v]++;
        }
    }

    for (int i = 0; i < config->n_nodes; i++) {
        if (occ_degree[i] > 0) {
            occ_neighbors[i] = (int*)malloc((size_t)occ_degree[i] * sizeof(int));
            occ_capacity[i] = occ_degree[i];
        } else {
            occ_neighbors[i] = NULL;
            occ_capacity[i] = 0;
        }
        occ_degree[i] = 0; /* reset to use as write pointer */
    }

    /* Second pass: populate neighbors */
    for (int i = 0; i < n_edges; i++) {
        int u = edges[2 * i], v = edges[2 * i + 1];
        if (config->node_states[u] == NODE_OCCUPIED &&
            config->node_states[v] == NODE_OCCUPIED) {
            occ_neighbors[u][occ_degree[u]++] = v;
            occ_neighbors[v][occ_degree[v]++] = u;
        }
    }

    /* BFS from each unvisited occupied node */
    for (int i = 0; i < config->n_nodes; i++) config->cluster_id[i] = -1;

    int *queue = (int*)malloc((size_t)config->n_nodes * sizeof(int));
    if (!queue) goto cleanup;

    int cluster_label = 0;
    for (int start = 0; start < config->n_nodes; start++) {
        if (config->node_states[start] != NODE_OCCUPIED) continue;
        if (config->cluster_id[start] >= 0) continue;

        int qhead = 0, qtail = 0;
        queue[qtail++] = start;
        config->cluster_id[start] = cluster_label;

        while (qhead < qtail) {
            int u = queue[qhead++];
            for (int j = 0; j < occ_degree[u]; j++) {
                int v = occ_neighbors[u][j];
                if (config->cluster_id[v] < 0) {
                    config->cluster_id[v] = cluster_label;
                    queue[qtail++] = v;
                }
            }
        }
        cluster_label++;
    }
    free(queue);

cleanup:
    for (int i = 0; i < config->n_nodes; i++) free(occ_neighbors[i]);
    free(occ_neighbors);
    free(occ_degree);
    free(occ_capacity);
}

/* =========================================================================
 * Cluster statistics computation
 * ========================================================================= */

void percolation_compute_statistics(percolation_config_t *config) {
    if (!config) return;
    cluster_statistics_t *stats = &config->stats;

    /* Find number of clusters and their sizes */
    int max_cluster_id = -1;
    for (int i = 0; i < config->n_nodes; i++) {
        if (config->cluster_id[i] > max_cluster_id) {
            max_cluster_id = config->cluster_id[i];
        }
    }

    int n_clusters = max_cluster_id + 1;
    stats->num_clusters = n_clusters;

    if (n_clusters <= 0) {
        stats->largest_size = 0;
        stats->second_largest = 0;
        stats->mean_cluster_size = 0.0;
        stats->susceptibility = 0.0;
        stats->giant_fraction = 0.0;
        stats->order_parameter = 0.0;
        return;
    }

    int *cluster_sizes = (int*)calloc((size_t)n_clusters, sizeof(int));
    if (!cluster_sizes) return;

    int total_occupied = 0;
    for (int i = 0; i < config->n_nodes; i++) {
        int cid = config->cluster_id[i];
        if (cid >= 0 && cid < n_clusters) {
            cluster_sizes[cid]++;
            total_occupied++;
        }
    }

    /* Find largest and second largest */
    int largest = 0, second = 0;
    for (int c = 0; c < n_clusters; c++) {
        if (cluster_sizes[c] > largest) {
            second = largest;
            largest = cluster_sizes[c];
        } else if (cluster_sizes[c] > second) {
            second = cluster_sizes[c];
        }
    }
    stats->largest_size = largest;
    stats->second_largest = second;

    /* Giant component fraction */
    stats->giant_fraction = (config->n_nodes > 0)
        ? (double)largest / (double)config->n_nodes : 0.0;
    stats->order_parameter = stats->giant_fraction;

    /* Mean cluster size and susceptibility (excluding giant component) */
    double mean_sum = 0.0;
    double chi_sum = 0.0;
    int non_giant_total = 0;
    for (int c = 0; c < n_clusters; c++) {
        int s = cluster_sizes[c];
        if (s == largest && n_clusters > 1) continue; /* exclude giant */
        mean_sum += (double)s;
        chi_sum += (double)(s * s);
        non_giant_total += s;
    }

    stats->mean_cluster_size = (non_giant_total > 0)
        ? mean_sum / (double)(n_clusters > 1 ? n_clusters - 1 : 1) : 0.0;
    stats->susceptibility = (total_occupied > 0)
        ? chi_sum / (double)total_occupied : 0.0;

    /* Build cluster size histogram */
    if (largest > 0) {
        stats->dist_length = largest + 1;
        stats->cluster_size_dist = (int*)calloc((size_t)stats->dist_length, sizeof(int));
        if (stats->cluster_size_dist) {
            for (int c = 0; c < n_clusters; c++) {
                int s = cluster_sizes[c];
                if (s < stats->dist_length) {
                    stats->cluster_size_dist[s]++;
                }
            }
        }
    }
    free(cluster_sizes);
}

/* =========================================================================
 * Newman-Ziff fast percolation algorithm
 * ========================================================================= */

void percolation_newman_ziff_curve(
    const network_graph_t *net,
    int n_points,
    double *p_values,
    double *S_values,
    unsigned int seed)
{
    if (!net || !p_values || !S_values || n_points <= 0) return;
    lcg_seed(seed);

    int N = net->n_nodes;

    /* Create random permutation of nodes */
    int *order = (int*)malloc((size_t)N * sizeof(int));
    if (!order) return;
    for (int i = 0; i < N; i++) order[i] = i;
    shuffle_int_array(order, N);

    /* Build edge presence lookup for all edges */
    /* Map: (u,v) -> edge_id using a hash for fast lookup */
    int *first_edge = (int*)malloc((size_t)N * sizeof(int));
    int *edge_u = NULL, *edge_v = NULL;
    if (net->n_edges > 0) {
        edge_u = (int*)malloc((size_t)net->n_edges * sizeof(int));
        edge_v = (int*)malloc((size_t)net->n_edges * sizeof(int));
    }
    if (!first_edge) { free(order); free(edge_u); free(edge_v); return; }

    int edge_idx = 0;
    for (int u = 0; u < N; u++) {
        first_edge[u] = edge_idx;
        adjacency_t *adj = &net->adj[u];
        for (int e = 0; e < adj->degree; e++) {
            int v = adj->edges[e].target;
            if (v > u && edge_idx < net->n_edges) {
                edge_u[edge_idx] = u;
                edge_v[edge_idx] = v;
                edge_idx++;
            }
        }
    }

    /* Newman-Ziff: add nodes one by one in random order */
    union_find_t uf;
    union_find_init(&uf, N);
    bool *active = (bool*)calloc((size_t)N, sizeof(bool));
    if (!active) { union_find_destroy(&uf); free(order); free(first_edge);
                   free(edge_u); free(edge_v); return; }

    int largest_comp = 0;
    int n_active = 0;

    /* Sample at evenly spaced points */
    for (int pt = 0; pt < n_points; pt++) {
        double p_target = (double)(pt + 1) / (double)n_points;
        int target_active = (int)(p_target * N);
        if (target_active < 1) target_active = 1;
        if (target_active > N) target_active = N;

        /* Add nodes until we reach the target */
        while (n_active < target_active) {
            int node = order[n_active];
            active[node] = true;

            /* Connect to active neighbors */
            adjacency_t *adj = &net->adj[node];
            for (int e = 0; e < adj->degree; e++) {
                int neighbor = adj->edges[e].target;
                if (active[neighbor]) {
                    union_find_union(&uf, node, neighbor);
                }
            }

            n_active++;
            /* Update largest component */
            int root = union_find_find(&uf, node);
            int comp_size = uf.size[root];
            if (comp_size > largest_comp) largest_comp = comp_size;
        }

        p_values[pt] = p_target;
        S_values[pt] = (double)largest_comp / (double)N;
    }

    free(active);
    free(order);
    free(first_edge);
    free(edge_u);
    free(edge_v);
    union_find_destroy(&uf);
}

/* =========================================================================
 * Monte Carlo ensemble averaging
 * ========================================================================= */

void percolation_monte_carlo(
    const network_graph_t *net,
    double p,
    int n_trials,
    double *mean_S,
    double *std_S,
    double *mean_chi,
    unsigned int seed)
{
    if (!net || !mean_S || !std_S || !mean_chi || n_trials <= 0) return;

    double sum_S = 0.0, sum_S2 = 0.0, sum_chi = 0.0;

    for (int t = 0; t < n_trials; t++) {
        percolation_config_t config;
        memset(&config, 0, sizeof(config));

        percolation_simulate_site(net, p, &config,
                                   seed + (unsigned int)t * 31337);

        double S = config.stats.giant_fraction;
        double chi = config.stats.susceptibility;

        sum_S += S;
        sum_S2 += S * S;
        sum_chi += chi;

        percolation_config_destroy(&config);
    }

    double inv_n = 1.0 / (double)n_trials;
    *mean_S = sum_S * inv_n;
    double var_S = (sum_S2 * inv_n) - (*mean_S) * (*mean_S);
    *std_S = (var_S > 0.0) ? sqrt(var_S) : 0.0;
    *mean_chi = sum_chi * inv_n;
}
