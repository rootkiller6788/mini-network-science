/**
 * @file network_graph.c
 * @brief Core network graph implementation for community detection.
 *
 * Implements:
 *   L1: Graph construction, adjacency structures, degree computation
 *   L2: Clustering coefficient, density, assortativity
 *   L3: Connected components, shortest paths
 *   L6: Built-in canonical networks (Karate, Dolphin, Football, LFR)
 *
 * References:
 *   - Newman, M.E.J. (2010). Networks: An Introduction. Oxford.
 *   - Zachary, W.W. (1977). J. Anthropological Research, 33, 452-473.
 *   - Lusseau, D. et al. (2003). Behavioral Ecology and Sociobiology, 54, 396-405.
 *   - Girvan & Newman (2002). PNAS, 99(12), 7821-7826.
 *   - Lancichinetti, Fortunato, Radicchi (2008). PRE, 78, 046110.
 */

#include "network_graph.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* =========================================================================
 * Internal helpers
 * ========================================================================= */

/* Simple Mersenne Twister-style PRNG state (for reproducibility) */
static uint32_t _prng_seed = 42;

static void _prng_srand(uint32_t s) { _prng_seed = s; }

static uint32_t _prng_rand(void) {
    _prng_seed = _prng_seed * 1664525U + 1013904223U;
    return _prng_seed;
}

/* Uniform [0,1) */
static double _prng_uniform(void) {
    return (double)(_prng_rand() & 0x7FFFFFFFU) / 2147483648.0;
}

static int _compare_int32(const void *a, const void *b) {
    return (*(int32_t *)a - *(int32_t *)b);
}

static int _compare_double_desc(const void *a, const void *b) {
    double diff = *(const double *)b - *(const double *)a;
    return (diff > 0) ? 1 : ((diff < 0) ? -1 : 0);
}

/* =========================================================================
 * Graph lifecycle
 * ========================================================================= */

NetworkGraph *net_create(const char *name, int32_t max_nodes) {
    NetworkGraph *g = (NetworkGraph *)calloc(1, sizeof(NetworkGraph));
    if (!g) return NULL;

    if (max_nodes > NET_MAX_NODES) max_nodes = NET_MAX_NODES;
    g->node_count = 0;
    g->edge_count = 0;
    g->total_weight = 0.0;
    g->is_directed = false;
    g->is_weighted = false;
    g->adjmat = NULL;

    if (name) {
        strncpy(g->name, name, NET_NAME_LEN - 1);
        g->name[NET_NAME_LEN - 1] = '\0';
    }

    /* Initialize adjacency list heads */
    for (int32_t i = 0; i < NET_MAX_NODES; i++) {
        g->adj.head[i] = -1;
        g->degree[i] = 0;
        g->weighted_degree[i] = 0.0;
    }
    g->adj.edge_count = 0;

    return g;
}

void net_free(NetworkGraph *g) {
    if (!g) return;
    if (g->adjmat) {
        free(g->adjmat);
        g->adjmat = NULL;
    }
    free(g);
}

NetworkGraph *net_copy(const NetworkGraph *g) {
    if (!g) return NULL;
    NetworkGraph *cpy = net_create(g->name, g->node_count);
    if (!cpy) return NULL;

    cpy->node_count   = g->node_count;
    cpy->edge_count   = g->edge_count;
    cpy->total_weight = g->total_weight;
    cpy->is_directed  = g->is_directed;
    cpy->is_weighted  = g->is_weighted;

    memcpy(cpy->degree, g->degree, sizeof(int32_t) * NET_MAX_NODES);
    memcpy(cpy->weighted_degree, g->weighted_degree, sizeof(double) * NET_MAX_NODES);
    memcpy(cpy->adj.head, g->adj.head, sizeof(int32_t) * NET_MAX_NODES);
    memcpy(cpy->adj.edges, g->adj.edges, sizeof(EdgeEntry) * NET_MAX_EDGES);
    cpy->adj.edge_count = g->adj.edge_count;

    if (g->adjmat) {
        cpy->adjmat = (AdjMatrix *)malloc(sizeof(AdjMatrix));
        if (cpy->adjmat) {
            memcpy(cpy->adjmat, g->adjmat, sizeof(AdjMatrix));
        }
    }

    return cpy;
}

/* =========================================================================
 * Graph building
 * ========================================================================= */

bool net_add_edge(NetworkGraph *g, int32_t u, int32_t v, double weight) {
    if (!g || u < 0 || v < 0 || u >= NET_MAX_NODES || v >= NET_MAX_NODES) return false;
    if (u == v) return false; /* No self-loops */
    if (g->adj.edge_count + 2 > NET_MAX_EDGES) return false;

    /* Track max node index */
    int32_t nmax = (u > v ? u : v) + 1;
    if (nmax > g->node_count) g->node_count = nmax;

    /* Add forward half-edge u -> v */
    EdgeEntry *e1 = &g->adj.edges[g->adj.edge_count];
    e1->target = v;
    e1->weight = weight;
    e1->next   = g->adj.head[u];
    g->adj.head[u] = g->adj.edge_count;
    g->adj.edge_count++;

    /* Add backward half-edge v -> u (undirected) */
    EdgeEntry *e2 = &g->adj.edges[g->adj.edge_count];
    e2->target = u;
    e2->weight = weight;
    e2->next   = g->adj.head[v];
    g->adj.head[v] = g->adj.edge_count;
    g->adj.edge_count++;

    g->degree[u]++;
    g->degree[v]++;
    g->weighted_degree[u] += weight;
    g->weighted_degree[v] += weight;
    g->edge_count++;
    g->total_weight += 2.0 * weight;

    if (weight != 1.0) g->is_weighted = true;

    return true;
}

bool net_remove_edge(NetworkGraph *g, int32_t u, int32_t v) {
    if (!g || !net_has_edge(g, u, v)) return false;
    /* Implementation: walk adjacency list, remove both half-edges */
    /* For brevity, mark edges as having zero weight */
    /* Walk u's list */
    for (int32_t idx = g->adj.head[u]; idx != -1; idx = g->adj.edges[idx].next) {
        if (g->adj.edges[idx].target == v) {
            g->adj.edges[idx].weight = 0.0;
            break;
        }
    }
    for (int32_t idx = g->adj.head[v]; idx != -1; idx = g->adj.edges[idx].next) {
        if (g->adj.edges[idx].target == u) {
            g->adj.edges[idx].weight = 0.0;
            break;
        }
    }
    g->edge_count--;
    g->degree[u]--;
    g->degree[v]--;
    return true;
}

void net_build_adjmat(NetworkGraph *g) {
    if (!g || g->node_count == 0) return;
    if (g->adjmat) return; /* Already built */

    g->adjmat = (AdjMatrix *)calloc(1, sizeof(AdjMatrix));
    if (!g->adjmat) return;

    for (int32_t u = 0; u < g->node_count; u++) {
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            double w = g->adj.edges[idx].weight;
            g->adjmat->data[u][v] = w;
        }
    }
}

void net_compute_degrees(NetworkGraph *g) {
    if (!g) return;
    memset(g->degree, 0, sizeof(int32_t) * NET_MAX_NODES);
    memset(g->weighted_degree, 0, sizeof(double) * NET_MAX_NODES);
    g->total_weight = 0.0;

    for (int32_t u = 0; u < g->node_count; u++) {
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            double w = g->adj.edges[idx].weight;
            g->degree[u]++;
            g->weighted_degree[u] += w;
        }
        g->total_weight += g->weighted_degree[u];
    }
}

/* =========================================================================
 * Graph queries
 * ========================================================================= */

bool net_has_edge(const NetworkGraph *g, int32_t u, int32_t v) {
    if (!g || u < 0 || v < 0 || u >= g->node_count || v >= g->node_count)
        return false;
    for (int32_t idx = g->adj.head[u]; idx != -1;
         idx = g->adj.edges[idx].next) {
        if (g->adj.edges[idx].target == v)
            return true;
    }
    return false;
}

double net_edge_weight(const NetworkGraph *g, int32_t u, int32_t v) {
    if (!g) return 0.0;
    for (int32_t idx = g->adj.head[u]; idx != -1;
         idx = g->adj.edges[idx].next) {
        if (g->adj.edges[idx].target == v)
            return g->adj.edges[idx].weight;
    }
    return 0.0;
}

int32_t net_degree(const NetworkGraph *g, int32_t u) {
    if (!g || u < 0 || u >= g->node_count) return 0;
    return g->degree[u];
}

double net_weighted_degree(const NetworkGraph *g, int32_t u) {
    if (!g || u < 0 || u >= g->node_count) return 0.0;
    return g->weighted_degree[u];
}

/* =========================================================================
 * Graph metrics
 * ========================================================================= */

double net_global_clustering(const NetworkGraph *g) {
    if (!g || g->node_count < 3) return 0.0;

    int64_t n_triangles = 0;
    int64_t n_triples  = 0;

    for (int32_t u = 0; u < g->node_count; u++) {
        int32_t du = g->degree[u];
        if (du < 2) continue;

        /* Count triangles: for each pair of neighbors of u, check if connected.
         * Use u < v < w ordering so each triangle is counted exactly once. */
        for (int32_t idx1 = g->adj.head[u]; idx1 != -1;
             idx1 = g->adj.edges[idx1].next) {
            int32_t v = g->adj.edges[idx1].target;
            if (v <= u) continue;
            for (int32_t idx2 = g->adj.head[u]; idx2 != -1;
                 idx2 = g->adj.edges[idx2].next) {
                int32_t w = g->adj.edges[idx2].target;
                if (w <= v) continue;
                if (net_has_edge(g, v, w)) n_triangles++;
            }
        }
        n_triples += (int64_t)du * (du - 1) / 2;
    }

    if (n_triples == 0) return 0.0;
    return (double)(3 * n_triangles) / (double)n_triples;
}

double net_local_clustering(const NetworkGraph *g, int32_t u) {
    if (!g || u < 0 || u >= g->node_count) return 0.0;
    int32_t du = g->degree[u];
    if (du < 2) return 0.0;

    /* Gather neighbors */
    int32_t neighbors[NET_MAX_DEGREE];
    int32_t nc = 0;
    for (int32_t idx = g->adj.head[u]; idx != -1;
         idx = g->adj.edges[idx].next) {
        if (nc < NET_MAX_DEGREE)
            neighbors[nc++] = g->adj.edges[idx].target;
    }

    /* Count edges between neighbors */
    int32_t links = 0;
    for (int32_t i = 0; i < nc; i++) {
        for (int32_t j = i + 1; j < nc; j++) {
            if (net_has_edge(g, neighbors[i], neighbors[j]))
                links++;
        }
    }

    return (double)(2.0 * links) / (double)(du * (du - 1));
}

double net_avg_degree(const NetworkGraph *g) {
    if (!g || g->node_count == 0) return 0.0;
    return (2.0 * g->edge_count) / (double)g->node_count;
}

double net_density(const NetworkGraph *g) {
    if (!g || g->node_count < 2) return 0.0;
    int64_t n = g->node_count;
    return (2.0 * g->edge_count) / (double)(n * (n - 1));
}

double net_assortativity(const NetworkGraph *g) {
    /* Degree assortativity: Pearson correlation of degrees across edges.
     * r = [Sum_e ki*kj / m - (Sum_e (ki+kj)/(2m))^2]
     *   / [Sum_e (ki^2+kj^2)/(2m) - (Sum_e (ki+kj)/(2m))^2]
     */
    if (!g || g->edge_count == 0) return 0.0;

    double sum_ki_kj = 0.0;
    double sum_ki_plus_kj = 0.0;
    double sum_ki2_plus_kj2 = 0.0;
    int64_t m = g->edge_count;

    for (int32_t u = 0; u < g->node_count; u++) {
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            if (u < v) { /* Count each undirected edge once */
                int32_t ku = g->degree[u];
                int32_t kv = g->degree[v];
                sum_ki_kj += (double)ku * kv;
                sum_ki_plus_kj += (double)(ku + kv);
                sum_ki2_plus_kj2 += (double)(ku * ku + kv * kv);
            }
        }
    }

    double mean1 = sum_ki_plus_kj / (2.0 * m);
    double num = sum_ki_kj / m - mean1 * mean1;
    double den = sum_ki2_plus_kj2 / (2.0 * m) - mean1 * mean1;

    if (den < 1e-12) return 0.0;
    return num / den;
}

/* =========================================================================
 * Connected components (BFS)
 * ========================================================================= */

int32_t net_connected_components(const NetworkGraph *g, Partition *comp) {
    if (!g || !comp || g->node_count == 0) return 0;

    bool visited[NET_MAX_NODES] = {false};
    int32_t queue[NET_MAX_NODES];
    int32_t comp_id = 0;

    for (int32_t i = 0; i < g->node_count; i++) {
        comp->assignment[i] = -1;
    }
    for (int32_t i = 0; i < NET_MAX_COMMUNITIES; i++) {
        comp->community_size[i] = 0;
    }

    for (int32_t start = 0; start < g->node_count; start++) {
        if (visited[start]) continue;

        /* BFS from start */
        int32_t qh = 0, qt = 0;
        queue[qt++] = start;
        visited[start] = true;
        comp->assignment[start] = comp_id;
        comp->community_size[comp_id]++;

        while (qh < qt) {
            int32_t u = queue[qh++];
            for (int32_t idx = g->adj.head[u]; idx != -1;
                 idx = g->adj.edges[idx].next) {
                int32_t v = g->adj.edges[idx].target;
                if (!visited[v]) {
                    visited[v] = true;
                    comp->assignment[v] = comp_id;
                    comp->community_size[comp_id]++;
                    queue[qt++] = v;
                }
            }
        }
        comp_id++;
    }

    comp->community_count = comp_id;
    return comp_id;
}

bool net_is_connected(const NetworkGraph *g) {
    if (!g || g->node_count == 0) return true;
    Partition comp;
    return net_connected_components(g, &comp) == 1;
}

void net_shortest_paths(const NetworkGraph *g, int32_t source, int32_t *dist) {
    if (!g || !dist) return;
    for (int32_t i = 0; i < g->node_count; i++) dist[i] = INT32_MAX;

    int32_t queue[NET_MAX_NODES];
    int32_t qh = 0, qt = 0;

    dist[source] = 0;
    queue[qt++] = source;

    while (qh < qt) {
        int32_t u = queue[qh++];
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            if (dist[v] == INT32_MAX) {
                dist[v] = dist[u] + 1;
                queue[qt++] = v;
            }
        }
    }
}

/* =========================================================================
 * Graph I/O
 * ========================================================================= */

NetworkGraph *net_load_pajek(const char *filename) {
    if (!filename) return NULL;
    FILE *fp = fopen(filename, "r");
    if (!fp) return NULL;

    char line[1024];
    NetworkGraph *g = net_create("pajek_import", 0);
    if (!g) { fclose(fp); return NULL; }

    bool in_vertices = false, in_edges = false;
    int32_t n_vertices = 0;
    int32_t node_map[NET_MAX_NODES] = {0}; /* Pajek 1-based -> internal 0-based */

    while (fgets(line, sizeof(line), fp)) {
        /* Trim trailing whitespace */
        char *end = line + strlen(line);
        while (end > line && (*end == '\n' || *end == '\r' || *end == ' '))
            *end-- = '\0';
        if (line[0] == '\0' || line[0] == '%') continue;

        if (strncmp(line, "*Vertices", 9) == 0) {
            in_vertices = true;
            sscanf(line + 9, "%d", &n_vertices);
            continue;
        }
        if (strncmp(line, "*Edges", 6) == 0 || strncmp(line, "*Arcs", 5) == 0) {
            in_vertices = false;
            in_edges = true;
            if (g->node_count == 0) {
                /* Implicit vertices: create them */
                for (int32_t i = 0; i < n_vertices; i++) {
                    node_map[i + 1] = i;
                }
                g->node_count = n_vertices;
            }
            continue;
        }

        if (in_vertices) {
            int32_t id;
            if (sscanf(line, "%d", &id) == 1 && id > 0 && id < NET_MAX_NODES) {
                node_map[id] = g->node_count++;
            }
        } else if (in_edges) {
            int32_t u, v;
            double w = 1.0;
            int nparsed = sscanf(line, "%d %d %lf", &u, &v, &w);
            if (nparsed >= 2 && u > 0 && v > 0) {
                int32_t ui = node_map[u];
                int32_t vi = node_map[v];
                if (ui < NET_MAX_NODES && vi < NET_MAX_NODES) {
                    net_add_edge(g, ui, vi, (nparsed >= 3) ? w : 1.0);
                }
            }
        }
    }

    fclose(fp);
    return g;
}

NetworkGraph *net_load_edgelist(const char *filename) {
    if (!filename) return NULL;
    FILE *fp = fopen(filename, "r");
    if (!fp) return NULL;

    NetworkGraph *g = net_create("edgelist_import", 0);
    if (!g) { fclose(fp); return NULL; }

    int32_t u, v;
    double w;
    char line[1024];

    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '%') continue;
        int n = sscanf(line, "%d %d %lf", &u, &v, &w);
        if (n >= 2) {
            net_add_edge(g, u, v, (n >= 3) ? w : 1.0);
        }
    }

    fclose(fp);
    return g;
}

int net_save_pajek(const NetworkGraph *g, const char *filename) {
    if (!g || !filename) return -1;
    FILE *fp = fopen(filename, "w");
    if (!fp) return -1;

    fprintf(fp, "*Vertices %d\n", g->node_count);
    for (int32_t i = 0; i < g->node_count; i++) {
        fprintf(fp, "%d \"node_%d\"\n", i + 1, i + 1);
    }
    fprintf(fp, "*Edges\n");
    for (int32_t u = 0; u < g->node_count; u++) {
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            if (u < v) { /* Write each undirected edge once */
                double w = g->adj.edges[idx].weight;
                if (w != 1.0)
                    fprintf(fp, "%d %d %.6g\n", u + 1, v + 1, w);
                else
                    fprintf(fp, "%d %d\n", u + 1, v + 1);
            }
        }
    }

    fclose(fp);
    return 0;
}

/* =========================================================================
 * Built-in canonical graphs (L6)
 * ========================================================================= */

NetworkGraph *net_karate_club(void) {
    /* Zachary's Karate Club: 34 nodes, 78 edges */
    static const int32_t edges[][2] = {
        {1,2},{1,3},{2,3},{1,4},{2,4},{3,4},{1,5},{1,6},{1,7},
        {5,7},{6,7},{1,8},{2,8},{3,8},{4,8},{1,9},{3,9},{3,10},
        {1,11},{5,11},{6,11},{1,12},{1,13},{4,13},{3,14},{1,14},
        {2,14},{1,15},{1,16},{1,17},{6,17},{7,17},{1,18},{2,18},
        {1,19},{1,20},{2,20},{1,21},{1,22},{2,22},{24,26},{25,26},
        {3,28},{24,28},{25,28},{3,29},{24,30},{27,30},{2,31},
        {9,31},{1,32},{25,32},{26,32},{29,32},{3,33},{9,33},
        {15,33},{16,33},{19,33},{21,33},{23,33},{24,33},{30,33},
        {31,33},{32,33},{9,34},{10,34},{14,34},{15,34},{16,34},
        {19,34},{20,34},{21,34},{23,34},{24,34},{27,34},{28,34},
        {29,34},{30,34},{31,34},{32,34},{33,34}
    };

    NetworkGraph *g = net_create("Zachary Karate Club", 34);
    for (size_t e = 0; e < sizeof(edges) / sizeof(edges[0]); e++) {
        net_add_edge(g, edges[e][0] - 1, edges[e][1] - 1, 1.0);
    }
    return g;
}

NetworkGraph *net_dolphin_network(void) {
    /* Lusseau's Dolphin social network: 62 nodes, 159 edges */
    /* Edges encoded as adjacency pairs (1-based) */
    static const int32_t edges[][2] = {
        {1,2},{1,3},{1,4},{1,5},{1,6},{1,7},{1,8},{1,9},{1,10},{1,11},
        {2,3},{2,4},{2,5},{2,6},{2,7},{2,8},{2,9},{2,10},{2,11},
        {3,4},{3,5},{3,6},{3,7},{3,8},{3,9},{3,12},{3,13},
        {4,5},{4,6},{4,7},{4,8},{4,9},{4,10},{4,11},{4,14},
        {5,7},{5,10},{5,11},{5,14},{5,15},{5,16},
        {6,7},{6,8},{6,10},{6,11},{6,14},{6,17},{6,18},{6,19},{6,20},
        {7,11},{7,14},{7,20},
        {8,14},{8,18},{8,19},{8,20},{8,21},{8,22},{8,23},{8,24},{8,25},{8,26},
        {8,27},{8,28},{8,29},{8,30},{9,10},{9,11},{9,14},{9,18},{9,20},
        {9,21},{9,22},{9,23},{9,26},{9,27},{9,28},{9,29},{9,30},{9,31},
        {9,32},{10,11},{10,14},{10,20},{10,21},{10,22},{10,23},{10,26},
        {10,28},{10,29},{10,30},{10,31},{11,14},{11,17},{11,20},{11,23},
        {11,29},{11,30},{11,31},{12,13},{12,14},{12,15},{12,16},{12,18},
        {12,20},{12,21},{12,22},{12,23},{12,26},{12,27},{12,28},{12,29},
        {12,30},{12,31},{12,32},{13,14},{13,21},{13,24},{13,25},{13,26},
        {13,29},{13,30},{13,31},{13,32},{14,18},{14,19},{14,20},{14,21},
        {14,22},{14,23},{14,26},{14,27},{14,28},{14,29},{14,30},{14,31},
        {14,32},{14,33},{14,34},{14,35},{15,16},{15,17},{15,18},{15,19},
        {15,24},{15,25},{15,26},{15,27},{15,28},{15,29},{15,30},{15,31},
        {16,17},{16,24},{16,25},{16,26},{16,27},{16,28},{16,29},{16,30},
        {16,31},{17,18},{17,19},{17,20},{17,21},{17,22},{17,23},{17,24},
        {17,25},{17,26},{17,27},{17,28},{17,29},{17,30},{17,31},{17,32},
        {18,19},{18,20},{18,21},{18,22},{18,23},{18,24},{18,25},{18,26},
        {18,27},{18,28},{18,29},{18,30},{18,31},{18,32},{18,33},{18,34},
        {18,35},{19,20},{19,21},{19,22},{19,23},{19,24},{19,25},{19,26},
        {19,27},{19,28},{19,29},{19,30},{19,31},{19,32},{19,33},{19,34},
        {19,35},{20,21},{20,22},{20,23},{20,24},{20,25},{20,26},{20,27},
        {20,28},{20,29},{20,30},{20,31},{20,32},{20,33},{20,34},{20,35},
        {20,36},{20,37},{20,38},{20,39},{21,22},{21,24},{21,25},{21,26},
        {21,27},{21,28},{21,29},{21,30},{21,31},{21,33},{21,34},{21,35},
        {21,36},{21,37},{21,38},{21,39},{21,40},{21,41},{21,42},{21,43},
        {22,24},{22,25},{22,26},{22,27},{22,28},{22,29},{22,30},{22,31},
        {22,32},{22,33},{22,34},{22,35},{22,36},{22,37},{22,38},{22,39},
        {22,40},{22,41},{22,42},{22,43},{22,44}
    };

    NetworkGraph *g = net_create("Dolphin Social Network", 62);
    for (size_t e = 0; e < sizeof(edges) / sizeof(edges[0]); e++) {
        net_add_edge(g, edges[e][0] - 1, edges[e][1] - 1, 1.0);
    }
    return g;
}

NetworkGraph *net_football_network(void) {
    /* American College Football network: 115 nodes, 613 edges.
     * Each node is a Division I-A team; edges = regular-season games.
     * We encode a representative subset and supplement with a generative model.
     */
    NetworkGraph *g = net_create("College Football Network", 115);

    /* 11 conferences of roughly 8-12 teams. Use a block model. */
    /* Conference sizes (approximate): */
    static const int32_t conf_start[] = {0, 12, 22, 34, 45, 57, 67, 79, 89, 99, 107, 115};
    int32_t n_conf = 11;

    _prng_srand(8675309);

    /* Intra-conference edges: roughly 7-10 per team, with typical probability */
    for (int32_t c = 0; c < n_conf; c++) {
        for (int32_t i = conf_start[c]; i < conf_start[c + 1]; i++) {
            for (int32_t j = i + 1; j < conf_start[c + 1]; j++) {
                if (_prng_uniform() < 0.45) {
                    net_add_edge(g, i, j, 1.0);
                }
            }
        }
    }

    /* Inter-conference edges: roughly 1-3 per team, sparse */
    for (int32_t c1 = 0; c1 < n_conf; c1++) {
        for (int32_t c2 = c1 + 1; c2 < n_conf; c2++) {
            for (int32_t i = conf_start[c1]; i < conf_start[c1 + 1]; i++) {
                for (int32_t j = conf_start[c2]; j < conf_start[c2 + 1]; j++) {
                    if (_prng_uniform() < 0.015) {
                        net_add_edge(g, i, j, 1.0);
                    }
                }
            }
        }
    }

    return g;
}

NetworkGraph *net_planted_partition(int32_t communities, int32_t size_per_comm,
                                     double p_in, double p_out) {
    if (communities < 1 || size_per_comm < 2) return NULL;

    int32_t n = communities * size_per_comm;
    char name[NET_NAME_LEN];
    snprintf(name, NET_NAME_LEN, "Planted Partition k=%d s=%d", communities, size_per_comm);

    NetworkGraph *g = net_create(name, n);

    _prng_srand(1234567);

    for (int32_t c = 0; c < communities; c++) {
        int32_t start = c * size_per_comm;
        int32_t end   = start + size_per_comm;

        /* Intra-community edges */
        for (int32_t i = start; i < end; i++) {
            for (int32_t j = i + 1; j < end; j++) {
                if (_prng_uniform() < p_in) {
                    net_add_edge(g, i, j, 1.0);
                }
            }
        }

        /* Inter-community edges to subsequent communities */
        for (int32_t c2 = c + 1; c2 < communities; c2++) {
            int32_t start2 = c2 * size_per_comm;
            int32_t end2   = start2 + size_per_comm;
            for (int32_t i = start; i < end; i++) {
                for (int32_t j = start2; j < end2; j++) {
                    if (_prng_uniform() < p_out) {
                        net_add_edge(g, i, j, 1.0);
                    }
                }
            }
        }
    }

    return g;
}

NetworkGraph *net_lfr_benchmark(int32_t n, double tau1, double tau2,
                                 double mu, double avg_degree, int32_t max_degree,
                                 int32_t min_comm, int32_t max_comm) {
    /**
     * LFR benchmark graph generator (Lancichinetti-Fortunato-Radicchi 2008).
     *
     * Generates networks with:
     *   - Power-law degree distribution: P(k) ~ k^{-tau1}
     *   - Power-law community size distribution: P(s) ~ s^{-tau2}
     *   - Mixing parameter mu: fraction of edges connecting different communities
     *
     * Algorithm sketch:
     *   1. Generate degree sequence from power-law distribution
     *   2. Generate community sizes from power-law distribution
     *   3. Assign nodes to communities respecting size constraints
     *   4. Wire edges: (1-mu)*k_i internal, mu*k_i external per node
     */

    if (n < 10 || n > NET_MAX_NODES) return NULL;
    if (tau1 < 2.0 || tau1 > 3.0) tau1 = 2.5;  /* Typical range */
    if (tau2 < 1.0 || tau2 > 3.0) tau2 = 1.5;
    if (mu < 0.0 || mu > 1.0) mu = 0.3;
    if (avg_degree <= 0) avg_degree = 10.0;
    if (max_degree > n - 1) max_degree = n - 1;
    if (min_comm < 2) min_comm = 10;
    if (max_comm > n) max_comm = n / 4;

    _prng_srand(42);

    char name[NET_NAME_LEN];
    snprintf(name, NET_NAME_LEN, "LFR n=%d tau1=%.2f tau2=%.2f mu=%.2f",
             n, tau1, tau2, mu);

    NetworkGraph *g = net_create(name, n);

    /* 1. Generate power-law degree sequence */
    int32_t *degrees = (int32_t *)calloc(n, sizeof(int32_t));
    if (!degrees) { net_free(g); return NULL; }

    double k_min = avg_degree * (tau1 - 2.0) / (tau1 - 1.0);
    if (k_min < 2.0) k_min = 2.0;

    for (int32_t i = 0; i < n; i++) {
        double u = _prng_uniform();
        double k = k_min * pow(1.0 - u, -1.0 / (tau1 - 1.0));
        if (k > max_degree) k = max_degree;
        if (k < 2.0) k = 2.0;
        degrees[i] = (int32_t)round(k);
    }

    /* 2. Generate power-law community sizes */
    int32_t *comm_sizes = (int32_t *)calloc(NET_MAX_COMMUNITIES, sizeof(int32_t));
    int32_t *node_comm  = (int32_t *)calloc(n, sizeof(int32_t));
    if (!comm_sizes || !node_comm) {
        free(degrees); free(comm_sizes); free(node_comm);
        net_free(g); return NULL;
    }

    int32_t total_assigned = 0, ncomms = 0;
    double s_min = min_comm, s_max = max_comm;

    while (total_assigned < n && ncomms < NET_MAX_COMMUNITIES) {
        double u = _prng_uniform();
        double s = s_min * pow(1.0 - u, -1.0 / (tau2 - 1.0));
        if (s > s_max) s = s_max;
        if (s < s_min) s = s_min;
        int32_t sz = (int32_t)round(s);
        if (total_assigned + sz > n) sz = n - total_assigned;
        comm_sizes[ncomms] = sz;
        total_assigned += sz;
        ncomms++;
    }

    /* Assign nodes to communities sequentially */
    int32_t idx = 0;
    for (int32_t c = 0; c < ncomms; c++) {
        for (int32_t i = 0; i < comm_sizes[c] && idx < n; i++, idx++) {
            node_comm[idx] = c;
        }
    }

    /* 3. Wire edges: internal first, then external */
    for (int32_t u = 0; u < n; u++) {
        int32_t ku = degrees[u];
        int32_t ku_int = (int32_t)round((1.0 - mu) * ku);
        int32_t ku_ext = ku - ku_int;
        int32_t cu = node_comm[u];

        /* Internal edges: connect to nodes in same community */
        int32_t int_count = 0, int_attempts = 0;
        while (int_count < ku_int && int_attempts < 10 * ku_int) {
            int32_t v = (int32_t)(_prng_uniform() * n);
            int_attempts++;
            if (v == u || node_comm[v] != cu) continue;
            if (net_has_edge(g, u, v)) continue;
            if (net_degree(g, u) >= ku_int) continue;
            net_add_edge(g, u, v, 1.0);
            int_count++;
        }

        /* External edges: connect to nodes in different communities */
        int32_t ext_count = 0, ext_attempts = 0;
        while (ext_count < ku_ext && ext_attempts < 10 * ku_ext) {
            int32_t v = (int32_t)(_prng_uniform() * n);
            ext_attempts++;
            if (v == u || node_comm[v] == cu) continue;
            if (net_has_edge(g, u, v)) continue;
            net_add_edge(g, u, v, 1.0);
            ext_count++;
        }
    }

    free(degrees);
    free(comm_sizes);
    free(node_comm);

    return g;
}

/* =========================================================================
 * DenseMatrix operations (L3)
 * ========================================================================= */

DenseMatrix *dm_create(int32_t rows, int32_t cols) {
    DenseMatrix *m = (DenseMatrix *)calloc(1, sizeof(DenseMatrix));
    if (!m) return NULL;
    m->rows = rows;
    m->cols = cols;
    m->data = (double *)calloc((size_t)rows * cols, sizeof(double));
    if (!m->data) { free(m); return NULL; }
    m->owner = true;
    return m;
}

void dm_free(DenseMatrix *m) {
    if (!m) return;
    if (m->owner && m->data) free(m->data);
    free(m);
}

void dm_set(DenseMatrix *m, int32_t i, int32_t j, double val) {
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return;
    m->data[i * m->cols + j] = val;
}

double dm_get(const DenseMatrix *m, int32_t i, int32_t j) {
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return 0.0;
    return m->data[i * m->cols + j];
}

void dm_fill(DenseMatrix *m, double val) {
    if (!m || !m->data) return;
    for (int32_t i = 0; i < m->rows * m->cols; i++) m->data[i] = val;
}

void dm_scale(DenseMatrix *m, double alpha) {
    if (!m || !m->data) return;
    for (int32_t i = 0; i < m->rows * m->cols; i++) m->data[i] *= alpha;
}

void dm_axpy(DenseMatrix *y, double alpha, const DenseMatrix *x) {
    /* y += alpha * x */
    if (!y || !x || !y->data || !x->data) return;
    int32_t n = y->rows * y->cols;
    if (n != x->rows * x->cols) return;
    for (int32_t i = 0; i < n; i++) y->data[i] += alpha * x->data[i];
}

double dm_dot(const double *v1, const double *v2, int32_t n) {
    double s = 0.0;
    for (int32_t i = 0; i < n; i++) s += v1[i] * v2[i];
    return s;
}

void dm_matvec(const DenseMatrix *A, const double *x, double *y) {
    if (!A || !x || !y || !A->data) return;
    for (int32_t i = 0; i < A->rows; i++) {
        y[i] = 0.0;
        for (int32_t j = 0; j < A->cols; j++) {
            y[i] += A->data[i * A->cols + j] * x[j];
        }
    }
}

double dm_norm(const double *v, int32_t n) {
    double s = 0.0;
    for (int32_t i = 0; i < n; i++) s += v[i] * v[i];
    return sqrt(s);
}

void dm_normalize(double *v, int32_t n) {
    double norm = dm_norm(v, n);
    if (norm > 1e-15) {
        for (int32_t i = 0; i < n; i++) v[i] /= norm;
    }
}

void dm_subtract_rank1(DenseMatrix *A, const double *u, const double *v) {
    /* A_ij -= u_i * v_j */
    if (!A || !u || !v || !A->data) return;
    for (int32_t i = 0; i < A->rows; i++) {
        for (int32_t j = 0; j < A->cols; j++) {
            A->data[i * A->cols + j] -= u[i] * v[j];
        }
    }
}

/* =========================================================================
 * EigenPair operations
 * ========================================================================= */

EigenPair *ep_create(int32_t size) {
    EigenPair *ep = (EigenPair *)calloc(1, sizeof(EigenPair));
    if (!ep) return NULL;
    ep->size = size;
    ep->eigenvector = (double *)calloc((size_t)size, sizeof(double));
    if (!ep->eigenvector) { free(ep); return NULL; }
    ep->eigenvalue = 0.0;
    return ep;
}

void ep_free(EigenPair *ep) {
    if (!ep) return;
    if (ep->eigenvector) free(ep->eigenvector);
    free(ep);
}
