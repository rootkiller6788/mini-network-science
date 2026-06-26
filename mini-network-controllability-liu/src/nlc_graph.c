#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Network Controllability -- Graph Operations
 * Implements directed graph creation, edge management, traversal,
 * random graph generators, and structural graph properties.
 *
 * Ref: Liu, Slotine, Barabasi (Nature, 2011)
 *      Erdos & Renyi (1959), Barabasi & Albert (1999)
 *      Kosaraju's SCC algorithm
 * ============================================================== */

static unsigned int _nlc_rand_seed = 12345;

/* ---------- Random Number Generator ------------------------- */

void nlc_seed_rand(unsigned int seed) {
    _nlc_rand_seed = seed;
}

double nlc_drand(void) {
    /* Lehmer random number generator (Park & Miller, 1988).
     * Multiplier 48271, modulus 2^31-1 = 2147483647.
     * Returns uniform double in [0, 1). Full period ~ 2^31-2. */
    _nlc_rand_seed = (unsigned int)(
        ((unsigned long long)_nlc_rand_seed * 48271ULL) % 2147483647ULL);
    return (double)_nlc_rand_seed / 2147483647.0;
}

/* ---------- Adjacency List Node ---------------------------- */

static NLCAdjNode* _nlc_adjnode_create(int target, double weight) {
    NLCAdjNode* node = (NLCAdjNode*)malloc(sizeof(NLCAdjNode));
    if (!node) return NULL;
    node->target = target;
    node->weight = weight;
    node->next = NULL;
    return node;
}

/* ---------- Directed Graph Lifecycle ----------------------- */

NLCDigraph* nlc_digraph_create(int n) {
    /* Allocate a directed graph with n nodes, zero edges.
     * Nodes indexed 0..n-1. Returns NULL on invalid n
     * or allocation failure. O(n) time. */
    if (n <= 0 || n > NLC_MAX_NODES) return NULL;
    NLCDigraph* g = (NLCDigraph*)calloc(1, sizeof(NLCDigraph));
    if (!g) return NULL;
    g->n = n;
    g->m = 0;
    g->out_edges  = (NLCAdjNode**)calloc((size_t)n, sizeof(NLCAdjNode*));
    g->in_edges   = (NLCAdjNode**)calloc((size_t)n, sizeof(NLCAdjNode*));
    g->out_degree = (int*)calloc((size_t)n, sizeof(int));
    g->in_degree  = (int*)calloc((size_t)n, sizeof(int));
    g->node_weight = (double*)calloc((size_t)n, sizeof(double));
    g->node_labels = (char**)calloc((size_t)n, sizeof(char*));
    if (!g->out_edges || !g->in_edges || !g->out_degree || !g->in_degree) {
        nlc_digraph_free(g);
        return NULL;
    }
    return g;
}

void nlc_digraph_free(NLCDigraph* g) {
    if (!g) return;
    for (int i = 0; i < g->n; i++) {
        NLCAdjNode* node = g->out_edges[i];
        while (node) {
            NLCAdjNode* next = node->next;
            free(node);
            node = next;
        }
        node = g->in_edges[i];
        while (node) {
            NLCAdjNode* next = node->next;
            free(node);
            node = next;
        }
        free(g->node_labels[i]);
    }
    free(g->out_edges);
    free(g->in_edges);
    free(g->out_degree);
    free(g->in_degree);
    free(g->node_weight);
    free(g->node_labels);
    free(g);
}

int nlc_digraph_add_edge(NLCDigraph* g, int from, int to, double weight) {
    /* Add directed edge from->to with given weight.
     * Maintains both forward and reverse adjacency lists.
     * Self-loops rejected (crucial for structural controllability). */
    if (!g || from < 0 || from >= g->n || to < 0 || to >= g->n)
        return -1;
    if (from == to)
        return -1;

    NLCAdjNode* fwd = _nlc_adjnode_create(to, weight);
    if (!fwd) return -1;
    fwd->next = g->out_edges[from];
    g->out_edges[from] = fwd;
    g->out_degree[from]++;

    NLCAdjNode* rev = _nlc_adjnode_create(from, weight);
    if (!rev) return -1;
    rev->next = g->in_edges[to];
    g->in_edges[to] = rev;
    g->in_degree[to]++;

    g->m++;
    return 0;
}

int nlc_digraph_remove_edge(NLCDigraph* g, int from, int to) {
    if (!g || from < 0 || from >= g->n || to < 0 || to >= g->n)
        return -1;

    NLCAdjNode *prev = NULL, *curr = g->out_edges[from];
    while (curr && curr->target != to) { prev = curr; curr = curr->next; }
    if (!curr) return -1;
    if (prev) prev->next = curr->next;
    else g->out_edges[from] = curr->next;
    free(curr);
    g->out_degree[from]--;

    prev = NULL; curr = g->in_edges[to];
    while (curr && curr->target != from) { prev = curr; curr = curr->next; }
    if (curr) {
        if (prev) prev->next = curr->next;
        else g->in_edges[to] = curr->next;
        free(curr);
        g->in_degree[to]--;
    }
    g->m--;
    return 0;
}

bool nlc_digraph_has_edge(const NLCDigraph* g, int from, int to) {
    if (!g || from < 0 || from >= g->n || to < 0 || to >= g->n)
        return false;
    NLCAdjNode* node = g->out_edges[from];
    while (node) {
        if (node->target == to) return true;
        node = node->next;
    }
    return false;
}

int nlc_digraph_add_node(NLCDigraph* g) {
    if (!g || g->n >= NLC_MAX_NODES) return -1;
    int new_n = g->n + 1;
    NLCAdjNode** new_oe = (NLCAdjNode**)realloc(g->out_edges,
        (size_t)new_n * sizeof(NLCAdjNode*));
    NLCAdjNode** new_ie = (NLCAdjNode**)realloc(g->in_edges,
        (size_t)new_n * sizeof(NLCAdjNode*));
    int* new_od = (int*)realloc(g->out_degree, (size_t)new_n * sizeof(int));
    int* new_id = (int*)realloc(g->in_degree, (size_t)new_n * sizeof(int));
    double* new_w = (double*)realloc(g->node_weight, (size_t)new_n * sizeof(double));
    char** new_l = (char**)realloc(g->node_labels, (size_t)new_n * sizeof(char*));
    if (!new_oe || !new_ie || !new_od || !new_id || !new_w || !new_l)
        return -1;
    g->out_edges = new_oe;  g->in_edges = new_ie;
    g->out_degree = new_od; g->in_degree = new_id;
    g->node_weight = new_w; g->node_labels = new_l;
    g->out_edges[g->n] = NULL;  g->in_edges[g->n] = NULL;
    g->out_degree[g->n] = 0;    g->in_degree[g->n] = 0;
    g->node_weight[g->n] = 0.0; g->node_labels[g->n] = NULL;
    int old_n = g->n;
    g->n = new_n;
    return old_n;
}

void nlc_digraph_set_label(NLCDigraph* g, int node, const char* label) {
    if (!g || node < 0 || node >= g->n || !label) return;
    free(g->node_labels[node]);
    g->node_labels[node] = (char*)malloc(strlen(label) + 1);
    if (g->node_labels[node])
        strcpy(g->node_labels[node], label);
}

void nlc_digraph_print(const NLCDigraph* g) {
    if (!g) { printf("NLCDigraph: NULL\n"); return; }
    printf("NLCDigraph: n=%d, m=%d, <k>=%.2f\n",
           g->n, g->m, nlc_digraph_average_degree(g));
    for (int i = 0; i < g->n && i < 32; i++) {
        printf("  Node %d", i);
        if (g->node_labels[i]) printf(" (%s)", g->node_labels[i]);
        printf(": k_out=%d k_in=%d\n", g->out_degree[i], g->in_degree[i]);
    }
    if (g->n > 32) printf("  ... (%d more nodes)\n", g->n - 32);
}

int nlc_digraph_edge_count(const NLCDigraph* g) {
    return g ? g->m : 0;
}

NLCDigraph* nlc_digraph_clone(const NLCDigraph* g) {
    if (!g) return NULL;
    NLCDigraph* clone = nlc_digraph_create(g->n);
    if (!clone) return NULL;
    for (int i = 0; i < g->n; i++) {
        NLCAdjNode* node = g->out_edges[i];
        while (node) {
            nlc_digraph_add_edge(clone, i, node->target, node->weight);
            node = node->next;
        }
        if (g->node_labels[i])
            nlc_digraph_set_label(clone, i, g->node_labels[i]);
    }
    return clone;
}

NLCDigraph* nlc_digraph_transpose(const NLCDigraph* g) {
    if (!g) return NULL;
    NLCDigraph* gt = nlc_digraph_create(g->n);
    if (!gt) return NULL;
    for (int i = 0; i < g->n; i++) {
        NLCAdjNode* node = g->out_edges[i];
        while (node) {
            nlc_digraph_add_edge(gt, node->target, i, node->weight);
            node = node->next;
        }
    }
    return gt;
}

void nlc_digraph_degree_sequence(const NLCDigraph* g, int* out_seq, int* in_seq) {
    if (!g || !out_seq || !in_seq) return;
    for (int i = 0; i < g->n; i++) {
        out_seq[i] = g->out_degree[i];
        in_seq[i]  = g->in_degree[i];
    }
}

double nlc_digraph_average_degree(const NLCDigraph* g) {
    if (!g || g->n == 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < g->n; i++)
        sum += (double)g->out_degree[i];
    return sum / (double)g->n;
}

int nlc_digraph_max_out_degree(const NLCDigraph* g) {
    if (!g) return 0;
    int max_d = 0;
    for (int i = 0; i < g->n; i++)
        if (g->out_degree[i] > max_d) max_d = g->out_degree[i];
    return max_d;
}

int nlc_digraph_max_in_degree(const NLCDigraph* g) {
    if (!g) return 0;
    int max_d = 0;
    for (int i = 0; i < g->n; i++)
        if (g->in_degree[i] > max_d) max_d = g->in_degree[i];
    return max_d;
}

int* nlc_digraph_in_degree_sequence(const NLCDigraph* g) {
    if (!g) return NULL;
    int* seq = (int*)malloc((size_t)g->n * sizeof(int));
    if (seq) memcpy(seq, g->in_degree, (size_t)g->n * sizeof(int));
    return seq;
}

int* nlc_digraph_out_degree_sequence(const NLCDigraph* g) {
    if (!g) return NULL;
    int* seq = (int*)malloc((size_t)g->n * sizeof(int));
    if (seq) memcpy(seq, g->out_degree, (size_t)g->n * sizeof(int));
    return seq;
}

/* ---------- Graph Traversal --------------------------------- */

void nlc_digraph_bfs(const NLCDigraph* g, int start, int* visited, int* order) {
    if (!g || !visited || !order || start < 0 || start >= g->n) return;
    int* queue = (int*)malloc((size_t)g->n * sizeof(int));
    if (!queue) return;
    int front = 0, rear = 0, idx = 0;
    queue[rear++] = start;
    visited[start] = 1;
    while (front < rear) {
        int u = queue[front++];
        order[idx++] = u;
        NLCAdjNode* node = g->out_edges[u];
        while (node) {
            if (!visited[node->target]) {
                visited[node->target] = 1;
                queue[rear++] = node->target;
            }
            node = node->next;
        }
    }
    free(queue);
}

static void _nlc_dfs_visit(const NLCDigraph* g, int u, int* visited,
                           int* order, int* idx) {
    visited[u] = 1;
    NLCAdjNode* node = g->out_edges[u];
    while (node) {
        if (!visited[node->target])
            _nlc_dfs_visit(g, node->target, visited, order, idx);
        node = node->next;
    }
    order[(*idx)++] = u;
}

void nlc_digraph_dfs(const NLCDigraph* g, int start, int* visited,
                     int* order) {
    if (!g || !visited || !order || start < 0 || start >= g->n) return;
    int idx = 0;
    _nlc_dfs_visit(g, start, visited, order, &idx);
}

int nlc_digraph_connected_components(const NLCDigraph* g, int* comp_id) {
    if (!g || !comp_id) return 0;
    int* visited = (int*)calloc((size_t)g->n, sizeof(int));
    if (!visited) return 0;
    int ncomp = 0;
    for (int i = 0; i < g->n; i++) {
        if (!visited[i]) {
            int* queue = (int*)malloc((size_t)g->n * sizeof(int));
            if (!queue) { free(visited); return ncomp; }
            int front = 0, rear = 0;
            queue[rear++] = i; visited[i] = 1; comp_id[i] = ncomp;
            while (front < rear) {
                int u = queue[front++];
                NLCAdjNode* node = g->out_edges[u];
                while (node) {
                    if (!visited[node->target]) {
                        visited[node->target] = 1;
                        comp_id[node->target] = ncomp;
                        queue[rear++] = node->target;
                    }
                    node = node->next;
                }
                node = g->in_edges[u];
                while (node) {
                    if (!visited[node->target]) {
                        visited[node->target] = 1;
                        comp_id[node->target] = ncomp;
                        queue[rear++] = node->target;
                    }
                    node = node->next;
                }
            }
            free(queue);
            ncomp++;
        }
    }
    free(visited);
    return ncomp;
}

/* ---------- Kosaraju SCC Algorithm ------------------------- */

static void _nlc_scc_fill_order(const NLCDigraph* g, int u, int* visited,
                                 int* stack, int* top) {
    visited[u] = 1;
    NLCAdjNode* node = g->out_edges[u];
    while (node) {
        if (!visited[node->target])
            _nlc_scc_fill_order(g, node->target, visited, stack, top);
        node = node->next;
    }
    stack[(*top)++] = u;
}

static void _nlc_scc_dfs_rev(const NLCDigraph* g, int u, int* visited,
                              int scc_id, int* comp) {
    visited[u] = 1;
    comp[u] = scc_id;
    NLCAdjNode* node = g->in_edges[u];
    while (node) {
        if (!visited[node->target])
            _nlc_scc_dfs_rev(g, node->target, visited, scc_id, comp);
        node = node->next;
    }
}

bool nlc_digraph_is_strongly_connected(const NLCDigraph* g) {
    if (!g || g->n == 0) return false;
    if (g->n == 1) return true;
    int* visited = (int*)calloc((size_t)g->n, sizeof(int));
    int* stack   = (int*)malloc((size_t)g->n * sizeof(int));
    int* comp    = (int*)malloc((size_t)g->n * sizeof(int));
    if (!visited || !stack || !comp) {
        free(visited); free(stack); free(comp);
        return false;
    }
    int top = 0;
    for (int i = 0; i < g->n; i++)
        if (!visited[i])
            _nlc_scc_fill_order(g, i, visited, stack, &top);
    memset(visited, 0, (size_t)g->n * sizeof(int));
    int scc_count = 0;
    while (top > 0) {
        int u = stack[--top];
        if (!visited[u]) {
            _nlc_scc_dfs_rev(g, u, visited, scc_count, comp);
            scc_count++;
        }
    }
    free(visited); free(stack); free(comp);
    return scc_count == 1;
}

/* ---------- Random Graph Generation ------------------------ */

NLCDigraph* nlc_digraph_erdos_renyi(int n, double p) {
    if (n <= 0 || n > NLC_MAX_NODES || p < 0.0 || p > 1.0) return NULL;
    NLCDigraph* g = nlc_digraph_create(n);
    if (!g) return NULL;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i != j && nlc_drand() < p)
                nlc_digraph_add_edge(g, i, j, 1.0);
        }
    }
    return g;
}

NLCDigraph* nlc_digraph_scale_free(int n, int m0, int m) {
    if (n <= 0 || n > NLC_MAX_NODES || m0 < 1 || m < 1 || m > m0)
        return NULL;
    NLCDigraph* g = nlc_digraph_create(n);
    if (!g) return NULL;
    for (int i = 0; i < m0; i++)
        for (int j = 0; j < m0; j++)
            if (i != j)
                nlc_digraph_add_edge(g, i, j, 1.0);
    for (int i = m0; i < n; i++) {
        int total_deg = 0;
        for (int k = 0; k < i; k++)
            total_deg += g->out_degree[k] + g->in_degree[k];
        if (total_deg == 0) total_deg = 1;
        int edges_added = 0;
        int attempts = 0;
        while (edges_added < m && edges_added < i && attempts < 20 * m) {
            double r = nlc_drand() * (double)total_deg;
            double cum = 0.0;
            int target = i - 1;
            for (int k = 0; k < i; k++) {
                cum += (double)(g->out_degree[k] + g->in_degree[k]);
                if (r <= cum + NLC_EPSILON) { target = k; break; }
            }
            if (!nlc_digraph_has_edge(g, i, target)) {
                nlc_digraph_add_edge(g, i, target, 1.0);
                edges_added++;
            }
            attempts++;
        }
    }
    return g;
}

/* ========== Core Type Constructors/Destructors ============== */

NLCControllabilityResult* nlc_ctrl_result_create(void) {
    NLCControllabilityResult* cr = (NLCControllabilityResult*)
        calloc(1, sizeof(NLCControllabilityResult));
    return cr;
}

void nlc_ctrl_result_free(NLCControllabilityResult* cr) {
    if (!cr) return;
    free(cr->driver_candidates);
    free(cr->scc_sizes);
    free(cr);
}

void nlc_ctrl_result_print(const NLCControllabilityResult* cr) {
    if (!cr) { printf("NLCControllabilityResult: NULL\n"); return; }
    printf("=== Controllability Analysis ===\n");
    printf("  Structurally controllable: %s\n",
           cr->is_structurally_controllable ? "YES" : "NO");
    printf("  State controllable:        %s\n",
           cr->is_state_controllable ? "YES" : "NO");
    printf("  N_D (min driver nodes):    %d\n", cr->n_driver_nodes);
    printf("  Controllability rank:      %d\n", cr->controllability_rank);
    printf("  |M*| (max matching):       %d\n", cr->max_matching_size);
    printf("  n_D = N_D/N:               %.4f\n", cr->controllability_index);
    printf("  Has dilation:              %s\n",
           cr->has_dilation ? "YES" : "NO");
    printf("  Has inaccessible:          %s\n",
           cr->has_inaccessible ? "YES" : "NO");
    printf("  SCC count:                 %d\n", cr->n_scc);
}
