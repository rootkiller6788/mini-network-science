#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Network Controllability -- Structural Controllability Analysis
 *
 * Implements Lin's structural controllability theorem (1974) and
 * Liu et al.'s minimum input theorem (2011) for complex networks.
 *
 * Key results:
 * 1. Lin (1974): (A,B) structurally controllable iff
 *    (a) No inaccessible nodes in the system digraph
 *    (b) No dilations in the system digraph
 * 2. Liu et al. (2011): Minimum inputs N_D = max{1, N - |M*|}
 *    where |M*| is the size of a maximum matching in the
 *    bipartite representation.
 *
 * Ref: Lin, C.T., IEEE TAC 19, 201 (1974)
 *      Liu, Slotine, Barabasi, Nature 473, 167 (2011)
 * ============================================================== */

/* ---------- Bipartite API ----------------------------------- */

NLCBipartite* nlc_bipartite_create(int n_left, int n_right) {
    if (n_left <= 0 || n_right <= 0) return NULL;
    if (n_left > NLC_MAX_NODES || n_right > NLC_MAX_NODES) return NULL;
    NLCBipartite* bg = (NLCBipartite*)calloc(1, sizeof(NLCBipartite));
    if (!bg) return NULL;
    bg->n_left = n_left;
    bg->n_right = n_right;
    bg->m_edges = 0;
    bg->adj = (int**)calloc((size_t)n_left, sizeof(int*));
    bg->adj_len = (int*)calloc((size_t)n_left, sizeof(int));
    bg->adj_cap = (int*)calloc((size_t)n_left, sizeof(int));
    bg->left_deleted = (bool*)calloc((size_t)n_left, sizeof(bool));
    bg->right_deleted = (bool*)calloc((size_t)n_right, sizeof(bool));
    if (!bg->adj || !bg->adj_len || !bg->adj_cap) {
        nlc_bipartite_free(bg);
        return NULL;
    }
    for (int i = 0; i < n_left; i++) {
        bg->adj_cap[i] = 4;
        bg->adj[i] = (int*)malloc((size_t)bg->adj_cap[i] * sizeof(int));
        if (!bg->adj[i]) { nlc_bipartite_free(bg); return NULL; }
    }
    return bg;
}

void nlc_bipartite_free(NLCBipartite* bg) {
    if (!bg) return;
    if (bg->adj) {
        for (int i = 0; i < bg->n_left; i++) free(bg->adj[i]);
        free(bg->adj);
    }
    free(bg->adj_len);
    free(bg->adj_cap);
    free(bg->left_deleted);
    free(bg->right_deleted);
    free(bg);
}

int nlc_bipartite_add_edge(NLCBipartite* bg, int left, int right) {
    if (!bg || left < 0 || left >= bg->n_left ||
        right < 0 || right >= bg->n_right) return -1;
    for (int k = 0; k < bg->adj_len[left]; k++)
        if (bg->adj[left][k] == right) return 0;
    if (bg->adj_len[left] >= bg->adj_cap[left]) {
        bg->adj_cap[left] *= 2;
        int* new_adj = (int*)realloc(bg->adj[left],
            (size_t)bg->adj_cap[left] * sizeof(int));
        if (!new_adj) return -1;
        bg->adj[left] = new_adj;
    }
    bg->adj[left][bg->adj_len[left]++] = right;
    bg->m_edges++;
    return 0;
}

bool nlc_bipartite_has_edge(const NLCBipartite* bg, int left, int right) {
    if (!bg || left < 0 || left >= bg->n_left ||
        right < 0 || right >= bg->n_right) return false;
    for (int k = 0; k < bg->adj_len[left]; k++)
        if (bg->adj[left][k] == right) return true;
    return false;
}

NLCBipartite* nlc_bipartite_from_digraph(const NLCDigraph* g) {
    /* Liu et al. (2011) construction:
     * For each node v in G, create v+ in left set and v- in right set.
     * For each directed edge (u -> v) in G, add edge (u+, v-) in G_bip.
     * The maximum matching on G_bip determines driver nodes. */
    if (!g) return NULL;
    NLCBipartite* bg = nlc_bipartite_create(g->n, g->n);
    if (!bg) return NULL;
    for (int u = 0; u < g->n; u++) {
        NLCAdjNode* node = g->out_edges[u];
        while (node) {
            nlc_bipartite_add_edge(bg, u, node->target);
            node = node->next;
        }
    }
    return bg;
}

void nlc_bipartite_print(const NLCBipartite* bg) {
    if (!bg) { printf("NLCBipartite: NULL\n"); return; }
    printf("NLCBipartite: L=%d, R=%d, |E|=%d\n",
           bg->n_left, bg->n_right, bg->m_edges);
    for (int i = 0; i < bg->n_left && i < 16; i++) {
        printf("  L%d [deg=%d]: {", i, bg->adj_len[i]);
        for (int k = 0; k < bg->adj_len[i]; k++)
            printf(" R%d%s", bg->adj[i][k],
                   (k < bg->adj_len[i]-1) ? "," : "");
        printf(" }\n");
    }
    if (bg->n_left > 16) printf("  ... (%d more)\n", bg->n_left - 16);
}

int nlc_bipartite_left_degree(const NLCBipartite* bg, int left) {
    if (!bg || left < 0 || left >= bg->n_left) return 0;
    return bg->adj_len[left];
}

int nlc_bipartite_right_degree(const NLCBipartite* bg, int right) {
    if (!bg || right < 0 || right >= bg->n_right) return 0;
    int deg = 0;
    for (int i = 0; i < bg->n_left; i++)
        for (int k = 0; k < bg->adj_len[i]; k++)
            if (bg->adj[i][k] == right) deg++;
    return deg;
}

NLCBipartite* nlc_bipartite_clone(const NLCBipartite* bg) {
    if (!bg) return NULL;
    NLCBipartite* clone = nlc_bipartite_create(bg->n_left, bg->n_right);
    if (!clone) return NULL;
    for (int i = 0; i < bg->n_left; i++)
        for (int k = 0; k < bg->adj_len[i]; k++)
            nlc_bipartite_add_edge(clone, i, bg->adj[i][k]);
    return clone;
}

/* ---------- Dilation Detection ------------------------------ */

bool nlc_structural_has_dilation(const NLCDigraph* g) {
    /* A digraph contains a dilation if there exists a subset of
     * nodes S such that |T(S)| < |S|, where T(S) is the set of
     * out-neighbors of S (excluding nodes in S).
     *
     * Lin's theorem: dilations cause structural uncontrollability.
     * Detected via maximum matching: a dilation exists iff there
     * is an unmatched node in the maximum matching of G_bip.
     *
     * This function returns true if the network has a dilation. */
    if (!g) return false;
    NLCBipartite* bg = nlc_bipartite_from_digraph(g);
    if (!bg) return false;
    NLCMatching* m = nlc_matching_create(bg->n_left, bg->n_right);
    if (!m) { nlc_bipartite_free(bg); return false; }
    int msize = nlc_matching_maximum_dfs(bg, m);
    bool has_dil = (msize < g->n);
    nlc_matching_free(m);
    nlc_bipartite_free(bg);
    return has_dil;
}

/* ---------- Accessibility Analysis -------------------------- */

bool nlc_structural_has_inaccessible(const NLCDigraph* g) {
    /* A node is inaccessible if it cannot be reached from any
     * input (driver) node via a directed path.
     *
     * For the network without designated inputs, we check if
     * there exists at least one node that can reach all others
     * (i.e., a root of a spanning arborescence).
     *
     * This is checked via Kosaraju's SCC decomposition:
     * a network without inaccessible nodes would have a single
     * source SCC that can reach all other SCCs. */
    if (!g || g->n <= 1) return false;

    /* Find all SCCs */
    int* visited = (int*)calloc((size_t)g->n, sizeof(int));
    int* stack   = (int*)malloc((size_t)g->n * sizeof(int));
    int* comp    = (int*)malloc((size_t)g->n * sizeof(int));
    if (!visited || !stack || !comp) {
        free(visited); free(stack); free(comp);
        return false;
    }

    /* First pass: order by finishing time */
    int top = 0;
    for (int i = 0; i < g->n; i++)
        if (!visited[i]) {
            /* Manual DFS for fill order */
            int* local_stack = (int*)malloc((size_t)g->n * 2 * sizeof(int));
            int* dfs_state = (int*)calloc((size_t)g->n, sizeof(int));
            int local_top = 0;
            local_stack[local_top++] = i;
            visited[i] = 1;
            while (local_top > 0) {
                int u = local_stack[local_top - 1];
                bool done = true;
                NLCAdjNode* node = g->out_edges[u];
                while (node) {
                    if (!visited[node->target]) {
                        visited[node->target] = 1;
                        local_stack[local_top++] = node->target;
                        done = false;
                        break;
                    }
                    node = node->next;
                }
                if (done) {
                    local_top--;
                    stack[top++] = u;
                }
            }
            free(local_stack);
            free(dfs_state);
        }

    memset(visited, 0, (size_t)g->n * sizeof(int));
    int scc_count = 0;
    while (top > 0) {
        int u = stack[--top];
        if (!visited[u]) {
            /* DFS on reverse graph via in_edges */
            int* local_stack = (int*)malloc((size_t)g->n * sizeof(int));
            int local_top = 0;
            local_stack[local_top++] = u;
            visited[u] = 1;
            while (local_top > 0) {
                int v = local_stack[--local_top];
                comp[v] = scc_count;
                NLCAdjNode* node = g->in_edges[v];
                while (node) {
                    if (!visited[node->target]) {
                        visited[node->target] = 1;
                        local_stack[local_top++] = node->target;
                    }
                    node = node->next;
                }
            }
            free(local_stack);
            scc_count++;
        }
    }

    /* Check if any source SCC (no incoming edges from other SCCs)
     * cannot reach all nodes. For simplicity, if more than 1 SCC,
     * there are potentially inaccessible nodes. */
    bool has_inaccessible = (scc_count > 1);

    free(visited); free(stack); free(comp);
    return has_inaccessible;
}

/* ---------- Structural Controllability Check ---------------- */

NLCControllabilityResult* nlc_structural_analyze(const NLCDigraph* g) {
    /* Full structural controllability analysis of a directed network.
     *
     * Algorithm:
     * 1. Construct bipartite representation G_bip
     * 2. Compute maximum matching M* on G_bip
     * 3. N_D = max{1, N - |M*|}
     * 4. Check for dilations and inaccessible nodes
     * 5. Compute controllability index = N_D / N
     *
     * Returns fully populated NLCControllabilityResult. */
    if (!g) return NULL;
    NLCControllabilityResult* cr = nlc_ctrl_result_create();
    if (!cr) return NULL;

    int N = g->n;

    /* Step 1-2: Maximum matching */
    NLCBipartite* bg = nlc_bipartite_from_digraph(g);
    if (!bg) { nlc_ctrl_result_free(cr); return NULL; }
    NLCMatching* m = nlc_matching_create(bg->n_left, bg->n_right);
    if (!m) { nlc_bipartite_free(bg); nlc_ctrl_result_free(cr); return NULL; }
    int msize = nlc_matching_maximum_dfs(bg, m);
    cr->max_matching_size = msize;

    /* Step 3: N_D */
    cr->n_driver_nodes = N - msize;
    if (cr->n_driver_nodes < 1) cr->n_driver_nodes = 1;

    /* Identify unmatched nodes as driver candidates */
    cr->driver_candidates = (int*)malloc((size_t)cr->n_driver_nodes * sizeof(int));
    if (cr->driver_candidates) {
        int di = 0;
        for (int i = 0; i < N && di < cr->n_driver_nodes; i++) {
            if (m->match_left[i] < 0)
                cr->driver_candidates[di++] = i;
        }
        /* If all nodes matched, pick node 0 as default */
        if (di == 0 && cr->n_driver_nodes > 0)
            cr->driver_candidates[0] = 0;
    }

    /* Step 4: Dilation and accessibility checks */
    cr->has_dilation = (msize < N);
    cr->has_inaccessible = nlc_structural_has_inaccessible(g);

    /* Step 5: Controllability index */
    cr->controllability_index = (double)cr->n_driver_nodes / (double)N;

    cr->is_structurally_controllable = !cr->has_dilation && !cr->has_inaccessible;

    /* SCC analysis */
    int* comp_id = (int*)malloc((size_t)N * sizeof(int));
    if (comp_id) {
        cr->n_scc = nlc_digraph_connected_components(g, comp_id);
        if (cr->n_scc > 0) {
            cr->scc_sizes = (int*)calloc((size_t)cr->n_scc, sizeof(int));
            if (cr->scc_sizes) {
                for (int i = 0; i < N; i++)
                    cr->scc_sizes[comp_id[i]]++;
            }
        }
        free(comp_id);
    }

    /* Try Kalman check if available */
    cr->is_state_controllable = false;
    cr->controllability_rank = msize; /* structural rank ~= matching size */

    nlc_matching_free(m);
    nlc_bipartite_free(bg);
    return cr;
}

/* ---------- Minimum Driver Node Set ------------------------- */

int nlc_structural_min_drivers(const NLCDigraph* g) {
    /* Returns the minimum number of driver nodes N_D.
     * N_D = max{1, N - |M*|}
     * Uses greedy matching for efficiency; O(n+m) typical. */
    return nlc_driverset_count_minimum(g);
}

NLCDriverSet* nlc_structural_driver_set(const NLCDigraph* g) {
    /* Identifies a minimum set of driver nodes needed to
     * structurally control the network.
     * Algorithm: find maximum matching -> unmatched nodes = drivers. */
    if (!g) return NULL;
    NLCBipartite* bg = nlc_bipartite_from_digraph(g);
    if (!bg) return NULL;
    NLCMatching* m = nlc_matching_create(bg->n_left, bg->n_right);
    if (!m) { nlc_bipartite_free(bg); return NULL; }
    nlc_matching_maximum_dfs(bg, m);
    NLCDriverSet* ds = nlc_driverset_from_matching(m, g);
    nlc_matching_free(m);
    nlc_bipartite_free(bg);
    return ds;
}
