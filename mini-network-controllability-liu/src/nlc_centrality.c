#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Network Controllability -- Control Centrality
 *
 * Implements control centrality C_c(i): the capacity of node i
 * to control the network when it is designated as the sole driver.
 *
 * Control centrality is designed to measure the importance of
 * individual nodes in network control, analogous to betweenness
 * centrality for information flow.
 *
 * C_c(i) = dimension of controllable subspace when node i is the
 *          only input, normalized by N.
 *
 * Ref: Liu, Slotine, Barabasi, Nature 473, 167 (2011)
 *      Liu et al., PLoS ONE 7, e44459 (2012)
 * ============================================================== */

/* ---------- Control Centrality Lifecycle -------------------- */

NLCControlCentrality* nlc_centrality_create(int n) {
    NLCControlCentrality* cc = (NLCControlCentrality*)calloc(
        (size_t)n, sizeof(NLCControlCentrality));
    if (!cc) return NULL;
    for (int i = 0; i < n; i++) {
        cc[i].node_id = i;
        cc[i].control_centrality = 0.0;
        cc[i].controllable_dim = 0;
        cc[i].average_energy = 0.0;
    }
    return cc;
}

void nlc_centrality_free(NLCControlCentrality* cc) {
    free(cc);
}

void nlc_centrality_print(const NLCControlCentrality* cc, int n) {
    if (!cc) { printf("NLCControlCentrality: NULL\n"); return; }
    printf("Control Centrality Ranking (top %d of %d):\n",
           (n < 20 ? n : 20), n);
    for (int i = 0; i < n && i < 20; i++) {
        printf("  Rank %2d: Node %d, C_c=%.4f, dim=%d\n",
               i + 1, cc[i].node_id, cc[i].control_centrality,
               cc[i].controllable_dim);
    }
}

/* ---------- Centrality Computation -------------------------- */

void nlc_centrality_compute(NLCControlCentrality* results,
                             const NLCDigraph* g) {
    /* Compute control centrality for every node in the network.
     *
     * Algorithm:
     * For each node i:
     *   1. Treat node i as the sole driver
     *   2. Compute the controllable subspace dimension d_i
     *      (nodes reachable from i via directed paths)
     *   3. C_c(i) = d_i / N
     *
     * Uses BFS from each node. O(N*(N+M)) time.
     * For large networks, use the structural approach:
     * C_c(i) proportional to the size of the reachable set. */
    if (!results || !g) return;
    int N = g->n;

    for (int i = 0; i < N; i++) {
        results[i].node_id = i;

        /* BFS from node i to find reachable set */
        int* visited = (int*)calloc((size_t)N, sizeof(int));
        if (!visited) continue;

        int* queue = (int*)malloc((size_t)N * sizeof(int));
        if (!queue) { free(visited); continue; }

        int front = 0, rear = 0;
        queue[rear++] = i;
        visited[i] = 1;
        int reachable = 1;

        while (front < rear) {
            int u = queue[front++];
            NLCAdjNode* node = g->out_edges[u];
            while (node) {
                if (!visited[node->target]) {
                    visited[node->target] = 1;
                    queue[rear++] = node->target;
                    reachable++;
                }
                node = node->next;
            }
        }

        results[i].controllable_dim = reachable;
        results[i].control_centrality = (double)reachable / (double)N;
        /* Average energy proportional to path length scaling */
        results[i].average_energy = (reachable > 0) ? 1.0 / sqrt((double)reachable) : 0.0;

        free(queue);
        free(visited);
    }
}

/* ---------- Centrality Ranking ------------------------------ */

static int _nlc_compare_centrality(const void* a, const void* b) {
    const NLCControlCentrality* ca = (const NLCControlCentrality*)a;
    const NLCControlCentrality* cb = (const NLCControlCentrality*)b;
    if (cb->control_centrality > ca->control_centrality) return 1;
    if (cb->control_centrality < ca->control_centrality) return -1;
    return 0;
}

int nlc_centrality_rank(NLCControlCentrality* results, int n,
                         int* ranking) {
    /* Sort nodes by control centrality (descending) and fill
     * ranking array where ranking[i] = rank of node i.
     * Returns the node ID with highest centrality.
     * Modifies the results array (sorted in place). */
    if (!results || n <= 0) return -1;
    if (ranking)
        for (int i = 0; i < n; i++) ranking[i] = i;

    qsort(results, (size_t)n, sizeof(NLCControlCentrality),
          _nlc_compare_centrality);

    if (ranking) {
        for (int i = 0; i < n; i++)
            ranking[results[i].node_id] = i;
    }

    return (n > 0) ? results[0].node_id : -1;
}

/* ---------- Bipartite-Based Centrality ---------------------- */

double nlc_centrality_matching_contribution(const NLCDigraph* g, int node) {
    /* Compute how much node 'node' contributes to the maximum
     * matching. Nodes that are always matched in all maximum
     * matchings are "essential" for controllability.
     *
     * Returns 1.0 if node is always matched (high control role),
     * 0.0 if node is never matched (always a driver). */
    if (!g || node < 0 || node >= g->n) return 0.0;

    NLCBipartite* bg = nlc_bipartite_from_digraph(g);
    if (!bg) return 0.0;

    /* Check if node is matched in a maximum matching */
    NLCMatching* m = nlc_matching_create(bg->n_left, bg->n_right);
    if (!m) { nlc_bipartite_free(bg); return 0.0; }

    nlc_matching_maximum_dfs(bg, m);
    double contribution = (m->match_left[node] >= 0) ? 1.0 : 0.0;

    nlc_matching_free(m);
    nlc_bipartite_free(bg);
    return contribution;
}
