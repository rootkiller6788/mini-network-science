#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ==============================================================
 * Network Controllability -- Maximum Matching Algorithms
 *
 * Implements bipartite maximum matching which is the core
 * computational engine of Liu et al.'s structural controllability
 * framework. The minimum driver node set is determined by
 * N_D = max{1, N - |M*|} where |M*| is the maximum matching size.
 *
 * Algorithms:
 * 1. Greedy matching (baseline, O(m))
 * 2. DFS augmenting path (Kuhn-Munkres style, O(n*m))
 * 3. Hopcroft-Karp (O(sqrt(n) * m)) -- state of the art
 * 4. Minimum vertex cover via Konig's theorem
 *
 * Ref: Hopcroft & Karp, SIAM J. Comput. 2, 225 (1973)
 *      Liu, Slotine, Barabasi, Nature 473, 167 (2011)
 *      Konig, Math. Ann. 77, 453 (1916)
 * ============================================================== */

/* ---------- Matching Lifecycle ------------------------------ */

NLCMatching* nlc_matching_create(int n_left, int n_right) {
    NLCMatching* m = (NLCMatching*)calloc(1, sizeof(NLCMatching));
    if (!m) return NULL;
    m->n_left = n_left;
    m->n_right = n_right;
    m->size = 0;
    m->match_left  = (int*)malloc((size_t)n_left * sizeof(int));
    m->match_right = (int*)malloc((size_t)n_right * sizeof(int));
    if (!m->match_left || !m->match_right) {
        nlc_matching_free(m);
        return NULL;
    }
    for (int i = 0; i < n_left; i++)  m->match_left[i] = -1;
    for (int j = 0; j < n_right; j++) m->match_right[j] = -1;
    return m;
}

void nlc_matching_free(NLCMatching* m) {
    if (!m) return;
    free(m->match_left);
    free(m->match_right);
    free(m);
}

bool nlc_matching_is_perfect(const NLCMatching* m) {
    /* A matching is perfect if it covers all vertices in both
     * partitions. Requires |L| = |R| = |M|. */
    if (!m) return false;
    return m->size == m->n_left && m->size == m->n_right;
}

bool nlc_matching_is_valid(const NLCMatching* m, const NLCBipartite* bg) {
    /* Verify that matching edges exist in the bipartite graph
     * and no vertex appears twice. O(n) time. */
    if (!m || !bg) return false;
    if (m->n_left != bg->n_left || m->n_right != bg->n_right)
        return false;
    bool* right_used = (bool*)calloc((size_t)bg->n_right, sizeof(bool));
    if (!right_used) return false;
    bool valid = true;
    for (int i = 0; i < m->n_left; i++) {
        int j = m->match_left[i];
        if (j >= 0) {
            if (right_used[j] || !nlc_bipartite_has_edge(bg, i, j)) {
                valid = false;
                break;
            }
            right_used[j] = true;
        }
    }
    free(right_used);
    return valid;
}

void nlc_matching_print(const NLCMatching* m) {
    if (!m) { printf("NLCMatching: NULL\n"); return; }
    printf("NLCMatching: |M|=%d (L=%d, R=%d)\n",
           m->size, m->n_left, m->n_right);
    int shown = 0;
    for (int i = 0; i < m->n_left && shown < 20; i++) {
        if (m->match_left[i] >= 0) {
            printf("  L%d -- R%d\n", i, m->match_left[i]);
            shown++;
        }
    }
    if (m->size > 20) printf("  ... (%d more edges)\n", m->size - 20);
}

/* ---------- Greedy Matching --------------------------------- */

int nlc_matching_maximum_greedy(const NLCBipartite* bg, NLCMatching* m) {
    /* Simple greedy algorithm: iterate left nodes, match to the
     * first available right neighbor. Not optimal in general but
     * fast and often close to optimal for dense graphs.
     * O(n_left * max_deg) time. */
    if (!bg || !m) return 0;
    if (m->n_left != bg->n_left || m->n_right != bg->n_right)
        return 0;

    for (int i = 0; i < bg->n_left; i++) {
        for (int k = 0; k < bg->adj_len[i]; k++) {
            int j = bg->adj[i][k];
            if (m->match_right[j] < 0) {
                m->match_left[i] = j;
                m->match_right[j] = i;
                m->size++;
                break;
            }
        }
    }
    return m->size;
}

/* ---------- DFS Augmenting Path (Kuhn's Algorithm) ---------- */

static bool _nlc_dfs_augment(const NLCBipartite* bg, int u,
                              bool* visited, NLCMatching* m) {
    /* Try to find an augmenting path starting from left node u.
     * Uses DFS on the alternating path graph.
     * Returns true if an augmenting path was found. */
    for (int k = 0; k < bg->adj_len[u]; k++) {
        int v = bg->adj[u][k];
        if (visited[v]) continue;
        visited[v] = true;
        /* If v is unmatched, or its match can be reassigned */
        if (m->match_right[v] < 0 ||
            _nlc_dfs_augment(bg, m->match_right[v], visited, m)) {
            m->match_left[u] = v;
            m->match_right[v] = u;
            return true;
        }
    }
    return false;
}

int nlc_matching_maximum_dfs(const NLCBipartite* bg, NLCMatching* m) {
    /* Kuhn-Munkres algorithm for maximum bipartite matching.
     * For each unmatched left node, try to find an augmenting path.
     * Time: O(n_left * m) worst case, where m = |E_bip|.
     * Guarantees maximum matching. Good for small to medium graphs. */
    if (!bg || !m) return 0;
    if (m->n_left != bg->n_left || m->n_right != bg->n_right)
        return 0;

    /* Reset matching */
    for (int i = 0; i < m->n_left; i++)  m->match_left[i] = -1;
    for (int j = 0; j < m->n_right; j++) m->match_right[j] = -1;
    m->size = 0;

    bool* visited = (bool*)malloc((size_t)bg->n_right * sizeof(bool));
    if (!visited) return 0;

    for (int u = 0; u < bg->n_left; u++) {
        memset(visited, 0, (size_t)bg->n_right * sizeof(bool));
        if (_nlc_dfs_augment(bg, u, visited, m))
            m->size++;
    }

    free(visited);
    return m->size;
}

/* ---------- Hopcroft-Karp Algorithm ------------------------- */

int nlc_matching_maximum_hopcroft_karp(const NLCBipartite* bg, NLCMatching* m) {
    /* Hopcroft-Karp algorithm: O(sqrt(V) * E) maximum bipartite matching.
     * Uses BFS to compute distance layers (alternating level graph),
     * then DFS to find multiple vertex-disjoint augmenting paths
     * in each phase. Asymptotically optimal for bipartite matching.
     *
     * Algorithm:
     * 1. BFS from all unmatched left nodes to compute distances
     * 2. DFS to find augmenting paths within the layered graph
     * 3. Repeat until no augmenting path exists
     *
     * Ref: Hopcroft & Karp, SIAM J. Comput. 2, 225-231 (1973) */
    if (!bg || !m) return 0;
    if (m->n_left != bg->n_left || m->n_right != bg->n_right)
        return 0;

    int nL = bg->n_left;
    int nR = bg->n_right;

    /* Reset matching */
    for (int i = 0; i < nL; i++) m->match_left[i] = -1;
    for (int j = 0; j < nR; j++) m->match_right[j] = -1;
    m->size = 0;

    int* dist = (int*)malloc((size_t)nL * sizeof(int));
    int* queue = (int*)malloc((size_t)nL * sizeof(int));
    if (!dist || !queue) { free(dist); free(queue); return 0; }

    /* BFS: compute distance layers */
    /* Use a lambda-like approach with helper functions */
    #define NLC_HK_NIL (-1)

    while (1) {
        /* BFS phase: compute distance from unmatched left nodes */
        int front = 0, rear = 0;
        for (int u = 0; u < nL; u++) {
            if (m->match_left[u] < 0) {
                dist[u] = 0;
                queue[rear++] = u;
            } else {
                dist[u] = -1;
            }
        }

        bool found_augmenting = false;

        /* BFS to build layered graph */
        while (front < rear) {
            int u = queue[front++];
            for (int k = 0; k < bg->adj_len[u]; k++) {
                int v = bg->adj[u][k];
                int u2 = m->match_right[v];
                if (u2 >= 0 && dist[u2] < 0) {
                    dist[u2] = dist[u] + 1;
                    queue[rear++] = u2;
                } else if (u2 < 0) {
                    found_augmenting = true;
                }
            }
        }

        if (!found_augmenting) break;

        /* DFS phase: find augmenting paths using distance labels */
        bool* visited = (bool*)calloc((size_t)nR, sizeof(bool));
        if (!visited) break;

        for (int u = 0; u < nL; u++) {
            if (m->match_left[u] < 0) {
                /* Try to find augmenting path from u */
                /* Simplified DFS using the dist layers */
                int stack[256];
                int stack_top = 0;
                int* prev_r = (int*)malloc((size_t)nR * sizeof(int));
                if (!prev_r) { free(visited); break; }
                for (int j = 0; j < nR; j++) prev_r[j] = -1;

                stack[stack_top++] = u;
                int found_v = -1;

                while (stack_top > 0 && found_v < 0) {
                    int cur = stack[stack_top - 1];
                    bool advanced = false;
                    for (int k = 0; k < bg->adj_len[cur] && !advanced; k++) {
                        int v = bg->adj[cur][k];
                        if (visited[v]) continue;
                        if (m->match_right[v] < 0) {
                            /* Found augmenting path */
                            found_v = v;
                            prev_r[v] = cur;
                            break;
                        }
                        int next_u = m->match_right[v];
                        if (next_u >= 0 && dist[next_u] == dist[cur] + 1) {
                            visited[v] = true;
                            prev_r[v] = cur;
                            stack[stack_top++] = next_u;
                            advanced = true;
                        }
                    }
                    if (!advanced && found_v < 0) stack_top--;
                }

                if (found_v >= 0) {
                    /* Augment along the path */
                    int v = found_v;
                    while (v >= 0) {
                        int cur = prev_r[v];
                        int prev_v = m->match_left[cur];
                        m->match_left[cur] = v;
                        m->match_right[v] = cur;
                        v = prev_v;
                    }
                    m->size++;
                }
                free(prev_r);
            }
        }
        free(visited);
    }

    free(dist);
    free(queue);
    return m->size;
}

/* ---------- Maximum Matching Verification ------------------- */

bool nlc_matching_is_maximum(const NLCMatching* m, const NLCBipartite* bg) {
    /* Verify that a matching is maximum by checking if there
     * exists an augmenting path. Uses BFS to find any augmenting
     * path from an unmatched left node. If none found, matching
     * is maximum (by Berge's theorem).
     * O(n_left + m) time. */
    if (!m || !bg) return false;
    if (!nlc_matching_is_valid(m, bg)) return false;

    /* BFS from all unmatched left nodes */
    int* queue = (int*)malloc((size_t)(bg->n_left + bg->n_right) * sizeof(int));
    bool* visited = (bool*)calloc((size_t)bg->n_right, sizeof(bool));
    if (!queue || !visited) { free(queue); free(visited); return false; }

    int front = 0, rear = 0;
    /* Enqueue all unmatched left nodes */
    for (int u = 0; u < bg->n_left; u++) {
        if (m->match_left[u] < 0)
            queue[rear++] = u;
    }

    while (front < rear) {
        int u = queue[front++];
        if (u < bg->n_left) {
            /* u is a left node: explore unmatched edges */
            for (int k = 0; k < bg->adj_len[u]; k++) {
                int v = bg->adj[u][k];
                if (!visited[v] && m->match_left[u] != v) {
                    visited[v] = true;
                    queue[rear++] = v + bg->n_left; /* encode right node */
                }
            }
        } else {
            /* u is a right node: follow matched edge back */
            int v = u - bg->n_left;
            int matched_u = m->match_right[v];
            if (matched_u < 0) {
                /* Found unmatched right node -> augmenting path exists */
                free(queue); free(visited);
                return false;
            }
            queue[rear++] = matched_u;
        }
    }

    free(queue);
    free(visited);
    return true;
}

/* ---------- Minimum Vertex Cover (Konig's Theorem) ---------- */

int* nlc_matching_vertex_cover_min(const NLCBipartite* bg, const NLCMatching* m) {
    /* Konig's Theorem: In a bipartite graph, the size of a
     * minimum vertex cover equals the size of a maximum matching.
     *
     * Construct minimum vertex cover from maximum matching:
     * 1. Start from unmatched left nodes, follow alternating paths
     *    (unmatched L->R, matched R->L)
     * 2. Vertex cover = (unreachable left nodes) U (reachable right nodes)
     *
     * Returns array of length 2 where:
     *   cover[0] = number of left vertices in cover
     *   cover[1] = number of right vertices in cover
     * Caller must free. Returns NULL on error. */
    if (!bg || !m || !nlc_matching_is_valid(m, bg)) return NULL;

    int* cover = (int*)calloc(2, sizeof(int));
    if (!cover) return NULL;

    /* BFS to find alternating reachable vertices */
    bool* left_visited  = (bool*)calloc((size_t)bg->n_left, sizeof(bool));
    bool* right_visited = (bool*)calloc((size_t)bg->n_right, sizeof(bool));
    if (!left_visited || !right_visited) {
        free(cover); free(left_visited); free(right_visited);
        return NULL;
    }

    int* queue = (int*)malloc((size_t)(bg->n_left + bg->n_right) * sizeof(int));
    if (!queue) {
        free(cover); free(left_visited); free(right_visited);
        return NULL;
    }

    int front = 0, rear = 0;
    /* Start from unmatched left nodes */
    for (int u = 0; u < bg->n_left; u++) {
        if (m->match_left[u] < 0) {
            left_visited[u] = true;
            queue[rear++] = u;
        }
    }

    while (front < rear) {
        int u = queue[front++];
        /* u is a left node: go to all right neighbors except match */
        for (int k = 0; k < bg->adj_len[u]; k++) {
            int v = bg->adj[u][k];
            if (!right_visited[v] && m->match_left[u] != v) {
                right_visited[v] = true;
                queue[rear++] = v + bg->n_left; /* encode as right node */
            }
        }
        /* Check if this was a right node following matched edge */
        if (u >= bg->n_left) {
            int v = u - bg->n_left;
            int matched_u = m->match_right[v];
            if (matched_u >= 0 && !left_visited[matched_u]) {
                left_visited[matched_u] = true;
                queue[rear++] = matched_u;
            }
        }
    }

    /* Vertex cover: unvisited left + visited right */
    for (int u = 0; u < bg->n_left; u++)
        if (!left_visited[u]) cover[0]++;
    for (int v = 0; v < bg->n_right; v++)
        if (right_visited[v]) cover[1]++;

    free(queue);
    free(left_visited);
    free(right_visited);
    return cover;
}
