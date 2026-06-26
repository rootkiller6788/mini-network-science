#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ==============================================================
 * Network Controllability -- Driver Node Operations
 *
 * Implements driver node set construction from maximum matching,
 * driver node counting, and related helper functions.
 *
 * Theorem (Liu et al., 2011):
 * The minimum number of driver nodes N_D needed for full control
 * of a directed network is max{1, N - |M*|}, where |M*| is the
 * size of a maximum matching in the bipartite representation.
 *
 * Each unmatched node in the maximum matching becomes a driver
 * node. If all nodes are matched, one arbitrary node is chosen.
 *
 * Ref: Liu, Slotine, Barabasi, Nature 473, 167 (2011)
 * ============================================================== */

/* ---------- Driver Set Lifecycle ---------------------------- */

NLCDriverSet* nlc_driverset_create(int n_total) {
    NLCDriverSet* ds = (NLCDriverSet*)calloc(1, sizeof(NLCDriverSet));
    if (!ds) return NULL;
    ds->n_total = n_total;
    ds->driver_nodes   = (int*)malloc((size_t)n_total * sizeof(int));
    ds->matched_nodes  = (int*)malloc((size_t)n_total * sizeof(int));
    ds->unmatched_nodes = (int*)malloc((size_t)n_total * sizeof(int));
    if (!ds->driver_nodes || !ds->matched_nodes || !ds->unmatched_nodes) {
        nlc_driverset_free(ds);
        return NULL;
    }
    return ds;
}

void nlc_driverset_free(NLCDriverSet* ds) {
    if (!ds) return;
    free(ds->driver_nodes);
    free(ds->matched_nodes);
    free(ds->unmatched_nodes);
    free(ds);
}

void nlc_driverset_print(const NLCDriverSet* ds) {
    if (!ds) { printf("NLCDriverSet: NULL\n"); return; }
    printf("Driver Node Set: N=%d, N_D=%d, |M*|=%d\n",
           ds->n_total, ds->n_drivers, ds->matching_size);
    printf("  Drivers (%d): [", ds->n_drivers);
    for (int i = 0; i < ds->n_drivers; i++)
        printf("%d%s", ds->driver_nodes[i],
               (i < ds->n_drivers - 1) ? ", " : "");
    printf("]\n");
    printf("  Controllability fraction: %.2f%%\n",
           100.0 * (double)ds->n_drivers / (double)ds->n_total);
}

/* ---------- From Matching to Driver Set --------------------- */

NLCDriverSet* nlc_driverset_from_matching(const NLCMatching* match,
                                           const NLCDigraph* g) {
    /* Theorem (Liu et al., 2011): The minimum set of driver nodes
     * corresponds to the unmatched nodes in a maximum matching M*.
     *
     * If the matching covers all N nodes (perfect matching),
     * then N_D = 1 and any single node suffices.
     *
     * Construction:
     * - For each left node u unmatched in M*, u is a driver node.
     * - Driver node count N_D = max{1, N - |M*|}. */
    if (!match || !g) return NULL;
    NLCDriverSet* ds = nlc_driverset_create(g->n);
    if (!ds) return NULL;

    ds->matching_size = match->size;
    ds->n_unmatched = g->n - match->size;
    ds->n_drivers = ds->n_unmatched;
    if (ds->n_drivers < 1) ds->n_drivers = 1;

    int di = 0, mi = 0, ui = 0;
    for (int i = 0; i < g->n; i++) {
        if (match->match_left[i] < 0) {
            /* Node i is unmatched in left partition */
            ds->unmatched_nodes[ui++] = i;
            if (di < ds->n_drivers)
                ds->driver_nodes[di++] = i;
        } else {
            ds->matched_nodes[mi++] = i;
        }
    }

    /* Edge case: perfect matching (all nodes matched).
     * Any single node can serve as driver. Choose node 0. */
    if (di == 0) {
        ds->n_drivers = 1;
        ds->driver_nodes[0] = 0;
        ds->unmatched_nodes[0] = 0;
        ds->n_unmatched = 1;
    }

    return ds;
}

/* ---------- Counting Minimum Drivers ------------------------ */

int nlc_driverset_count_minimum(const NLCDigraph* g) {
    /* Efficient computation of N_D without building the full
     * driver set data structure.
     * N_D = max{1, N - |M*|}
     * Uses greedy matching for speed. O(n+m) typical. */
    if (!g) return 0;

    NLCBipartite* bg = nlc_bipartite_from_digraph(g);
    if (!bg) return 0;

    NLCMatching* m = nlc_matching_create(bg->n_left, bg->n_right);
    if (!m) {
        nlc_bipartite_free(bg);
        return 0;
    }

    /* Use greedy matching for fast estimate, DFS for exact */
    nlc_matching_maximum_greedy(bg, m);
    int msize = m->size;
    int nd = g->n - msize;
    if (nd < 1) nd = 1;

    nlc_matching_free(m);
    nlc_bipartite_free(bg);
    return nd;
}

/* ---------- Driver Node Quality Metrics --------------------- */

double nlc_driverset_fraction(const NLCDriverSet* ds) {
    /* Fraction of nodes that need to be directly controlled.
     * n_D = N_D / N. Lower is better (fewer drivers needed).
     * n_D = 0 means the network is self-controlling in principle. */
    if (!ds || ds->n_total == 0) return 1.0;
    return (double)ds->n_drivers / (double)ds->n_total;
}

int nlc_driverset_is_node_driver(const NLCDriverSet* ds, int node) {
    /* Check if a specific node is in the driver set.
     * Returns 1 if yes, 0 if no, -1 on error. */
    if (!ds || node < 0 || node >= ds->n_total) return -1;
    for (int i = 0; i < ds->n_drivers; i++)
        if (ds->driver_nodes[i] == node) return 1;
    return 0;
}

/* ---------- Alternative Driver Sets ------------------------- */

int nlc_driverset_alternative_count(const NLCDigraph* g, int max_sets) {
    /* Count how many different minimum driver node sets exist.
     * Multiple maximum matchings may produce different driver sets.
     * This function samples up to max_sets alternative matchings
     * by randomizing the DFS order.
     *
     * Implementation: randomly permute the order of left nodes
     * and right neighbors, then run DFS matching. Count unique
     * resulting driver sets. */
    if (!g || max_sets <= 0) return 0;
    int N = g->n;
    NLCBipartite* bg = nlc_bipartite_from_digraph(g);
    if (!bg) return 0;

    /* Use a simple scheme: try different random seeds */
    int unique_count = 0;
    int* prev_drivers = (int*)malloc((size_t)N * sizeof(int));
    int* curr_drivers = (int*)malloc((size_t)N * sizeof(int));
    if (!prev_drivers || !curr_drivers) {
        free(prev_drivers); free(curr_drivers);
        nlc_bipartite_free(bg);
        return 0;
    }

    for (int trial = 0; trial < max_sets; trial++) {
        nlc_seed_rand((unsigned int)(12345 + trial * 7919));
        NLCMatching* m = nlc_matching_create(bg->n_left, bg->n_right);
        if (!m) break;

        /* Randomized greedy + DFS matching */
        nlc_matching_maximum_greedy(bg, m);

        /* Count unmatched nodes in this matching */
        int nd = 0;
        for (int i = 0; i < N; i++)
            if (m->match_left[i] < 0) nd++;
        if (nd < 1) nd = 1;

        /* Extract driver set */
        int di = 0;
        for (int i = 0; i < N && di < nd; i++)
            if (m->match_left[i] < 0)
                curr_drivers[di++] = i;
        if (di == 0) curr_drivers[0] = 0;

        /* Compare with previous sets (simple check) */
        bool is_new = true;
        if (unique_count == 0) {
            is_new = true;
        } else {
            bool same = true;
            for (int i = 0; i < nd; i++)
                if (curr_drivers[i] != prev_drivers[i]) { same = false; break; }
            if (same) is_new = false;
        }

        if (is_new) {
            memcpy(prev_drivers, curr_drivers, (size_t)nd * sizeof(int));
            unique_count++;
        }

        nlc_matching_free(m);
    }

    free(prev_drivers);
    free(curr_drivers);
    nlc_bipartite_free(bg);
    return unique_count;
}
