/**
 * @file erdos_renyi_gen.c
 * @brief Erd?s?R?nyi Random Graph Generation ? G(n,p) and G(n,M) models
 *
 * Implements the two canonical Erd?s?R?nyi random graph models:
 *
 *  G(n, p): Each of the N = n(n-1)/2 possible edges is included
 *           independently with probability p. The probability of
 *           obtaining a specific graph G with m edges is:
 *             P(G) = p^m ? (1-p)^{N-m}
 *
 *  G(n, M): Exactly M edges are chosen uniformly at random from the
 *           N possible edges. Every graph with exactly M edges has
 *           equal probability:
 *             P(G) = 1 / C(N, M)
 *
 * Reference: Erd?s & R?nyi, Publ. Math. Debrecen 6, 290-297 (1959)
 * Reference: Bollob?s, Random Graphs (2nd ed., 2001), ?2.1
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "erdos_renyi.h"

/*
 * ==========================================================================
 * Internal: Simple PRNG (Xorshift64*)
 *
 * We use Xorshift64* (Vigna, 2016) for fast, reproducible random numbers.
 * This avoids platform-dependent rand() behavior and provides good
 * statistical quality for random graph generation.
 * ==========================================================================
 */

/**
 * Xorshift64* ? a fast, high-quality 64-bit PRNG.
 *
 * Reference: S. Vigna, "An experimental exploration of Marsaglia's xorshift
 * generators, scrambled" (2016), ACM Trans. Math. Softw.
 *
 * Period: 2^64 - 1
 * State: 64-bit seed, non-zero
 */
static uint64_t xorshift64_next(uint64_t *state) {
    uint64_t x = *state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    /* Multiply by a constant to improve higher-bit randomness */
    return x * 0x2545F4914F6CDD1DULL;
}

/**
 * Generate a uniform double in [0, 1) from xorshift64*.
 */
static double xorshift64_double(uint64_t *state) {
    /* Generate 53-bit random integer for full double precision mantissa */
    uint64_t bits = xorshift64_next(state);
    return (bits >> 11) * 0x1.0p-53;  /* divide by 2^53 */
}

/*
 * ==========================================================================
 * Graph Memory Management
 * ==========================================================================
 */

erdos_renyi_graph_t *er_alloc(int n, uint64_t seed) {
    if (n <= 0) return NULL;

    erdos_renyi_graph_t *g = (erdos_renyi_graph_t *)calloc(1, sizeof(erdos_renyi_graph_t));
    if (!g) return NULL;

    g->n = n;
    g->m = 0;
    g->p = -1.0;
    g->target_m = -1;
    g->seed = (seed == 0) ? (uint64_t)time(NULL) : seed;
    g->degree_computed = false;

    /* Allocate n ? n adjacency matrix */
    g->adj = (int8_t **)malloc((size_t)n * sizeof(int8_t *));
    if (!g->adj) { free(g); return NULL; }

    for (int i = 0; i < n; i++) {
        g->adj[i] = (int8_t *)calloc((size_t)n, sizeof(int8_t));
        if (!g->adj[i]) {
            for (int j = 0; j < i; j++) free(g->adj[j]);
            free(g->adj);
            free(g);
            return NULL;
        }
    }

    /* Allocate degree array (computed lazily) */
    g->degree = (int *)calloc((size_t)n, sizeof(int));
    if (!g->degree) {
        for (int i = 0; i < n; i++) free(g->adj[i]);
        free(g->adj);
        free(g);
        return NULL;
    }

    return g;
}

void er_free(erdos_renyi_graph_t *g) {
    if (!g) return;
    if (g->adj) {
        for (int i = 0; i < g->n; i++) {
            free(g->adj[i]);
        }
        free(g->adj);
    }
    free(g->degree);
    free(g);
}

erdos_renyi_graph_t *er_clone(const erdos_renyi_graph_t *src) {
    if (!src) return NULL;

    erdos_renyi_graph_t *dst = er_alloc(src->n, src->seed);
    if (!dst) return NULL;

    dst->p = src->p;
    dst->m = src->m;
    dst->target_m = src->target_m;

    for (int i = 0; i < src->n; i++) {
        memcpy(dst->adj[i], src->adj[i], (size_t)src->n * sizeof(int8_t));
    }

    if (src->degree_computed) {
        memcpy(dst->degree, src->degree, (size_t)src->n * sizeof(int));
        dst->degree_computed = true;
    }

    return dst;
}

erdos_renyi_graph_t *er_complement(const erdos_renyi_graph_t *g) {
    if (!g) return NULL;

    erdos_renyi_graph_t *comp = er_alloc(g->n, g->seed ^ 0xDEADBEEF);
    if (!comp) return NULL;

    int total_possible = g->n * (g->n - 1) / 2;
    for (int i = 0; i < g->n; i++) {
        for (int j = i + 1; j < g->n; j++) {
            if (g->adj[i][j] == 0) {
                comp->adj[i][j] = 1;
                comp->adj[j][i] = 1;
                comp->m++;
            }
        }
    }
    comp->p = 1.0 - g->p;
    comp->target_m = total_possible - g->m;

    return comp;
}

/*
 * ==========================================================================
 * G(n, p) Generation
 * ==========================================================================
 */

void er_generate_gnp(erdos_renyi_graph_t *g, double p) {
    if (!g || p < 0.0 || p > 1.0) return;

    /* Reset adjacency matrix */
    for (int i = 0; i < g->n; i++) {
        memset(g->adj[i], 0, (size_t)g->n * sizeof(int8_t));
    }
    g->m = 0;
    g->p = p;
    g->target_m = -1;
    g->degree_computed = false;

    uint64_t state = g->seed;

    /* 
     * For each unordered pair (i, j) with i < j, sample a Bernoulli(p)
     * random variable and set the edge if successful.
     *
     * This is the canonical G(n,p) generation procedure.
     *
     * Expected number of edges: E[m] = p ? n(n-1)/2
     * Expected degree:         E[k_i] = p(n-1)
     *
     * Knowledge point: Independent Bernoulli trials over edge set
     * produces the G(n,p) ensemble (Erd?s?R?nyi 1959).
     */
    for (int i = 0; i < g->n; i++) {
        for (int j = i + 1; j < g->n; j++) {
            double u = xorshift64_double(&state);
            if (u < p) {
                g->adj[i][j] = 1;
                g->adj[j][i] = 1;
                g->m++;
            }
        }
    }
    /* Note: state updated by xorshift64, seed preserved for reproducibility */
}

/*
 * ==========================================================================
 * G(n, M) Generation ? Fisher-Yates Edge Sampling
 * ==========================================================================
 */

/**
 * Enumerate all possible (i,j) edge indices and perform Fisher-Yates shuffle
 * to select exactly M edges without replacement.
 *
 * The total number of possible edges is N = n(n-1)/2.
 * We create an array of length N mapping linear index k ? edge (i,j),
 * then use partial Fisher-Yates to select the first M entries.
 *
 * Knowledge point: G(n,M) model ? uniform sampling over graphs with
 * exactly M edges. Fisher-Yates guarantees uniform distribution.
 */
void er_generate_gnm(erdos_renyi_graph_t *g, int M) {
    if (!g || M < 0) return;

    int N = g->n * (g->n - 1) / 2;
    if (M > N) return;

    /* Reset adjacency matrix */
    for (int i = 0; i < g->n; i++) {
        memset(g->adj[i], 0, (size_t)g->n * sizeof(int8_t));
    }
    g->m = 0;
    g->p = -1.0;
    g->target_m = M;
    g->degree_computed = false;

    if (M == 0) return;

    uint64_t state = g->seed;

    /* 
     * Build edge index mapping: for each unordered pair (i,j),
     * idx[k] = i * n + j encodes the edge.
     * We store encoded pairs in an array for Fisher-Yates shuffle.
     */
    int *edge_enc = (int *)malloc((size_t)N * sizeof(int));
    if (!edge_enc) return;

    int k = 0;
    for (int i = 0; i < g->n; i++) {
        for (int j = i + 1; j < g->n; j++) {
            edge_enc[k++] = i * g->n + j;  /* encode: i*n + j, with i < j */
        }
    }

    /* 
     * Partial Fisher-Yates shuffle: for t from 0 to M-1,
     * swap edge_enc[t] with edge_enc[t + random(N-t)].
     * This selects M distinct edges uniformly.
     *
     * Knowledge point (L5): Fisher-Yates algorithm produces uniform
     * random permutations and uniform random subsets.
     */
    for (int t = 0; t < M; t++) {
        int r = t + (int)(xorshift64_double(&state) * (N - t));
        if (r >= N) r = N - 1;

        int tmp = edge_enc[t];
        edge_enc[t] = edge_enc[r];
        edge_enc[r] = tmp;
    }

    /* Add the first M edges to the graph */
    for (int t = 0; t < M; t++) {
        int enc = edge_enc[t];
        int i = enc / g->n;
        int j = enc % g->n;
        g->adj[i][j] = 1;
        g->adj[j][i] = 1;
    }
    g->m = M;

    free(edge_enc);
}

/*
 * ==========================================================================
 * Degree Computation
 * ==========================================================================
 */

void er_compute_degrees(erdos_renyi_graph_t *g) {
    if (!g) return;
    if (g->degree_computed) return;

    memset(g->degree, 0, (size_t)g->n * sizeof(int));

    for (int i = 0; i < g->n; i++) {
        for (int j = 0; j < g->n; j++) {
            g->degree[i] += g->adj[i][j];
        }
    }
    g->degree_computed = true;
}

int er_count_edges(const erdos_renyi_graph_t *g) {
    if (!g) return 0;

    int count = 0;
    for (int i = 0; i < g->n; i++) {
        for (int j = i + 1; j < g->n; j++) {
            count += g->adj[i][j];
        }
    }
    return count;
}

void er_get_edgelist(const erdos_renyi_graph_t *g, int **u, int **v, int *nedges) {
    if (!g || !u || !v || !nedges) return;

    *u = NULL;
    *v = NULL;
    *nedges = 0;

    int m = er_count_edges(g);
    if (m == 0) return;

    *u = (int *)malloc((size_t)m * sizeof(int));
    *v = (int *)malloc((size_t)m * sizeof(int));
    if (!*u || !*v) {
        free(*u);
        free(*v);
        *u = NULL;
        *v = NULL;
        return;
    }

    int idx = 0;
    for (int i = 0; i < g->n; i++) {
        for (int j = i + 1; j < g->n; j++) {
            if (g->adj[i][j]) {
                (*u)[idx] = i;
                (*v)[idx] = j;
                idx++;
            }
        }
    }
    *nedges = m;
}

void er_adjlist_build(const erdos_renyi_graph_t *g, int ***neighbors, int **degs) {
    if (!g || !neighbors || !degs) return;

    int n = g->n;
    *degs = (int *)calloc((size_t)n, sizeof(int));
    *neighbors = (int **)malloc((size_t)n * sizeof(int *));

    if (!*degs || !*neighbors) {
        free(*degs);
        free(*neighbors);
        *degs = NULL;
        *neighbors = NULL;
        return;
    }

    /* First pass: count degrees */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (g->adj[i][j]) (*degs)[i]++;
        }
    }

    /* Allocate neighbor arrays and fill */
    for (int i = 0; i < n; i++) {
        if ((*degs)[i] > 0) {
            (*neighbors)[i] = (int *)malloc((size_t)(*degs)[i] * sizeof(int));
            if (!(*neighbors)[i]) {
                for (int k = 0; k < i; k++) free((*neighbors)[k]);
                free(*neighbors);
                free(*degs);
                *neighbors = NULL;
                *degs = NULL;
                return;
            }
            int pos = 0;
            for (int j = 0; j < n; j++) {
                if (g->adj[i][j]) {
                    (*neighbors)[i][pos++] = j;
                }
            }
        } else {
            (*neighbors)[i] = NULL;
        }
    }
}

/*
 * ==========================================================================
 * Utility
 * ==========================================================================
 */

void er_print_summary(const erdos_renyi_graph_t *g) {
    if (!g) {
        printf("Graph: (null)\n");
        return;
    }

    printf("=== Erd?s?R?nyi Random Graph ===\n");
    printf("Vertices:  n = %d\n", g->n);
    printf("Edges:     m = %d\n", g->m);
    if (g->p >= 0.0) {
        printf("Model:     G(n, p) with p = %.6f\n", g->p);
        double expected = g->p * g->n * (g->n - 1) / 2.0;
        printf("Expected:  E[m] = %.2f / %d (ratio = %.4f)\n",
               expected, g->n * (g->n - 1) / 2,
               (expected > 0) ? g->m / expected : 0.0);
    } else {
        printf("Model:     G(n, M) with M = %d / %d\n",
               g->target_m, g->n * (g->n - 1) / 2);
    }
    printf("Density:   %.6f (m / N)\n",
           (g->n > 1) ? 2.0 * g->m / (g->n * (g->n - 1.0)) : 0.0);
    if (g->degree_computed) {
        int mind = g->n, maxd = 0;
        double sum = 0;
        for (int i = 0; i < g->n; i++) {
            if (g->degree[i] < mind) mind = g->degree[i];
            if (g->degree[i] > maxd) maxd = g->degree[i];
            sum += g->degree[i];
        }
        printf("Degree:    min=%d, max=%d, mean=%.2f\n",
               mind, maxd, sum / g->n);
    }
    printf("Seed:      %llu\n", (unsigned long long)g->seed);
    printf("==================================\n");
}
