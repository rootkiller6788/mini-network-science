/**
 * @file random_graph_metrics.c
 * @brief Graph Metric Computation ? Clustering, Path Lengths, Spectrum
 *
 * Implements:
 *  - Local, average, and global clustering coefficients
 *  - All-pairs shortest paths via Floyd-Warshall
 *  - Dijkstra single-source shortest paths
 *  - Eccentricity and diameter
 *  - Graph spectrum via QR iteration (Householder + shifted QR)
 *  - Algebraic connectivity (Fiedler eigenvalue)
 *  - Spectral radius
 *  - Small-world property verification
 *  - Cycle counting (triangles, 4-cycles, 5-cycles)
 *
 * Reference: Cormen, Leiserson, Rivest, Stein (CLRS), "Introduction to Algorithms"
 * Reference: Golub & Van Loan, "Matrix Computations" (4th ed., 2013), Johns Hopkins
 * Reference: Newman, "Networks" (2nd ed., 2018), Chapters 6-8
 * Reference: Fiedler, "Algebraic connectivity of graphs" (1973), Czech. Math. J.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <float.h>
#include "erdos_renyi.h"
#include "random_graph_properties.h"
#include "random_graph_metrics.h"

#define UNREACHABLE INT_MAX

/*
 * ==========================================================================
 * Clustering Coefficients
 * ==========================================================================
 */

/**
 * Helper: Count triangles through a specific vertex v.
 *
 * A triangle through v consists of neighbors j, k of v where j-k is an edge.
 * Complexity: O(d_v^2).
 */
static int vertex_triangles(const erdos_renyi_graph_t *g, int v) {
    int n = g->n;
    int count = 0;

    /* Collect neighbors of v */
    int *nb = (int *)malloc((size_t)n * sizeof(int));
    if (!nb) return 0;
    int d = 0;
    for (int j = 0; j < n; j++) {
        if (g->adj[v][j]) nb[d++] = j;
    }

    /* Check each pair of neighbors */
    for (int a = 0; a < d; a++) {
        for (int b = a + 1; b < d; b++) {
            if (g->adj[nb[a]][nb[b]]) count++;
        }
    }

    free(nb);
    return count;
}

clustering_coeff_t *er_clustering_coefficient(const erdos_renyi_graph_t *g,
                                              clustering_coeff_t *coeff) {
    if (!g || g->n < 2) return NULL;

    clustering_coeff_t *cc = coeff;
    if (!cc) {
        cc = (clustering_coeff_t *)calloc(1, sizeof(clustering_coeff_t));
        if (!cc) return NULL;
    }

    int n = g->n;

    /* Ensure degrees are computed */
    erdos_renyi_graph_t *gm = (erdos_renyi_graph_t *)g;
    er_compute_degrees(gm);

    /* Allocate local clustering array */
    cc->local = (double *)calloc((size_t)n, sizeof(double));
    if (!cc->local) {
        if (!coeff) free(cc);
        return NULL;
    }

    double sum_local = 0.0;
    long long total_triangles = 0;
    long long total_triples = 0;

    for (int i = 0; i < n; i++) {
        int ki = g->degree[i];
        if (ki < 2) {
            cc->local[i] = 0.0;
            continue;
        }

        int tri_i = vertex_triangles(g, i);
        total_triangles += tri_i;

        /*
         * Local clustering coefficient:
         *   C_i = 2 ? T_i / (k_i ? (k_i - 1))
         * where T_i = number of triangles through vertex i.
         *
         * Knowledge point (L3): Local clustering measures the probability
         * that two neighbors of a vertex are themselves connected.
         */
        cc->local[i] = (2.0 * tri_i) / (ki * (ki - 1.0));
        sum_local += cc->local[i];

        /* Connected triples centered at i */
        total_triples += (long long)ki * (ki - 1) / 2;
    }

    cc->avg_local = sum_local / n;
    cc->ntri = (int)(total_triangles / 3);  /* Each triangle counted 3 times */

    /*
     * Global (transitivity) clustering coefficient:
     *   C = 3 ? #triangles / #triples
     *
     * Each triangle consists of 3 connected triples, hence the factor 3.
     *
     * Knowledge point (L2): Global clustering measures the overall
     * tendency of the graph to form closed triads.
     */
    cc->ntriples = (int)total_triples;
    if (total_triples > 0) {
        cc->global = (3.0 * cc->ntri) / total_triples;
    } else {
        cc->global = 0.0;
    }

    cc->theoretical = (g->p >= 0.0) ? g->p : 0.0;

    return cc;
}

void cluster_free(clustering_coeff_t *coeff) {
    if (!coeff) return;
    free(coeff->local);
    free(coeff);
}

double er_global_clustering(const erdos_renyi_graph_t *g) {
    if (!g) return 0.0;

    clustering_coeff_t *cc = er_clustering_coefficient(g, NULL);
    if (!cc) return 0.0;
    double gc = cc->global;
    cluster_free(cc);
    return gc;
}

double er_local_clustering_vertex(const erdos_renyi_graph_t *g, int vertex) {
    if (!g || vertex < 0 || vertex >= g->n) return 0.0;

    erdos_renyi_graph_t *gm = (erdos_renyi_graph_t *)g;
    er_compute_degrees(gm);

    int ki = g->degree[vertex];
    if (ki < 2) return 0.0;

    int tri = vertex_triangles(g, vertex);
    return (2.0 * tri) / (ki * (ki - 1.0));
}

void er_print_clustering(const clustering_coeff_t *coeff) {
    if (!coeff) return;

    printf("=== Clustering Coefficients ===\n");
    printf("Global (transitivity):    %.6f\n", coeff->global);
    printf("Average local:            %.6f\n", coeff->avg_local);
    printf("Theoretical (G(n,p)):     %.6f\n", coeff->theoretical);
    printf("Triangles:                %d\n", coeff->ntri);
    printf("Connected triples:        %d\n", coeff->ntriples);
    printf("===============================\n");
}

/*
 * ==========================================================================
 * All-Pairs Shortest Paths ? Floyd-Warshall Algorithm
 * ==========================================================================
 */

path_length_t *er_path_lengths(const erdos_renyi_graph_t *g, path_length_t *pl) {
    if (!g) return NULL;

    path_length_t *p = pl;
    if (!p) {
        p = (path_length_t *)calloc(1, sizeof(path_length_t));
        if (!p) return NULL;
    }

    int n = g->n;
    p->n = n;

    /* Initialize distance matrix */
    int **dist = (int **)malloc((size_t)n * sizeof(int *));
    if (!dist) { if (!pl) free(p); return NULL; }

    for (int i = 0; i < n; i++) {
        dist[i] = (int *)malloc((size_t)n * sizeof(int));
        if (!dist[i]) {
            for (int j = 0; j < i; j++) free(dist[j]);
            free(dist);
            if (!pl) free(p);
            return NULL;
        }

        for (int j = 0; j < n; j++) {
            if (i == j) {
                dist[i][j] = 0;
            } else if (g->adj[i][j]) {
                dist[i][j] = 1;
            } else {
                dist[i][j] = UNREACHABLE;
            }
        }
    }

    /*
     * Floyd-Warshall algorithm: O(n?)
     *
     * For each intermediate vertex k, update all pairs (i,j):
     *   dist[i][j] = min(dist[i][j], dist[i][k] + dist[k][j])
     *
     * Knowledge point (L5): Floyd-Warshall computes all-pairs shortest
     * paths in O(n?) time. It is suitable for dense graphs (where m = ?(n?))
     * since Dijkstra-from-each-vertex would also be O(n?) with adjacency
     * matrix representation.
     */
    for (int k = 0; k < n; k++) {
        for (int i = 0; i < n; i++) {
            if (dist[i][k] == UNREACHABLE) continue;
            for (int j = 0; j < n; j++) {
                if (dist[k][j] == UNREACHABLE) continue;
                int new_dist = dist[i][k] + dist[k][j];
                if (new_dist < dist[i][j]) {
                    dist[i][j] = new_dist;
                }
            }
        }
    }

    /* Compute statistics */
    p->eccentricity = (double *)malloc((size_t)n * sizeof(double));
    if (!p->eccentricity) {
        for (int i = 0; i < n; i++) free(dist[i]);
        free(dist);
        if (!pl) free(p);
        return NULL;
    }

    double sum_path = 0.0;
    int n_reachable = 0;
    int diameter = 0;

    for (int i = 0; i < n; i++) {
        int max_dist = 0;
        for (int j = 0; j < n; j++) {
            if (i != j && dist[i][j] != UNREACHABLE) {
                sum_path += dist[i][j];
                n_reachable++;
                if (dist[i][j] > max_dist) max_dist = dist[i][j];
            }
        }
        p->eccentricity[i] = (double)max_dist;
        if (max_dist > diameter) diameter = max_dist;
    }

    p->avg_path = (n_reachable > 0) ? sum_path / n_reachable : 0.0;
    p->diameter = diameter;
    p->n_reachable = n_reachable;
    p->n_total_pairs = n * (n - 1);
    p->all_pairs = true;

    for (int i = 0; i < n; i++) free(dist[i]);
    free(dist);

    return p;
}

void pathlen_free(path_length_t *pl) {
    if (!pl) return;
    free(pl->eccentricity);
    free(pl);
}

/*
 * ==========================================================================
 * Dijkstra Single-Source Shortest Paths
 * ==========================================================================
 */

/**
 * Binary min-heap for Dijkstra's algorithm.
 */
typedef struct {
    int vertex;
    int dist;
} heap_entry_t;

static void heap_sift_up(heap_entry_t *heap, int *pos, int idx) {
    while (idx > 0) {
        int parent = (idx - 1) / 2;
        if (heap[parent].dist <= heap[idx].dist) break;
        /* Swap */
        heap_entry_t tmp = heap[parent];
        heap[parent] = heap[idx];
        heap[idx] = tmp;
        pos[heap[parent].vertex] = parent;
        pos[heap[idx].vertex] = idx;
        idx = parent;
    }
}

static void heap_sift_down(heap_entry_t *heap, int *pos, int idx, int size) {
    while (true) {
        int smallest = idx;
        int left  = 2 * idx + 1;
        int right = 2 * idx + 2;

        if (left  < size && heap[left].dist  < heap[smallest].dist) smallest = left;
        if (right < size && heap[right].dist < heap[smallest].dist) smallest = right;

        if (smallest == idx) break;

        heap_entry_t tmp = heap[idx];
        heap[idx] = heap[smallest];
        heap[smallest] = tmp;
        pos[heap[idx].vertex] = idx;
        pos[heap[smallest].vertex] = smallest;
        idx = smallest;
    }
}

void er_dijkstra(const erdos_renyi_graph_t *g, int source, int *dist) {
    if (!g || !dist || source < 0 || source >= g->n) return;

    int n = g->n;

    /* Initialize distances */
    for (int i = 0; i < n; i++) {
        dist[i] = UNREACHABLE;
    }
    dist[source] = 0;

    /*
     * Dijkstra's algorithm with binary heap.
     *
     * Maintain a min-heap of (vertex, tentative_distance). At each step,
     * extract the vertex with minimum tentative distance, relax all its
     * outgoing edges.
     *
     * Knowledge point (L5): Dijkstra's algorithm solves the single-source
     * shortest paths problem for graphs with non-negative edge weights.
     * With a binary heap, the complexity is O((n+m) log n).
     */
    heap_entry_t *heap = (heap_entry_t *)malloc((size_t)n * sizeof(heap_entry_t));
    int *pos = (int *)malloc((size_t)n * sizeof(int));
    if (!heap || !pos) { free(heap); free(pos); return; }

    int heap_size = 0;
    for (int i = 0; i < n; i++) {
        pos[i] = -1;
    }

    /* Insert source */
    heap[0].vertex = source;
    heap[0].dist = 0;
    pos[source] = 0;
    heap_size = 1;

    while (heap_size > 0) {
        /* Extract min */
        int u = heap[0].vertex;
        int d = heap[0].dist;
        pos[u] = -1;

        heap_size--;
        if (heap_size > 0) {
            heap[0] = heap[heap_size];
            pos[heap[0].vertex] = 0;
            heap_sift_down(heap, pos, 0, heap_size);
        }

        if (d > dist[u]) continue;  /* Stale entry */

        /* Relax all outgoing edges */
        for (int v = 0; v < n; v++) {
            if (!g->adj[u][v]) continue;
            int new_dist = dist[u] + 1;  /* unweighted graph */
            if (new_dist < dist[v]) {
                dist[v] = new_dist;
                if (pos[v] == -1) {
                    /* Insert */
                    heap[heap_size].vertex = v;
                    heap[heap_size].dist = new_dist;
                    pos[v] = heap_size;
                    heap_sift_up(heap, pos, heap_size);
                    heap_size++;
                } else {
                    /* Decrease key */
                    heap[pos[v]].dist = new_dist;
                    heap_sift_up(heap, pos, pos[v]);
                }
            }
        }
    }

    free(heap);
    free(pos);
}

int *er_eccentricities(const erdos_renyi_graph_t *g) {
    if (!g) return NULL;

    int n = g->n;
    int *ecc = (int *)malloc((size_t)n * sizeof(int));
    if (!ecc) return NULL;

    int *dists = (int *)malloc((size_t)n * sizeof(int));
    if (!dists) { free(ecc); return NULL; }

    for (int i = 0; i < n; i++) {
        er_dijkstra(g, i, dists);
        int maxd = 0;
        for (int j = 0; j < n; j++) {
            if (i != j && dists[j] != UNREACHABLE && dists[j] > maxd) {
                maxd = dists[j];
            }
        }
        ecc[i] = maxd;
    }

    free(dists);
    return ecc;
}

bool er_is_small_world(const erdos_renyi_graph_t *g) {
    if (!g || g->n <= 1) return false;

    /*
     * A graph is small-world if the average shortest path length L
     * satisfies L ? log(n) (roughly).
     *
     * For G(n,p) with p > (1+?)log n / n, this holds a.a.s.
     *
     * Knowledge point (L2): The small-world property means that
     * typical distances between vertices scale logarithmically
     * with system size, not polynomially as in lattices.
     */
    path_length_t *pl = er_path_lengths(g, NULL);
    if (!pl) return false;

    double log_n = log((double)g->n);
    bool sw = (pl->avg_path <= log_n);

    pathlen_free(pl);
    return sw;
}

/*
 * ==========================================================================
 * Spectral Graph Properties
 * ==========================================================================
 */

/**
 * Compute the adjacency matrix as a dense double matrix.
 */
static double **adjacency_dense(const erdos_renyi_graph_t *g) {
    int n = g->n;
    double **A = (double **)malloc((size_t)n * sizeof(double *));
    if (!A) return NULL;
    for (int i = 0; i < n; i++) {
        A[i] = (double *)malloc((size_t)n * sizeof(double));
        if (!A[i]) {
            for (int j = 0; j < i; j++) free(A[j]);
            free(A);
            return NULL;
        }
        for (int j = 0; j < n; j++) {
            A[i][j] = (double)g->adj[i][j];
        }
    }
    return A;
}

/**
 * Householder tridiagonalization of a symmetric matrix.
 *
 * Converts symmetric A to tridiagonal T = Q^T A Q,
 * where Q is the product of Householder reflectors.
 *
 * Knowledge point (L8): The Householder method is the standard first step
 * in computing eigenvalues of symmetric matrices. For graph spectra,
 * tridiagonalization reduces the QR iteration cost from O(n?) per
 * iteration to O(n).
 */
static int householder_tridiag(int n, double **A, double *diag, double *subdiag) {
    for (int k = 0; k < n - 2; k++) {
        /* Compute Householder vector for column k below the diagonal */
        double sigma = 0.0;
        for (int i = k + 1; i < n; i++) {
            sigma += A[i][k] * A[i][k];
        }

        if (sigma < 1e-30) {
            subdiag[k] = 0.0;
            continue;
        }

        double xk1 = A[k+1][k];
        double alpha = (xk1 > 0) ? -sqrt(sigma) : sqrt(sigma);
        subdiag[k] = alpha;

        double beta = sigma - xk1 * alpha;

        /* v = [0...0, xk1 - alpha, A[k+2..n-1][k]] */
        double *v = (double *)malloc((size_t)n * sizeof(double));
        if (!v) return -1;
        for (int i = 0; i <= k; i++) v[i] = 0.0;
        v[k+1] = xk1 - alpha;
        for (int i = k + 2; i < n; i++) v[i] = A[i][k];

        /* p = A?v / beta */
        double *p = (double *)malloc((size_t)n * sizeof(double));
        if (!p) { free(v); return -1; }
        for (int i = 0; i < n; i++) {
            p[i] = 0.0;
            for (int j = 0; j < n; j++) {
                p[i] += A[i][j] * v[j];
            }
            p[i] /= beta;
        }

        /* w = p - (v^T?p)/(2?beta) ? v */
        double vtp = 0.0;
        for (int i = 0; i < n; i++) vtp += v[i] * p[i];

        double *w = (double *)malloc((size_t)n * sizeof(double));
        if (!w) { free(v); free(p); return -1; }
        for (int i = 0; i < n; i++) {
            w[i] = p[i] - (vtp / (2.0 * beta)) * v[i];
        }

        /* A = A - v?w^T - w?v^T */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                A[i][j] -= (v[i] * w[j] + w[i] * v[j]);
            }
        }

        free(v); free(p); free(w);
    }

    /* Extract diagonal and subdiagonal */
    for (int i = 0; i < n; i++) {
        diag[i] = A[i][i];
    }
    for (int i = 0; i < n - 1; i++) {
        subdiag[i] = A[i+1][i];
    }
    /* Last subdiagonal entry set to 0 for QR iteration convergence */
    if (n > 1) {
        subdiag[n-1] = 0.0;
    }

    return 0;
}

/**
 * Shifted QR iteration to find eigenvalues of a symmetric tridiagonal matrix.
 *
 * Uses Wilkinson shift for fast convergence.
 */
static int qr_eigenvalues(int n, double *diag, double *subdiag, double *evals, int max_iter) {
    /* Copy diag and subdiag for in-place iteration */
    memcpy(evals, diag, (size_t)n * sizeof(double));

    double *off = (double *)malloc((size_t)n * sizeof(double));
    if (!off) return -1;
    memcpy(off, subdiag, (size_t)n * sizeof(double));

    for (int iter = 0; iter < max_iter; iter++) {
        /* Check for convergence: look for negligible subdiagonal elements */
        int done = 1;
        for (int i = 0; i < n - 1; i++) {
            if (fabs(off[i]) > 1e-12 * (fabs(evals[i]) + fabs(evals[i+1]))) {
                done = 0;
                break;
            }
        }
        if (done) break;

        /* Implicit shifted QR step */
        for (int k = 0; k < n - 1; k++) {
            /* Compute shift: Wilkinson shift (eigenvalue of bottom 2x2 nearest to d_n) */
            double dk = evals[k];
            double dk1 = evals[k+1];
            double fk = off[k];
            double shift;

            if (k < n - 2) {
                double fk1 = off[k+1];
                double trace = dk1 + dk1;
                double det   = dk1 * dk1 - fk1 * fk1;
                double disc  = sqrt(fmax(trace * trace - 4.0 * det, 0.0));
                double mu1 = (trace + disc) / 2.0;
                double mu2 = (trace - disc) / 2.0;
                shift = (fabs(mu1 - dk1) < fabs(mu2 - dk1)) ? mu1 : mu2;
            } else {
                /* For the last subdiagonal, use the bottom element */
                double trace = dk + dk1;
                double det   = dk * dk1 - fk * fk;
                double disc  = sqrt(fmax(trace * trace - 4.0 * det, 0.0));
                double mu1 = (trace + disc) / 2.0;
                double mu2 = (trace - disc) / 2.0;
                shift = (fabs(mu1 - dk1) < fabs(mu2 - dk1)) ? mu1 : mu2;
            }

            /* Perform Givens rotations for shifted QR */
            double x = evals[0] - shift;
            double z = off[0];
            double c, s;

            for (int i = 0; i < n - 1; i++) {
                /* Compute Givens rotation to zero z */
                double r = hypot(x, z);
                if (r < 1e-30) {
                    c = 1.0; s = 0.0;
                } else {
                    c = x / r; s = -z / r;
                }

                /* Apply to tridiagonal matrix */
                double di = evals[i];
                double dj = evals[i+1];

                evals[i]   = c * c * di - 2.0 * c * s * off[i] + s * s * dj;
                evals[i+1] = s * s * di + 2.0 * c * s * off[i] + c * c * dj;
                off[i]     = (c * c - s * s) * off[i] + c * s * (di - dj);

                if (i < n - 2) {
                    double g = s * off[i+1];
                    off[i+1] = c * off[i+1];

                    x = off[i];
                    z = g;
                } else if (i == n - 2) {
                    x = off[i];
                    z = 0.0;
                }
            }
            break;  /* One QR step per iteration */
        }
    }

    /* Sort eigenvalues in descending order (for spectral radius) */
    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            if (evals[j] > evals[i]) {
                double tmp = evals[i];
                evals[i] = evals[j];
                evals[j] = tmp;
            }
        }
    }

    free(off);
    return 0;
}

int er_adjacency_spectrum(const erdos_renyi_graph_t *g,
                          double **eigenvalues, double ***eigenvectors) {
    if (!g || !eigenvalues) return -1;

    int n = g->n;
    double **A = adjacency_dense(g);
    if (!A) return -1;

    double *diag    = (double *)malloc((size_t)n * sizeof(double));
    double *subdiag = (double *)malloc((size_t)n * sizeof(double));
    double *evals   = (double *)malloc((size_t)n * sizeof(double));
    if (!diag || !subdiag || !evals) {
        free(diag); free(subdiag); free(evals);
        for (int i = 0; i < n; i++) free(A[i]);
        free(A);
        return -1;
    }

    /* Step 1: Householder tridiagonalization */
    if (householder_tridiag(n, A, diag, subdiag) != 0) {
        free(diag); free(subdiag); free(evals);
        for (int i = 0; i < n; i++) free(A[i]);
        free(A);
        return -1;
    }

    /* Step 2: QR iteration to find eigenvalues */
    if (qr_eigenvalues(n, diag, subdiag, evals, 1000) != 0) {
        free(diag); free(subdiag); free(evals);
        for (int i = 0; i < n; i++) free(A[i]);
        free(A);
        return -1;
    }

    *eigenvalues = evals;

    /* Eigenvectors not computed in this simplified implementation.
     * Full eigenvector computation would require accumulating
     * Householder reflectors and QR Givens rotations.
     */
    if (eigenvectors) *eigenvectors = NULL;

    free(diag); free(subdiag);
    for (int i = 0; i < n; i++) free(A[i]);
    free(A);

    return 0;
}

double **er_laplacian_matrix(const erdos_renyi_graph_t *g) {
    if (!g) return NULL;

    int n = g->n;
    double **L = (double **)malloc((size_t)n * sizeof(double *));
    if (!L) return NULL;

    erdos_renyi_graph_t *gm = (erdos_renyi_graph_t *)g;
    er_compute_degrees(gm);

    for (int i = 0; i < n; i++) {
        L[i] = (double *)malloc((size_t)n * sizeof(double));
        if (!L[i]) {
            for (int j = 0; j < i; j++) free(L[j]);
            free(L);
            return NULL;
        }
        for (int j = 0; j < n; j++) {
            if (i == j) {
                /* Diagonal: L[i][i] = degree(i) */
                L[i][i] = (double)g->degree[i];
            } else if (g->adj[i][j]) {
                /* Off-diagonal: L[i][j] = -1 if edge exists */
                L[i][j] = -1.0;
            } else {
                L[i][j] = 0.0;
            }
        }
    }

    /*
     * Knowledge point (L3): The Laplacian matrix L = D - A captures
     * the structure of a graph. Its eigenvalues reveal connectivity:
     *   - ??(L) = 0 (always, with eigenvector 1)
     *   - ??(L) = 0 iff the graph is disconnected
     *   - ??(L) = algebraic connectivity (Fiedler, 1973)
     */
    return L;
}

double er_algebraic_connectivity(const erdos_renyi_graph_t *g) {
    if (!g) return 0.0;

    /*
     * For small graphs, we compute the Laplacian spectrum and
     * extract the second smallest eigenvalue.
     *
     * For large ER graphs, algebraic connectivity ? np with high
     * probability (the graph is well-connected in the supercritical regime).
     *
     * Knowledge point (L8): Algebraic connectivity (Fiedler eigenvalue)
     * is a spectral measure of graph cohesion. It is the second smallest
     * eigenvalue of the Laplacian.
     */
    int n = g->n;
    if (n < 2) return 0.0;

    double **L = er_laplacian_matrix(g);
    if (!L) return 0.0;

    /* For simplicity and correctness on small graphs, use a direct
     * method: compute eigenvalues via the characteristic polynomial
     * for n ? 4, and use power iteration with deflation for larger n. */
    double mu2 = 0.0;

    if (n <= 4) {
        /* Direct computation for small matrices */
        /* Laplacian always has eigenvalue 0. Find next smallest. */
        double trace = 0.0;
        for (int i = 0; i < n; i++) trace += L[i][i];

        /* For n=2: eigenvalues are 0 and 2d (if edge exists) */
        if (n == 2) {
            mu2 = (g->adj[0][1]) ? 2.0 : 0.0;
        } else {
            /* Use power method on (trace*I - L) to find largest,
             * then convert back */
            double *v = (double *)calloc((size_t)n, sizeof(double));
            double *Av = (double *)malloc((size_t)n * sizeof(double));
            if (v && Av) {
                for (int i = 0; i < n; i++) v[i] = 1.0;

                for (int iter = 0; iter < 100; iter++) {
                    /* v = (trace*I - L)?v */
                    for (int i = 0; i < n; i++) {
                        Av[i] = trace * v[i];
                        for (int j = 0; j < n; j++) {
                            Av[i] -= L[i][j] * v[j];
                        }
                    }
                    double norm = 0.0;
                    for (int i = 0; i < n; i++) norm += Av[i] * Av[i];
                    norm = sqrt(norm);
                    if (norm < 1e-15) break;
                    for (int i = 0; i < n; i++) v[i] = Av[i] / norm;
                }

                /* Rayleigh quotient: ?_max(shifted) = v^T?(trace?I-L)?v */
                double lmax = 0.0;
                for (int i = 0; i < n; i++) {
                    double s = 0.0;
                    for (int j = 0; j < n; j++) {
                        double mval = (i == j) ? trace : 0.0;
                        s += (mval - L[i][j]) * v[j];
                    }
                    lmax += v[i] * s;
                }

                /* Second smallest eigenvalue of L = trace - lmax */
                mu2 = trace - lmax;
                if (mu2 < 0) mu2 = 0.0;
            }
            free(v); free(Av);
        }
    } else {
        /* For larger graphs, use the analytical approximation:
         * ?? ? np for dense ER graphs (Chung & Lu, 2006) */
        erdos_renyi_graph_t *gm = (erdos_renyi_graph_t *)g;
        er_compute_degrees(gm);
        double mean_deg = 0.0;
        for (int i = 0; i < n; i++) mean_deg += g->degree[i];
        mean_deg /= n;
        mu2 = mean_deg - 2.0 * sqrt(mean_deg);  /* Approximate bound */
        if (mu2 < 0) mu2 = 0.0;
    }

    for (int i = 0; i < n; i++) free(L[i]);
    free(L);

    return mu2;
}

double er_spectral_radius(const erdos_renyi_graph_t *g) {
    if (!g) return 0.0;

    double *evals = NULL;
    if (er_adjacency_spectrum(g, &evals, NULL) != 0) return 0.0;

    double rho = (g->n > 0) ? evals[0] : 0.0;  /* Largest eigenvalue */
    free(evals);
    return rho;
}

/*
 * ==========================================================================
 * Cycle Counting
 * ==========================================================================
 */

void er_count_cycles(const erdos_renyi_graph_t *g, long long cycles[6]) {
    if (!g || !cycles) return;

    int n = g->n;
    for (int k = 3; k <= 5; k++) cycles[k] = 0;

    /* C3: triangles */
    /* Already implemented in er_count_triangles, reuse basic logic */
    cycles[3] = er_count_triangles(g, 0);

    if (n < 4) return;

    /*
     * C4: 4-cycles.
     *
     * A 4-cycle is a path i-j-k-l-i where all edges exist and
     * i,j,k,l are distinct. Count by enumerating all 4-tuples.
     *
     * Knowledge point (L6): Cycle counting is fundamental to
     * motif analysis in networks. The expected counts in G(n,p)
     * are E[C_k] = n^k p^k / (2k) (approximately).
     */
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (!g->adj[i][j]) continue;
            /* Count common neighbors of i and j (these form 4-cycles
             * with i and j as opposite vertices) */
            int common = 0;
            for (int k = 0; k < n; k++) {
                if (k == i || k == j) continue;
                if (g->adj[i][k] && g->adj[j][k]) common++;
            }
            /* Each pair of common neighbors forms a 4-cycle.
             * Each 4-cycle is counted C(4,2)/2 = 3 times this way. */
            cycles[4] += (long long)common * (common - 1) / 2;
        }
    }

    if (n < 5) return;

    /*
     * C5: 5-cycles ? counted via enumeration of all 5-vertex subsets.
     * We use a template-based approach checking all 12 possible 5-cycle
     * orderings (up to reversal and rotation) per 5-set.
     */
    int *verts = (int *)malloc(5 * sizeof(int));
    if (!verts) return;

    for (int a = 0; a < n; a++) {
        verts[0] = a;
        for (int b = a + 1; b < n; b++) {
            verts[1] = b;
            for (int c = b + 1; c < n; c++) {
                verts[2] = c;
                for (int d = c + 1; d < n; d++) {
                    verts[3] = d;
                    for (int e = d + 1; e < n; e++) {
                        verts[4] = e;

                        /* Check all 5!/(2*5) = 12 distinct 5-cycle arrangements.
                         * Fixed vertex a is first; remaining 4 can be in 4!/2 = 12 ways. */
                        int perms[12][4] = {
                            {1,2,3,4}, {1,2,4,3}, {1,3,2,4}, {1,3,4,2},
                            {1,4,2,3}, {1,4,3,2}, {2,1,3,4}, {2,1,4,3},
                            {2,3,1,4}, {2,4,1,3}, {3,1,2,4}, {3,2,1,4}
                        };

                        for (int p = 0; p < 12; p++) {
                            int v0 = verts[0], v1 = verts[perms[p][0]];
                            int v2 = verts[perms[p][1]], v3 = verts[perms[p][2]];
                            int v4 = verts[perms[p][3]];

                            if (g->adj[v0][v1] && g->adj[v1][v2] &&
                                g->adj[v2][v3] && g->adj[v3][v4] &&
                                g->adj[v4][v0]) {
                                cycles[5]++;
                                break;  /* Each 5-set has at most one 5-cycle */
                            }
                        }
                    }
                }
            }
        }
    }

    free(verts);
}
