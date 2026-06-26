#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Network Controllability -- Kalman State-Space Controllability
 *
 * Implements classical LTI controllability analysis adapted for
 * network systems: Kalman rank condition, PBH test,
 * controllability Gramian computation, and controllability matrix.
 *
 * For a network system x_dot = A x + B u:
 * - Kalman: rank(C) = n where C = [B, AB, ..., A^{n-1}B]
 * - PBH: rank([lambda*I - A, B]) = n for all eigenvalues lambda
 * - Gramian: W_c = integral e^{At} B B^T e^{A^T t} dt
 *
 * Ref: Kalman, J. Basic Eng. 82, 35 (1960)
 *      Hautus, Indag. Math. 31, 448 (1969)
 *      Liu, Slotine, Barabasi, Nature 473, 167 (2011)
 * ============================================================== */

/* ---------- LTI System Lifecycle ---------------------------- */

NLCLTISystem* nlc_lti_create(int n, int m) {
    if (n <= 0 || n > NLC_MAX_NODES || m < 0) return NULL;
    NLCLTISystem* sys = (NLCLTISystem*)calloc(1, sizeof(NLCLTISystem));
    if (!sys) return NULL;
    sys->n = n;
    sys->m = m;
    sys->A = nlc_adjmat_create(n);
    if (!sys->A) { nlc_lti_free(sys); return NULL; }
    if (m > 0) {
        /* B is n x m, stored as n x n with only first m columns used.
         * We use a specialized matrix for non-square B. */
        sys->B = (NLCAdjMatrix*)calloc(1, sizeof(NLCAdjMatrix));
        if (!sys->B) { nlc_lti_free(sys); return NULL; }
        sys->B->n = m;  /* use ->n as number of columns */
        sys->B->capacity = n * m;
        sys->B->data = (double*)calloc((size_t)(n * m), sizeof(double));
        if (!sys->B->data) { nlc_lti_free(sys); return NULL; }
    }
    return sys;
}

void nlc_lti_free(NLCLTISystem* sys) {
    if (!sys) return;
    nlc_adjmat_free(sys->A);
    if (sys->B) {
        free(sys->B->data);
        free(sys->B);
    }
    free(sys);
}

NLCLTISystem* nlc_lti_from_digraph(const NLCDigraph* g,
                                    const int* drivers, int n_drivers) {
    /* Construct LTI system from network and driver node set.
     * A = adjacency matrix of G.
     * B[:, k] = e_{driver[k]} (standard basis vector). */
    if (!g || !drivers || n_drivers <= 0) return NULL;
    NLCLTISystem* sys = nlc_lti_create(g->n, n_drivers);
    if (!sys) return NULL;
    nlc_adjmat_free(sys->A);
    sys->A = nlc_adjmat_from_digraph(g);
    if (!sys->A) { nlc_lti_free(sys); return NULL; }
    for (int k = 0; k < n_drivers; k++) {
        int node = drivers[k];
        if (node >= 0 && node < g->n)
            sys->B->data[node * n_drivers + k] = 1.0;
    }
    return sys;
}

void nlc_lti_print(const NLCLTISystem* sys) {
    if (!sys) { printf("NLCLTISystem: NULL\n"); return; }
    printf("NLCLTISystem: n=%d, m=%d\n", sys->n, sys->m);
    nlc_adjmat_print(sys->A, "A");
}

/* ---------- Controllability Matrix -------------------------- */

NLCAdjMatrix* nlc_ctrb_matrix(const NLCLTISystem* sys) {
    /* Compute the controllability matrix:
     * C = [B, A*B, A^2*B, ..., A^{n-1}*B]
     * C is n x (n*m). Rank check determines Kalman controllability.
     * O(n^4) in this naive implementation. */
    if (!sys || sys->m == 0) return NULL;
    int n = sys->n, m = sys->m;
    int cols = n * m;

    /* Allocate C as n x cols */
    NLCAdjMatrix* C = (NLCAdjMatrix*)calloc(1, sizeof(NLCAdjMatrix));
    if (!C) return NULL;
    C->n = n;
    C->capacity = n * cols;
    C->data = (double*)calloc((size_t)C->capacity, sizeof(double));
    if (!C->data) { free(C); return NULL; }

    /* First block: B (stored in B->data as n x m) */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            C->data[i * cols + j] = sys->B->data[i * m + j];

    /* Compute A^k * B for k = 1..n-1 */
    NLCAdjMatrix* Ak = nlc_adjmat_create(n);
    if (!Ak) { nlc_adjmat_free(C); return NULL; }
    nlc_adjmat_identity(Ak);

    for (int k = 1; k < n; k++) {
        /* Ak = A^k */
        NLCAdjMatrix* Ak_new = nlc_adjmat_mul(Ak, sys->A);
        nlc_adjmat_free(Ak);
        Ak = Ak_new;
        if (!Ak) { nlc_adjmat_free(C); return NULL; }

        /* Block k: A^k * B at columns [k*m, (k+1)*m) */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < m; j++) {
                double sum = 0.0;
                for (int p = 0; p < n; p++)
                    sum += Ak->data[i * n + p] * sys->B->data[p * m + j];
                C->data[i * cols + k * m + j] = sum;
            }
        }
    }
    nlc_adjmat_free(Ak);
    return C;
}

/* ---------- Kalman Rank Condition --------------------------- */

bool nlc_ctrb_kalman_check(const NLCLTISystem* sys) {
    /* Theorem (Kalman, 1960):
     * The LTI system x_dot = A x + B u is completely state
     * controllable iff rank([B, AB, ..., A^{n-1}B]) = n.
     *
     * Returns true if the system is Kalman-controllable. */
    if (!sys) return false;
    if (sys->m == 0) return false;

    /* Special case: if rank(A) is already n and m >= 1,
     * check the controllability matrix rank. */
    NLCAdjMatrix* C = nlc_ctrb_matrix(sys);
    if (!C) return false;

    /* Build a square n x (n*m) rank check.
     * Use Gaussian elimination on the n x (n*m) matrix. */
    int n = sys->n, cols = C->capacity / n;
    double* tmp = (double*)malloc((size_t)C->capacity * sizeof(double));
    if (!tmp) { nlc_adjmat_free(C); return false; }
    memcpy(tmp, C->data, (size_t)C->capacity * sizeof(double));

    int rank = 0;
    bool* row_used = (bool*)calloc((size_t)n, sizeof(bool));
    for (int col = 0; col < cols && rank < n; col++) {
        int pivot = -1;
        for (int row = 0; row < n; row++) {
            if (!row_used[row] && fabs(tmp[row * cols + col]) > NLC_EPSILON) {
                pivot = row;
                break;
            }
        }
        if (pivot < 0) continue;
        row_used[pivot] = true;
        rank++;
        for (int row = 0; row < n; row++) {
            if (!row_used[row]) {
                double factor = tmp[row * cols + col] / tmp[pivot * cols + col];
                for (int j = col; j < cols; j++)
                    tmp[row * cols + j] -= factor * tmp[pivot * cols + j];
            }
        }
    }
    free(tmp);
    free(row_used);
    nlc_adjmat_free(C);
    return rank == n;
}

/* ---------- PBH Test ---------------------------------------- */

bool nlc_ctrb_pbh_test(const NLCLTISystem* sys) {
    /* Popov-Belevitch-Hautus (PBH) test for controllability:
     * System (A, B) is controllable iff
     *   rank([lambda*I - A,  B]) = n
     * for every eigenvalue lambda of A.
     *
     * This is equivalent to: no left eigenvector v of A
     * satisfies v^T * B = 0.
     *
     * Implementation: compute eigenvalues, then check rank
     * condition for each distinct eigenvalue. */
    if (!sys || sys->m == 0) return false;
    int n = sys->n;

    /* Get eigenvalues of A */
    double* real_ev = (double*)malloc((size_t)n * sizeof(double));
    double* imag_ev = (double*)malloc((size_t)n * sizeof(double));
    if (!real_ev || !imag_ev) {
        free(real_ev); free(imag_ev);
        return false;
    }
    nlc_adjmat_eigenvalues(sys->A, real_ev, imag_ev);

    /* For each eigenvalue, check rank([lambda*I - A, B]) */
    for (int ev_idx = 0; ev_idx < n; ev_idx++) {
        double lambda = real_ev[ev_idx];
        /* Build [lambda*I - A | B] as n x (n + m) */
        int cols = n + sys->m;
        double* aug = (double*)malloc((size_t)(n * cols) * sizeof(double));
        if (!aug) continue;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++)
                aug[i * cols + j] = (i == j) ? lambda : 0.0;
            aug[i * cols + i] -= sys->A->data[i * n + i];
            for (int j = 0; j < n; j++)
                if (i != j)
                    aug[i * cols + j] -= sys->A->data[i * n + j];
            /* Append B columns */
            for (int j = 0; j < sys->m; j++)
                aug[i * cols + n + j] = sys->B->data[i * sys->m + j];
        }
        /* Check rank */
        int rank = 0;
        bool* row_used = (bool*)calloc((size_t)n, sizeof(bool));
        for (int col = 0; col < cols && rank < n; col++) {
            int pivot = -1;
            for (int row = 0; row < n; row++) {
                if (!row_used[row] && fabs(aug[row * cols + col]) > NLC_EPSILON) {
                    pivot = row;
                    break;
                }
            }
            if (pivot < 0) continue;
            row_used[pivot] = true;
            rank++;
            for (int row = 0; row < n; row++) {
                if (!row_used[row]) {
                    double factor = aug[row * cols + col] / aug[pivot * cols + col];
                    for (int j = col; j < cols; j++)
                        aug[row * cols + j] -= factor * aug[pivot * cols + j];
                }
            }
        }
        free(row_used);
        free(aug);
        if (rank < n) {
            free(real_ev); free(imag_ev);
            return false;
        }
    }
    free(real_ev); free(imag_ev);
    return true;
}

/* ---------- Controllability Gramian ------------------------- */

NLCAdjMatrix* nlc_ctrb_gramian(const NLCLTISystem* sys) {
    /* Controllability Gramian: W_c = integral_0^infty e^{At} B B^T e^{A^T t} dt
     * Computed by solving the Lyapunov equation:
     *   A * W_c + W_c * A^T + B * B^T = 0
     * using Bartels-Stewart algorithm (simplified via vectorization).
     * Returns n x n Gramian matrix. */
    if (!sys) return NULL;
    int n = sys->n;

    /* Compute B * B^T */
    NLCAdjMatrix* BBT = nlc_adjmat_create(n);
    if (!BBT) return NULL;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < sys->m; k++)
                sum += sys->B->data[i * sys->m + k] * sys->B->data[j * sys->m + k];
            BBT->data[i * n + j] = sum;
        }
    }

    /* Solve Lyapunov equation via simple iteration:
     * W_{k+1} = W_k + h * (A*W_k + W_k*A^T + B*B^T)
     * Using implicit Euler with small step for stability.
     * For exact solution, one would use the Bartels-Stewart algorithm. */
    NLCAdjMatrix* W = nlc_adjmat_create(n);
    if (!W) { nlc_adjmat_free(BBT); return NULL; }

    /* Richardson iteration for Lyapunov equation */
    NLCAdjMatrix* AW = nlc_adjmat_create(n);
    NLCAdjMatrix* WA = nlc_adjmat_create(n);
    NLCAdjMatrix* R  = nlc_adjmat_create(n);
    if (!AW || !WA || !R) {
        nlc_adjmat_free(W); nlc_adjmat_free(BBT);
        nlc_adjmat_free(AW); nlc_adjmat_free(WA); nlc_adjmat_free(R);
        return NULL;
    }

    for (int iter = 0; iter < 1000; iter++) {
        /* AW = A * W */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int k = 0; k < n; k++)
                    s += sys->A->data[i * n + k] * W->data[k * n + j];
                AW->data[i * n + j] = s;
            }
        /* WA = W * A^T */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int k = 0; k < n; k++)
                    s += W->data[i * n + k] * sys->A->data[j * n + k];
                WA->data[i * n + j] = s;
            }
        /* R = A*W + W*A^T + B*B^T */
        double max_err = 0.0;
        for (int i = 0; i < n * n; i++) {
            R->data[i] = AW->data[i] + WA->data[i] + BBT->data[i];
            double err = fabs(R->data[i]);
            if (err > max_err) max_err = err;
            W->data[i] -= 0.1 * R->data[i]; /* gradient descent step */
        }
        if (max_err < NLC_EPSILON) break;
    }

    nlc_adjmat_free(AW); nlc_adjmat_free(WA); nlc_adjmat_free(R);
    nlc_adjmat_free(BBT);
    return W;
}

/* ---------- Controllability Degree -------------------------- */

double nlc_ctrb_degree(const NLCLTISystem* sys) {
    /* Returns the controllability degree: fraction of state
     * dimensions that are controllable.
     * c_deg = rank(C) / n, where C is the controllability matrix. */
    if (!sys) return 0.0;
    NLCAdjMatrix* C = nlc_ctrb_matrix(sys);
    if (!C) return 0.0;
    int n = sys->n, cols = C->capacity / n;

    double* tmp = (double*)malloc((size_t)C->capacity * sizeof(double));
    if (!tmp) { nlc_adjmat_free(C); return 0.0; }
    memcpy(tmp, C->data, (size_t)C->capacity * sizeof(double));

    int rank = 0;
    bool* row_used = (bool*)calloc((size_t)n, sizeof(bool));
    for (int col = 0; col < cols && rank < n; col++) {
        int pivot = -1;
        for (int row = 0; row < n; row++) {
            if (!row_used[row] && fabs(tmp[row * cols + col]) > NLC_EPSILON) {
                pivot = row;
                break;
            }
        }
        if (pivot < 0) continue;
        row_used[pivot] = true;
        rank++;
        for (int row = 0; row < n; row++) {
            if (!row_used[row]) {
                double factor = tmp[row * cols + col] / tmp[pivot * cols + col];
                for (int j = col; j < cols; j++)
                    tmp[row * cols + j] -= factor * tmp[pivot * cols + j];
            }
        }
    }
    free(tmp);
    free(row_used);
    nlc_adjmat_free(C);
    return (double)rank / (double)n;
}
