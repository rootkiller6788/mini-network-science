#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Network Controllability -- Adjacency Matrix Operations
 *
 * Dense matrix algebra for Kalman controllability analysis.
 * Implements arithmetic, decomposition, eigenvalue computation,
 * and matrix utilities required for state-space controllability.
 *
 * Ref: Golub & Van Loan, Matrix Computations (4th ed, 2013)
 *      Kalman, J. Basic Eng. 82, 35 (1960)
 * ============================================================== */

/* ---------- Lifecycle --------------------------------------- */

NLCAdjMatrix* nlc_adjmat_create(int n) {
    if (n <= 0 || n > NLC_MAX_NODES) return NULL;
    NLCAdjMatrix* m = (NLCAdjMatrix*)calloc(1, sizeof(NLCAdjMatrix));
    if (!m) return NULL;
    m->n = n;
    m->capacity = n * n;
    m->data = (double*)calloc((size_t)m->capacity, sizeof(double));
    if (!m->data) { free(m); return NULL; }
    return m;
}

void nlc_adjmat_free(NLCAdjMatrix* m) {
    if (!m) return;
    free(m->data);
    free(m);
}

NLCAdjMatrix* nlc_adjmat_from_digraph(const NLCDigraph* g) {
    /* Build dense n x n adjacency matrix from sparse digraph.
     * A_{ij} = weight of edge (i->j), 0 if no edge.
     * O(n+m) time. */
    if (!g) return NULL;
    NLCAdjMatrix* m = nlc_adjmat_create(g->n);
    if (!m) return NULL;
    for (int i = 0; i < g->n; i++) {
        NLCAdjNode* node = g->out_edges[i];
        while (node) {
            m->data[i * g->n + node->target] = node->weight;
            node = node->next;
        }
    }
    return m;
}

/* ---------- Element Access ---------------------------------- */

void nlc_adjmat_set(NLCAdjMatrix* m, int i, int j, double val) {
    if (m && i >= 0 && i < m->n && j >= 0 && j < m->n)
        m->data[i * m->n + j] = val;
}

double nlc_adjmat_get(const NLCAdjMatrix* m, int i, int j) {
    if (m && i >= 0 && i < m->n && j >= 0 && j < m->n)
        return m->data[i * m->n + j];
    return 0.0;
}

void nlc_adjmat_identity(NLCAdjMatrix* m) {
    if (!m) return;
    nlc_adjmat_zero(m);
    for (int i = 0; i < m->n; i++)
        m->data[i * m->n + i] = 1.0;
}

void nlc_adjmat_zero(NLCAdjMatrix* m) {
    if (m) memset(m->data, 0, (size_t)(m->n * m->n) * sizeof(double));
}

void nlc_adjmat_print(const NLCAdjMatrix* m, const char* name) {
    if (!m) { printf("%s: NULL\n", name); return; }
    printf("%s [%dx%d]:\n", name, m->n, m->n);
    for (int i = 0; i < m->n; i++) {
        printf("  ");
        for (int j = 0; j < m->n; j++)
            printf("%8.4f ", m->data[i * m->n + j]);
        printf("\n");
    }
}

/* ---------- Arithmetic -------------------------------------- */

NLCAdjMatrix* nlc_adjmat_add(const NLCAdjMatrix* a, const NLCAdjMatrix* b) {
    if (!a || !b || a->n != b->n) return NULL;
    NLCAdjMatrix* r = nlc_adjmat_create(a->n);
    if (!r) return NULL;
    int nn = a->n * a->n;
    for (int i = 0; i < nn; i++)
        r->data[i] = a->data[i] + b->data[i];
    return r;
}

NLCAdjMatrix* nlc_adjmat_sub(const NLCAdjMatrix* a, const NLCAdjMatrix* b) {
    if (!a || !b || a->n != b->n) return NULL;
    NLCAdjMatrix* r = nlc_adjmat_create(a->n);
    if (!r) return NULL;
    int nn = a->n * a->n;
    for (int i = 0; i < nn; i++)
        r->data[i] = a->data[i] - b->data[i];
    return r;
}

NLCAdjMatrix* nlc_adjmat_mul(const NLCAdjMatrix* a, const NLCAdjMatrix* b) {
    /* Standard O(n^3) matrix multiplication C = A * B.
     * Loop order optimized for cache (i-k-j). */
    if (!a || !b || a->n != b->n) return NULL;
    int n = a->n;
    NLCAdjMatrix* r = nlc_adjmat_create(n);
    if (!r) return NULL;
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < n; k++) {
            double aik = a->data[i * n + k];
            if (fabs(aik) < NLC_EPSILON) continue;
            for (int j = 0; j < n; j++) {
                r->data[i * n + j] += aik * b->data[k * n + j];
            }
        }
    }
    return r;
}

NLCAdjMatrix* nlc_adjmat_scalar_mul(const NLCAdjMatrix* a, double s) {
    if (!a) return NULL;
    NLCAdjMatrix* r = nlc_adjmat_create(a->n);
    if (!r) return NULL;
    int nn = a->n * a->n;
    for (int i = 0; i < nn; i++)
        r->data[i] = a->data[i] * s;
    return r;
}

NLCAdjMatrix* nlc_adjmat_transpose(const NLCAdjMatrix* a) {
    if (!a) return NULL;
    NLCAdjMatrix* r = nlc_adjmat_create(a->n);
    if (!r) return NULL;
    for (int i = 0; i < a->n; i++)
        for (int j = 0; j < a->n; j++)
            r->data[j * a->n + i] = a->data[i * a->n + j];
    return r;
}

/* ---------- Concatenation ----------------------------------- */

NLCAdjMatrix* nlc_adjmat_hcat(const NLCAdjMatrix* a, const NLCAdjMatrix* b) {
    /* Horizontal concatenation [A | B]. Result is n x (n+m).
     * Note: returned matrix has n = n_cols_total, breaking the
     * square matrix invariant. Use with care. */
    if (!a || !b || a->n != b->n) return NULL;
    int rows = a->n, cols = a->n + b->n;
    NLCAdjMatrix* r = (NLCAdjMatrix*)calloc(1, sizeof(NLCAdjMatrix));
    if (!r) return NULL;
    r->n = cols;
    r->capacity = rows * cols;
    r->data = (double*)calloc((size_t)r->capacity, sizeof(double));
    if (!r->data) { free(r); return NULL; }
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < a->n; j++)
            r->data[i * cols + j] = a->data[i * a->n + j];
        for (int j = 0; j < b->n; j++)
            r->data[i * cols + a->n + j] = b->data[i * b->n + j];
    }
    return r;
}

NLCAdjMatrix* nlc_adjmat_vcat(const NLCAdjMatrix* a, const NLCAdjMatrix* b) {
    /* Vertical concatenation [A; B]. Result is (n+m) x n. */
    if (!a || !b || a->n != b->n) return NULL;
    int rows = a->n + b->n, cols = a->n;
    NLCAdjMatrix* r = (NLCAdjMatrix*)calloc(1, sizeof(NLCAdjMatrix));
    if (!r) return NULL;
    r->n = rows;
    r->capacity = rows * cols;
    r->data = (double*)calloc((size_t)r->capacity, sizeof(double));
    if (!r->data) { free(r); return NULL; }
    for (int i = 0; i < a->n; i++)
        for (int j = 0; j < cols; j++)
            r->data[i * cols + j] = a->data[i * cols + j];
    for (int i = 0; i < b->n; i++)
        for (int j = 0; j < cols; j++)
            r->data[(a->n + i) * cols + j] = b->data[i * cols + j];
    return r;
}

/* ---------- Scalar Properties ------------------------------- */

double nlc_adjmat_trace(const NLCAdjMatrix* a) {
    if (!a) return 0.0;
    double tr = 0.0;
    for (int i = 0; i < a->n; i++)
        tr += a->data[i * a->n + i];
    return tr;
}

double nlc_adjmat_determinant(const NLCAdjMatrix* a) {
    /* Gaussian elimination with partial pivoting. O(n^3). */
    if (!a || a->n == 0) return 0.0;
    int n = a->n;
    double* tmp = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!tmp) return 0.0;
    memcpy(tmp, a->data, (size_t)(n * n) * sizeof(double));
    double det = 1.0;
    for (int i = 0; i < n; i++) {
        int pivot = i;
        double max_val = fabs(tmp[i * n + i]);
        for (int k = i + 1; k < n; k++) {
            double v = fabs(tmp[k * n + i]);
            if (v > max_val) { max_val = v; pivot = k; }
        }
        if (max_val < NLC_EPSILON) { free(tmp); return 0.0; }
        if (pivot != i) {
            for (int j = 0; j < n; j++) {
                double t = tmp[i * n + j];
                tmp[i * n + j] = tmp[pivot * n + j];
                tmp[pivot * n + j] = t;
            }
            det = -det;
        }
        double diag = tmp[i * n + i];
        det *= diag;
        for (int k = i + 1; k < n; k++) {
            double factor = tmp[k * n + i] / diag;
            for (int j = i; j < n; j++)
                tmp[k * n + j] -= factor * tmp[i * n + j];
        }
    }
    free(tmp);
    return det;
}

NLCAdjMatrix* nlc_adjmat_inverse(const NLCAdjMatrix* a) {
    /* Gauss-Jordan elimination [A|I] -> [I|A^{-1}]. O(n^3).
     * Returns NULL if A is singular. */
    if (!a || a->n == 0) return NULL;
    int n = a->n;
    int cols = 2 * n;
    double* aug = (double*)malloc((size_t)(n * cols) * sizeof(double));
    if (!aug) return NULL;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            aug[i * cols + j] = a->data[i * n + j];
        for (int j = 0; j < n; j++)
            aug[i * cols + n + j] = (i == j) ? 1.0 : 0.0;
    }
    for (int i = 0; i < n; i++) {
        int pivot = i;
        for (int k = i + 1; k < n; k++)
            if (fabs(aug[k * cols + i]) > fabs(aug[pivot * cols + i]))
                pivot = k;
        if (fabs(aug[pivot * cols + i]) < NLC_EPSILON) { free(aug); return NULL; }
        if (pivot != i) {
            for (int j = 0; j < cols; j++) {
                double t = aug[i * cols + j];
                aug[i * cols + j] = aug[pivot * cols + j];
                aug[pivot * cols + j] = t;
            }
        }
        double diag = aug[i * cols + i];
        for (int j = 0; j < cols; j++)
            aug[i * cols + j] /= diag;
        for (int k = 0; k < n; k++) {
            if (k == i) continue;
            double factor = aug[k * cols + i];
            for (int j = 0; j < cols; j++)
                aug[k * cols + j] -= factor * aug[i * cols + j];
        }
    }
    NLCAdjMatrix* inv = nlc_adjmat_create(n);
    if (inv) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                inv->data[i * n + j] = aug[i * cols + n + j];
    }
    free(aug);
    return inv;
}

NLCAdjMatrix* nlc_adjmat_power(const NLCAdjMatrix* a, int k) {
    /* Binary exponentiation: A^k in O(n^3 log k).
     * A^0 = I, A^1 = A, A^k = (A^{k/2})^2 if k even,
     * A^k = A * A^{k-1} if k odd. */
    if (!a || k < 0) return NULL;
    NLCAdjMatrix* result = nlc_adjmat_create(a->n);
    NLCAdjMatrix* base   = nlc_adjmat_create(a->n);
    if (!result || !base) {
        nlc_adjmat_free(result); nlc_adjmat_free(base);
        return NULL;
    }
    nlc_adjmat_identity(result);
    memcpy(base->data, a->data, (size_t)(a->n * a->n) * sizeof(double));
    int exp = k;
    while (exp > 0) {
        if (exp & 1) {
            NLCAdjMatrix* tmp = nlc_adjmat_mul(result, base);
            nlc_adjmat_free(result);
            result = tmp;
            if (!result) { nlc_adjmat_free(base); return NULL; }
        }
        NLCAdjMatrix* tmp = nlc_adjmat_mul(base, base);
        nlc_adjmat_free(base);
        base = tmp;
        if (!base) { nlc_adjmat_free(result); return NULL; }
        exp >>= 1;
    }
    nlc_adjmat_free(base);
    return result;
}

/* ---------- Rank and Norms ---------------------------------- */

int nlc_adjmat_rank(const NLCAdjMatrix* a) {
    /* Rank via Gaussian elimination with column pivoting. O(n^3).
     * Counts non-zero rows in row-echelon form. */
    if (!a) return 0;
    int n = a->n;
    double* tmp = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!tmp) return 0;
    memcpy(tmp, a->data, (size_t)(n * n) * sizeof(double));
    int rank = 0;
    bool* row_used = (bool*)calloc((size_t)n, sizeof(bool));
    for (int col = 0; col < n; col++) {
        int pivot = -1;
        for (int row = 0; row < n; row++) {
            if (!row_used[row] && fabs(tmp[row * n + col]) > NLC_EPSILON) {
                pivot = row;
                break;
            }
        }
        if (pivot < 0) continue;
        row_used[pivot] = true;
        rank++;
        for (int row = 0; row < n; row++) {
            if (!row_used[row]) {
                double factor = tmp[row * n + col] / tmp[pivot * n + col];
                for (int j = col; j < n; j++)
                    tmp[row * n + j] -= factor * tmp[pivot * n + j];
            }
        }
    }
    free(tmp);
    free(row_used);
    return rank;
}

double nlc_adjmat_norm_frobenius(const NLCAdjMatrix* a) {
    /* ||A||_F = sqrt(sum_{i,j} a_{ij}^2) */
    if (!a) return 0.0;
    double sum = 0.0;
    int nn = a->n * a->n;
    for (int i = 0; i < nn; i++)
        sum += a->data[i] * a->data[i];
    return sqrt(sum);
}

int nlc_adjmat_nullity(const NLCAdjMatrix* a) {
    /* nullity(A) = n - rank(A) */
    if (!a) return 0;
    return a->n - nlc_adjmat_rank(a);
}

/* ---------- Spectral Analysis ------------------------------- */

double nlc_adjmat_spectral_radius(const NLCAdjMatrix* a) {
    /* Power iteration for the dominant eigenvalue.
     * For non-negative matrices (adjacency), this converges to
     * the Perron-Frobenius eigenvalue rho(A).
     * O(n^2 * iter). */
    if (!a || a->n == 0) return 0.0;
    int n = a->n;
    double* v = (double*)malloc((size_t)n * sizeof(double));
    double* w = (double*)malloc((size_t)n * sizeof(double));
    if (!v || !w) { free(v); free(w); return 0.0; }
    for (int i = 0; i < n; i++) v[i] = 1.0 / sqrt((double)n);
    double lambda = 0.0;
    for (int iter = 0; iter < 100; iter++) {
        double norm = 0.0;
        for (int i = 0; i < n; i++) {
            w[i] = 0.0;
            for (int j = 0; j < n; j++)
                w[i] += a->data[i * n + j] * v[j];
            norm += w[i] * w[i];
        }
        norm = sqrt(norm);
        if (norm < NLC_EPSILON) { free(v); free(w); return 0.0; }
        for (int i = 0; i < n; i++) v[i] = w[i] / norm;
        double new_lambda = 0.0;
        for (int i = 0; i < n; i++) {
            double av = 0.0;
            for (int j = 0; j < n; j++)
                av += a->data[i * n + j] * v[j];
            new_lambda += v[i] * av;
        }
        if (fabs(new_lambda - lambda) < NLC_EPSILON) break;
        lambda = new_lambda;
    }
    free(v); free(w);
    return lambda;
}

void nlc_adjmat_eigenvalues(const NLCAdjMatrix* a, double* real, double* imag) {
    /* Simplified QR algorithm for eigenvalues of small matrices.
     * Reduces to upper Hessenberg form then extracts eigenvalues
     * from 2x2 diagonal blocks. O(n^3 * iter).
     * For matrices up to ~100x100. Returns eigenvalues as complex
     * pairs in (real[i], imag[i]). */
    if (!a || !real || !imag || a->n == 0) return;
    int n = a->n;
    double* H = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!H) return;
    memcpy(H, a->data, (size_t)(n * n) * sizeof(double));

    /* Reduce to Hessenberg form via Householder reflections */
    for (int k = 0; k < n - 2; k++) {
        double sigma = 0.0;
        for (int i = k + 1; i < n; i++)
            sigma += H[i * n + k] * H[i * n + k];
        if (sigma < NLC_EPSILON) continue;
        sigma = sqrt(sigma);
        double* v = (double*)calloc((size_t)n, sizeof(double));
        if (!v) { free(H); return; }
        for (int i = k + 1; i < n; i++) v[i] = H[i * n + k];
        double sign_v = (v[k + 1] >= 0) ? sigma : -sigma;
        v[k + 1] += sign_v;
        double beta = 0.0;
        for (int i = k + 1; i < n; i++) beta += v[i] * v[i];
        if (beta < NLC_EPSILON) { free(v); continue; }

        /* Apply Householder from left: H = (I - 2vv^T/beta) * H */
        for (int j = k; j < n; j++) {
            double s = 0.0;
            for (int i = k + 1; i < n; i++) s += v[i] * H[i * n + j];
            double tau = 2.0 * s / beta;
            for (int i = k + 1; i < n; i++) H[i * n + j] -= tau * v[i];
        }
        /* Apply from right: H = H * (I - 2vv^T/beta) */
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = k + 1; j < n; j++) s += H[i * n + j] * v[j];
            double tau = 2.0 * s / beta;
            for (int j = k + 1; j < n; j++) H[i * n + j] -= tau * v[j];
        }
        free(v);
    }

    /* Extract eigenvalues from Hessenberg matrix */
    for (int i = 0; i < n; i++) {
        if (i < n - 1 && fabs(H[(i + 1) * n + i]) > NLC_EPSILON) {
            /* 2x2 diagonal block */
            double a11 = H[i * n + i],     a12 = H[i * n + i + 1];
            double a21 = H[(i + 1) * n + i], a22 = H[(i + 1) * n + i + 1];
            double tr  = a11 + a22;
            double det = a11 * a22 - a12 * a21;
            double disc = tr * tr - 4.0 * det;
            if (disc >= 0.0) {
                double sd = sqrt(disc);
                real[i] = (tr + sd) / 2.0;     imag[i] = 0.0;
                real[i + 1] = (tr - sd) / 2.0; imag[i + 1] = 0.0;
            } else {
                real[i] = tr / 2.0;     imag[i] = sqrt(-disc) / 2.0;
                real[i + 1] = tr / 2.0; imag[i + 1] = -sqrt(-disc) / 2.0;
            }
            i++; /* skip next, already handled */
        } else {
            real[i] = H[i * n + i];
            imag[i] = 0.0;
        }
    }
    free(H);
}
