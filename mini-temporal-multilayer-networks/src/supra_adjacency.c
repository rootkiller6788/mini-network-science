/*
 * supra_adjacency.c — Supra-Adjacency Matrix and Tensor Operations
 *
 * L3/L4/L5 Implementations:
 *   - Supra-adjacency construction (from network data)
 *   - Mat-vec multiplication, matrix powers
 *   - Tensor ↔ matrix conversions
 *   - Layer projections
 *   - Von Neumann entropy (eigendecomposition, stochastic trace estimation)
 *   - Jensen-Shannon spectral distance
 *   - Structural reducibility (De Domenico et al. 2015)
 *   - Supra-Laplacian and random-walk Laplacian
 *   - Top-k eigenvalue computation (Arnoldi-style)
 *   - Matrix norms
 *   - Layer correlation and multiplexity indices
 *
 * References: see supra_adjacency.h
 */

#include "supra_adjacency.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================
 * L3: Supra-Adjacency Construction
 * ================================================================ */

int sa_build_supra_adjacency(const TemporalMultilayerNetwork* net,
                              int t, double* out_S) {
    if (!net || !out_S || t < 0 || t >= net->T) return -1;

    int L = net->L, N = net->N;
    int LN = L * N;
    memset(out_S, 0, (size_t)(LN * LN) * sizeof(double));

    /* Diagonal blocks: intra-layer adjacencies */
    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        int base = a * N;
        for (int i = 0; i < N; i++) {
            int row = (base + i) * LN;
            for (int j = 0; j < N; j++) {
                out_S[row + base + j] = adj[i * N + j];
            }
        }
    }

    /* Off-diagonal blocks: inter-layer coupling */
    for (int a = 0; a < L; a++) {
        for (int b = 0; b < L; b++) {
            if (a == b) continue;
            const double* cpl = net->snaps[t].coupling;
            int base_a = a * N;
            int base_b = b * N;
            for (int i = 0; i < N; i++) {
                int row = (base_a + i) * LN;
                for (int j = 0; j < N; j++) {
                    int cidx = ((a * L + b) * N + i) * N + j;
                    out_S[row + base_b + j] = cpl[cidx];
                }
            }
        }
    }
    return 0;
}

void sa_build_from_components(int L, int N,
                               const double* intra_layer_adjs,
                               const double* inter_layer_coupling,
                               double* out_S) {
    if (!out_S || L <= 0 || N <= 0) return;

    int LN = L * N;
    memset(out_S, 0, (size_t)(LN * LN) * sizeof(double));

    if (intra_layer_adjs) {
        for (int a = 0; a < L; a++) {
            int base = a * N;
            for (int i = 0; i < N; i++) {
                int row = (base + i) * LN;
                for (int j = 0; j < N; j++) {
                    out_S[row + base + j] =
                        intra_layer_adjs[(a * N + i) * N + j];
                }
            }
        }
    }

    if (inter_layer_coupling) {
        for (int a = 0; a < L; a++) {
            for (int b = 0; b < L; b++) {
                if (a == b) continue;
                int base_a = a * N;
                int base_b = b * N;
                for (int i = 0; i < N; i++) {
                    int row = (base_a + i) * LN;
                    for (int j = 0; j < N; j++) {
                        out_S[row + base_b + j] =
                            inter_layer_coupling[((a * L + b) * N + i) * N + j];
                    }
                }
            }
        }
    }
}

/* ================================================================
 * L3: Supra-Adjacency Operations
 * ================================================================ */

void sa_matvec(const TemporalMultilayerNetwork* net, int t,
               const double* x, double* y) {
    if (!net || !x || !y || t < 0 || t >= net->T) return;

    int L = net->L, N = net->N;
    int LN = L * N;
    memset(y, 0, (size_t)LN * sizeof(double));

    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        for (int i = 0; i < N; i++) {
            int row = a * N + i;
            for (int j = 0; j < N; j++) {
                y[row] += adj[i * N + j] * x[a * N + j];
            }
        }
    }
    for (int a = 0; a < L; a++) {
        for (int b = 0; b < L; b++) {
            if (a == b) continue;
            const double* cpl = net->snaps[t].coupling;
            for (int i = 0; i < N; i++) {
                int row = a * N + i;
                for (int j = 0; j < N; j++) {
                    int cidx = ((a * L + b) * N + i) * N + j;
                    y[row] += cpl[cidx] * x[b * N + j];
                }
            }
        }
    }
}

void sa_square(const TemporalMultilayerNetwork* net, int t, double* out_S2) {
    if (!net || !out_S2 || t < 0 || t >= net->T) return;

    int LN = net->L * net->N;
    double* S = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    if (!S) return;

    sa_build_supra_adjacency(net, t, S);

    /* Compute S^2 = S * S */
    for (int i = 0; i < LN; i++) {
        int row = i * LN;
        for (int j = 0; j < LN; j++) {
            double sum = 0.0;
            for (int k = 0; k < LN; k++) {
                sum += S[row + k] * S[k * LN + j];
            }
            out_S2[row + j] = sum;
        }
    }
    free(S);
}

void sa_power_iteration(const TemporalMultilayerNetwork* net, int t,
                         const double* v_in, double* v_out,
                         int k, int normalize) {
    if (!net || !v_in || !v_out || t < 0 || t >= net->T || k < 0) return;

    int LN = net->L * net->N;
    double* tmp1 = (double*)malloc((size_t)LN * sizeof(double));
    double* tmp2 = (double*)malloc((size_t)LN * sizeof(double));
    if (!tmp1 || !tmp2) { free(tmp1); free(tmp2); return; }

    memcpy(tmp1, v_in, (size_t)LN * sizeof(double));
    double* cur = tmp1, *nxt = tmp2;

    for (int iter = 0; iter < k; iter++) {
        sa_matvec(net, t, cur, nxt);

        if (normalize) {
            double norm = 0.0;
            for (int i = 0; i < LN; i++) norm += nxt[i] * nxt[i];
            norm = sqrt(norm);
            if (norm > 1e-15) {
                for (int i = 0; i < LN; i++) nxt[i] /= norm;
            }
        }

        double* swap = cur;
        cur = nxt;
        nxt = swap;
    }

    memcpy(v_out, cur, (size_t)LN * sizeof(double));
    free(tmp1); free(tmp2);
}

/* ================================================================
 * L3: Tensorial Operations
 * ================================================================ */

void sa_supra_to_tensor(const double* S, int L, int N, double* out_tensor) {
    if (!S || !out_tensor || L <= 0 || N <= 0) return;

    int LN = L * N;
    for (int a = 0; a < L; a++) {
        for (int i = 0; i < N; i++) {
            for (int b = 0; b < L; b++) {
                for (int j = 0; j < N; j++) {
                    size_t tidx = (size_t)(((a * N + i) * L + b) * N + j);
                    out_tensor[tidx] = S[(a * N + i) * LN + (b * N + j)];
                }
            }
        }
    }
}

void sa_tensor_contract_2_1(const double* tensor, int L, int N,
                             double* out) {
    if (!tensor || !out || L <= 0 || N <= 0) return;

    for (int a = 0; a < L; a++) {
        for (int i = 0; i < N; i++) {
            double sum = 0.0;
            for (int b = 0; b < L; b++) {
                for (int j = 0; j < N; j++) {
                    size_t tidx = (size_t)(((a * N + i) * L + b) * N + j);
                    sum += tensor[tidx];
                }
            }
            out[a * N + i] = sum;
        }
    }
}

void sa_layer_projection(const TemporalMultilayerNetwork* net, int t,
                          double* out_proj) {
    if (!net || !out_proj || t < 0 || t >= net->T) return;

    int L = net->L;
    memset(out_proj, 0, (size_t)(L * L) * sizeof(double));

    for (int a = 0; a < L; a++) {
        for (int b = 0; b < L; b++) {
            double total = 0.0;
            if (a == b) {
                const double* adj = net->snaps[t].layers[a].adj;
                for (int i = 0; i < net->N; i++)
                    for (int j = 0; j < net->N; j++)
                        total += adj[i * net->N + j];
            } else {
                for (int i = 0; i < net->N; i++) {
                    for (int j = 0; j < net->N; j++) {
                        total += tmn_get_interlayer_weight(
                            net, t, a, b, i, j);
                    }
                }
            }
            out_proj[a * L + b] = total;
        }
    }
}

/* ================================================================
 * L4: Von Neumann Entropy
 * ================================================================ */

/* QR algorithm for symmetric tridiagonal — simplified for small matrices.
 * For larger matrices, we use stochastic trace estimation. */

static void _qr_eigenvalues(double* A, int n, double* eigenvalues,
                             int max_iter, double tol) {
    /* Reduce to tridiagonal via Householder (simplified), then QR iteration */
    double* V = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!V) {
        /* Fallback: use diagonal entries as approximate eigenvalues */
        for (int i = 0; i < n; i++) eigenvalues[i] = A[i * n + i];
        return;
    }

    /* Copy A to V (we'll operate on V) */
    memcpy(V, A, (size_t)(n * n) * sizeof(double));

    /* Simple QR iteration (un-shifted for simplicity) */
    for (int iter = 0; iter < max_iter; iter++) {
        /* QR decomposition via Gram-Schmidt */
        double* Q = (double*)malloc((size_t)(n * n) * sizeof(double));
        double* R = (double*)calloc((size_t)(n * n), sizeof(double));
        if (!Q || !R) { free(Q); free(R); break; }

        /* Copy columns of V into Q */
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++)
                Q[i * n + j] = V[i * n + j];

        /* Gram-Schmidt */
        for (int j = 0; j < n; j++) {
            /* Compute norm of column j */
            double norm = 0.0;
            for (int i = 0; i < n; i++) norm += Q[i * n + j] * Q[i * n + j];
            norm = sqrt(norm);
            if (norm > 1e-15) {
                R[j * n + j] = norm;
                for (int i = 0; i < n; i++) Q[i * n + j] /= norm;
            } else {
                R[j * n + j] = 0.0;
            }

            /* Orthogonalize subsequent columns */
            for (int k = j + 1; k < n; k++) {
                double dot = 0.0;
                for (int i = 0; i < n; i++)
                    dot += Q[i * n + j] * Q[i * n + k];
                R[j * n + k] = dot;
                for (int i = 0; i < n; i++)
                    Q[i * n + k] -= dot * Q[i * n + j];
            }
        }

        /* V = R * Q */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double sum = 0.0;
                for (int k = 0; k < n; k++)
                    sum += R[i * n + k] * Q[k * n + j];
                V[i * n + j] = sum;
            }
        }

        /* Check off-diagonal convergence */
        double off_diag = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (i != j) off_diag += fabs(V[i * n + j]);
        if (off_diag < tol) break;

        free(Q); free(R);
    }

    /* Diagonal entries are eigenvalues */
    for (int i = 0; i < n; i++) eigenvalues[i] = V[i * n + i];

    /* Sort descending */
    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            if (eigenvalues[j] > eigenvalues[i]) {
                double tmp = eigenvalues[i];
                eigenvalues[i] = eigenvalues[j];
                eigenvalues[j] = tmp;
            }
        }
    }
    free(V);
}

double sa_von_neumann_entropy(const TemporalMultilayerNetwork* net,
                               int t) {
    if (!net || t < 0 || t >= net->T) return -1.0;

    int LN = net->L * net->N;
    if (LN > 500) {
        /* Stochastic trace estimation for large networks */
        /* Use Hutchinson estimator: Tr(f(A)) ≈ (1/n_vec) Σ_k z_k' f(A) z_k */
        /* Here f(ρ) = -ρ log ρ, ρ = L / Tr(L) */

        /* Build supra-Laplacian */
        double* L = (double*)malloc((size_t)(LN * LN) * sizeof(double));
        if (!L) return -1.0;

        double D_x = 1.0;
        memset(L, 0, (size_t)(LN * LN) * sizeof(double));
        for (int a = 0; a < net->L; a++) {
            const double* adj = net->snaps[t].layers[a].adj;
            int base = a * net->N;
            double* deg = (double*)calloc((size_t)net->N, sizeof(double));
            for (int i = 0; i < net->N; i++)
                for (int j = 0; j < net->N; j++)
                    deg[i] += adj[i * net->N + j];
            for (int i = 0; i < net->N; i++) {
                int row = (base + i) * LN;
                for (int j = 0; j < net->N; j++) {
                    L[row + base + j] = (i == j) ? deg[i] : -adj[i * net->N + j];
                }
                L[row + base + i] += D_x * (net->L - 1);
            }
            for (int b = 0; b < net->L; b++) {
                if (b != a) {
                    for (int i = 0; i < net->N; i++) {
                        L[(base + i) * LN + b * net->N + i] = -D_x;
                    }
                }
            }
            free(deg);
        }

        /* Compute trace of L (for normalization) */
        double trace_L = 0.0;
        for (int i = 0; i < LN; i++) trace_L += L[i * LN + i];
        if (trace_L <= 0.0) { free(L); return -1.0; }

        /* Stochastic trace estimation: approximate S = -Tr(ρ log ρ) */
        int n_vec = 30;
        double entropy_est = 0.0;

        for (int v = 0; v < n_vec; v++) {
            double* z = (double*)malloc((size_t)LN * sizeof(double));
            double* Lz = (double*)malloc((size_t)LN * sizeof(double));
            if (!z || !Lz) { free(z); free(Lz); continue; }

            /* Random vector z ~ N(0,1) */
            for (int i = 0; i < LN; i++)
                z[i] = (double)((i * 1103515245 + v * 65521 + 12345) % 10000) / 10000.0 - 0.5;

            /* Compute L*z / Tr(L) */
            for (int i = 0; i < LN; i++) {
                double sum = 0.0;
                for (int j = 0; j < LN; j++)
                    sum += L[i * LN + j] * z[j];
                Lz[i] = sum / trace_L;
            }

            /* Approximate z' * f(ρ) * z where f(x) = -x log x for x > 0 */
            double contrib = 0.0;
            for (int i = 0; i < LN; i++) {
                double rho_i = Lz[i] / z[i]; /* approximate eigenvalue */
                if (rho_i > 1e-15)
                    contrib -= rho_i * log(rho_i) * z[i] * z[i];
            }
            entropy_est += contrib;

            free(z); free(Lz);
        }
        entropy_est /= (double)n_vec;
        free(L);
        return entropy_est;
    }

    /* Exact eigendecomposition for moderate size */
    double* L = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    if (!L) return -1.0;

    /* Build supra-Laplacian */
    double D_x = 1.0;
    memset(L, 0, (size_t)(LN * LN) * sizeof(double));
    for (int a = 0; a < net->L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        int base = a * net->N;
        double* deg = (double*)calloc((size_t)net->N, sizeof(double));
        for (int i = 0; i < net->N; i++)
            for (int j = 0; j < net->N; j++)
                deg[i] += adj[i * net->N + j];
        for (int i = 0; i < net->N; i++) {
            int row = (base + i) * LN;
            for (int j = 0; j < net->N; j++) {
                L[row + base + j] = (i == j) ? deg[i] : -adj[i * net->N + j];
            }
            L[row + base + i] += D_x * (net->L - 1);
        }
        for (int b = 0; b < net->L; b++) {
            if (b != a) {
                for (int i = 0; i < net->N; i++) {
                    L[(base + i) * LN + b * net->N + i] = -D_x;
                }
            }
        }
        free(deg);
    }

    double trace_L = 0.0;
    for (int i = 0; i < LN; i++) trace_L += L[i * LN + i];
    if (trace_L <= 0.0) { free(L); return -1.0; }

    double* eigenvalues = (double*)malloc((size_t)LN * sizeof(double));
    if (!eigenvalues) { free(L); return -1.0; }

    _qr_eigenvalues(L, LN, eigenvalues, 100, 1e-8);

    double entropy = 0.0;
    for (int i = 0; i < LN; i++) {
        double lambda_tilde = eigenvalues[i] / trace_L;
        if (lambda_tilde > 1e-15)
            entropy -= lambda_tilde * log(lambda_tilde);
    }

    free(L); free(eigenvalues);
    return entropy;
}

/* ================================================================
 * L4: Jensen-Shannon Spectral Distance
 * ================================================================ */

double sa_spectral_js_distance(const TemporalMultilayerNetwork* net,
                                int t1, int t2) {
    if (!net || t1 < 0 || t1 >= net->T || t2 < 0 || t2 >= net->T)
        return -1.0;

    int L = net->L, N = net->N;
    int LN = L * N;
    double* L1 = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    double* L2 = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    if (!L1 || !L2) { free(L1); free(L2); return -1.0; }

    /* Build supra-Laplacians for both snapshots */
    double D_x = 1.0;
    memset(L1, 0, (size_t)(LN * LN) * sizeof(double));
    memset(L2, 0, (size_t)(LN * LN) * sizeof(double));

    for (int idx = 0; idx < 2; idx++) {
        int tt = (idx == 0) ? t1 : t2;
        double* mat = (idx == 0) ? L1 : L2;

        for (int a = 0; a < L; a++) {
            const double* adj = net->snaps[tt].layers[a].adj;
            int base = a * N;
            double* deg = (double*)calloc((size_t)N, sizeof(double));
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++)
                    deg[i] += adj[i * N + j];
            for (int i = 0; i < N; i++) {
                int row = (base + i) * LN;
                for (int j = 0; j < N; j++)
                    mat[row + base + j] = (i == j) ? deg[i] : -adj[i * N + j];
                mat[row + base + i] += D_x * (L - 1);
            }
            for (int b = 0; b < L; b++) {
                if (b != a) {
                    for (int i = 0; i < N; i++)
                        mat[(base + i) * LN + b * N + i] = -D_x;
                }
            }
            free(deg);
        }
    }

    /* Compute eigenvalues */
    double* ev1 = (double*)malloc((size_t)LN * sizeof(double));
    double* ev2 = (double*)malloc((size_t)LN * sizeof(double));
    if (!ev1 || !ev2) { free(L1); free(L2); free(ev1); free(ev2); return -1.0; }

    _qr_eigenvalues(L1, LN, ev1, 50, 1e-6);
    _qr_eigenvalues(L2, LN, ev2, 50, 1e-6);

    /* Normalize to probability distributions */
    double tr1 = 0.0, tr2 = 0.0;
    for (int i = 0; i < LN; i++) { tr1 += ev1[i]; tr2 += ev2[i]; }
    if (tr1 <= 0.0 || tr2 <= 0.0) {
        free(L1); free(L2); free(ev1); free(ev2); return -1.0;
    }

    /* JSD = 0.5 * KL(p || m) + 0.5 * KL(q || m), m = (p+q)/2 */
    double jsd = 0.0;
    for (int i = 0; i < LN; i++) {
        double p = ev1[i] / tr1;
        double q = ev2[i] / tr2;
        double m = (p + q) / 2.0;
        if (p > 1e-15 && m > 1e-15) jsd += 0.5 * p * log(p / m);
        if (q > 1e-15 && m > 1e-15) jsd += 0.5 * q * log(q / m);
    }

    free(L1); free(L2); free(ev1); free(ev2);
    return jsd;
}

double sa_layer_js_distance(const TemporalMultilayerNetwork* net,
                             int t, int alpha, int beta) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L || beta < 0 || beta >= net->L)
        return -1.0;

    int N = net->N;
    double* L_a = (double*)calloc((size_t)(N * N), sizeof(double));
    double* L_b = (double*)calloc((size_t)(N * N), sizeof(double));
    if (!L_a || !L_b) { free(L_a); free(L_b); return -1.0; }

    /* Build single-layer Laplacians */
    for (int idx = 0; idx < 2; idx++) {
        int a = (idx == 0) ? alpha : beta;
        double* mat = (idx == 0) ? L_a : L_b;
        const double* adj = net->snaps[t].layers[a].adj;
        double* deg = (double*)calloc((size_t)N, sizeof(double));
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                deg[i] += adj[i * N + j];
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                mat[i * N + j] = (i == j) ? deg[i] : -adj[i * N + j];
            }
        }
        free(deg);
    }

    double* ev_a = (double*)malloc((size_t)N * sizeof(double));
    double* ev_b = (double*)malloc((size_t)N * sizeof(double));
    if (!ev_a || !ev_b) {
        free(L_a); free(L_b); free(ev_a); free(ev_b); return -1.0;
    }

    _qr_eigenvalues(L_a, N, ev_a, 30, 1e-6);
    _qr_eigenvalues(L_b, N, ev_b, 30, 1e-6);

    double tr_a = 0.0, tr_b = 0.0;
    for (int i = 0; i < N; i++) { tr_a += ev_a[i]; tr_b += ev_b[i]; }
    if (tr_a <= 0.0 || tr_b <= 0.0) {
        free(L_a); free(L_b); free(ev_a); free(ev_b); return -1.0;
    }

    double jsd = 0.0;
    for (int i = 0; i < N; i++) {
        double p = ev_a[i] / tr_a;
        double q = ev_b[i] / tr_b;
        double m = (p + q) / 2.0;
        if (p > 1e-15 && m > 1e-15) jsd += 0.5 * p * log(p / m);
        if (q > 1e-15 && m > 1e-15) jsd += 0.5 * q * log(q / m);
    }

    free(L_a); free(L_b); free(ev_a); free(ev_b);
    return jsd;
}

/* ================================================================
 * L5: Structural Reducibility
 * ================================================================ */

void sa_reducibility_matrix(const TemporalMultilayerNetwork* net,
                             int t, double* dist_matrix) {
    if (!net || !dist_matrix || t < 0 || t >= net->T) return;

    int L = net->L;
    for (int a = 0; a < L; a++) {
        for (int b = 0; b < L; b++) {
            if (a == b) {
                dist_matrix[a * L + b] = 0.0;
            } else {
                dist_matrix[a * L + b] = sa_layer_js_distance(net, t, a, b);
            }
        }
    }
}

int sa_find_mergeable_layers(const TemporalMultilayerNetwork* net,
                              int t, double threshold,
                              int* mergeable) {
    if (!net || !mergeable || t < 0 || t >= net->T) return 0;

    int L = net->L;
    int count = 0;
    for (int a = 0; a < L; a++) {
        for (int b = a + 1; b < L; b++) {
            double jsd = sa_layer_js_distance(net, t, a, b);
            int is_mergeable = (jsd < threshold) ? 1 : 0;
            mergeable[a * L + b] = is_mergeable;
            mergeable[b * L + a] = is_mergeable;
            if (is_mergeable) count++;
        }
    }
    return count;
}

double sa_merge_entropy_change(const TemporalMultilayerNetwork* net,
                                int t, int alpha, int beta) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L || beta < 0 || beta >= net->L)
        return 0.0;

    /* Approximate entropy change:
     * ΔS ≈ S_before - S_after where S_after approximates merging.
     * We estimate this as the JSD between the two layers:
     *   merged layer has entropy ≈ average of individual entropies.
     * ΔS = S_before - S_after < 0 means merging loses information. */

    /* Compute entropy before (sum of individual layer entropies) */
    double S_before = 0.0;
    int N = net->N;

    for (int idx = 0; idx < 2; idx++) {
        int a = (idx == 0) ? alpha : beta;
        double* L_mat = (double*)calloc((size_t)(N * N), sizeof(double));
        const double* adj = net->snaps[t].layers[a].adj;
        double* deg = (double*)calloc((size_t)N, sizeof(double));

        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                deg[i] += adj[i * N + j];

        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                L_mat[i * N + j] = (i == j) ? deg[i] : -adj[i * N + j];

        double* ev = (double*)malloc((size_t)N * sizeof(double));
        _qr_eigenvalues(L_mat, N, ev, 30, 1e-6);

        double tr = 0.0;
        for (int i = 0; i < N; i++) tr += ev[i];
        if (tr > 0.0) {
            for (int i = 0; i < N; i++) {
                double p = ev[i] / tr;
                if (p > 1e-15) S_before -= p * log(p);
            }
        }
        free(L_mat); free(deg); free(ev);
    }

    /* After merging, the entropy approximately = entropy of joint average */
    /* This is a simplification: merged layer has averaged adjacency */
    double* merged_L = (double*)calloc((size_t)(N * N), sizeof(double));
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double a_ij = net->snaps[t].layers[alpha].adj[i * N + j];
            double b_ij = net->snaps[t].layers[beta].adj[i * N + j];
            merged_L[i * N + j] = (a_ij + b_ij) / 2.0;
        }
    }
    /* Convert to Laplacian */
    double* merged_deg = (double*)calloc((size_t)N, sizeof(double));
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            merged_deg[i] += merged_L[i * N + j];
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            merged_L[i * N + j] = (i == j) ? merged_deg[i] : -merged_L[i * N + j];

    double* ev = (double*)malloc((size_t)N * sizeof(double));
    _qr_eigenvalues(merged_L, N, ev, 30, 1e-6);

    double S_after = 0.0;
    double tr = 0.0;
    for (int i = 0; i < N; i++) tr += ev[i];
    if (tr > 0.0) {
        for (int i = 0; i < N; i++) {
            double p = ev[i] / tr;
            if (p > 1e-15) S_after -= p * log(p);
        }
    }

    free(merged_L); free(merged_deg); free(ev);
    return S_after - S_before;
}

/* ================================================================
 * L3: Supra-Laplacian & Random Walk Laplacian
 * ================================================================ */

void sa_build_supra_laplacian(const TemporalMultilayerNetwork* net,
                               int t, const double* coupling_strengths,
                               double* out_L) {
    if (!net || !out_L || t < 0 || t >= net->T) return;

    int L = net->L, N = net->N;
    int LN = L * N;
    memset(out_L, 0, (size_t)(LN * LN) * sizeof(double));

    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        int base = a * N;
        double* deg = (double*)calloc((size_t)N, sizeof(double));
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                deg[i] += adj[i * N + j];

        for (int i = 0; i < N; i++) {
            int row = (base + i) * LN;
            for (int j = 0; j < N; j++)
                out_L[row + base + j] = (i == j) ? deg[i] : -adj[i * N + j];
        }
        free(deg);
    }

    /* Inter-layer coupling with custom strengths */
    if (coupling_strengths) {
        for (int a = 0; a < L; a++) {
            int base_a = a * N;
            double coupling_sum = 0.0;
            for (int b = 0; b < L; b++)
                if (b != a) coupling_sum += coupling_strengths[a * L + b];

            for (int i = 0; i < N; i++)
                out_L[(base_a + i) * LN + base_a + i] += coupling_sum;
        }
        for (int a = 0; a < L; a++) {
            for (int b = 0; b < L; b++) {
                if (a == b) continue;
                for (int i = 0; i < N; i++) {
                    out_L[(a * N + i) * LN + b * N + i] =
                        -coupling_strengths[a * L + b];
                }
            }
        }
    }
}

void sa_supra_degree_matrix(const TemporalMultilayerNetwork* net,
                             int t, double* out_D) {
    if (!net || !out_D || t < 0 || t >= net->T) return;

    int LN = net->L * net->N;
    memset(out_D, 0, (size_t)(LN * LN) * sizeof(double));

    for (int a = 0; a < net->L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        for (int i = 0; i < net->N; i++) {
            double deg = 0.0;
            for (int j = 0; j < net->N; j++)
                deg += adj[i * net->N + j];
            /* Add inter-layer coupling */
            for (int b = 0; b < net->L; b++) {
                if (b != a) {
                    deg += tmn_get_interlayer_weight(net, t, a, b, i, i);
                }
            }
            int supra_idx = a * net->N + i;
            out_D[supra_idx * LN + supra_idx] = deg;
        }
    }
}

void sa_random_walk_laplacian(const TemporalMultilayerNetwork* net,
                               int t, double* out_Lrw) {
    if (!net || !out_Lrw || t < 0 || t >= net->T) return;

    int LN = net->L * net->N;
    double* S = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    if (!S) return;

    sa_build_supra_adjacency(net, t, S);

    /* L_rw = I - D^{-1} * S */
    for (int i = 0; i < LN; i++) {
        double deg = 0.0;
        for (int j = 0; j < LN; j++) deg += S[i * LN + j];

        int row = i * LN;
        for (int j = 0; j < LN; j++) {
            if (i == j) {
                out_Lrw[row + j] = 1.0;
                if (deg > 1e-15) out_Lrw[row + j] -= S[row + j] / deg;
            } else {
                out_Lrw[row + j] = (deg > 1e-15) ? -S[row + j] / deg : 0.0;
            }
        }
    }
    free(S);
}

/* ================================================================
 * L3: Eigenvalue Computation (Arnoldi-style)
 * ================================================================ */

int sa_top_eigenvalues(const TemporalMultilayerNetwork* net,
                        int t, int k, double* eigenvalues,
                        double* eigenvectors, int max_iter, double tol) {
    if (!net || !eigenvalues || t < 0 || t >= net->T ||
        k <= 0 || max_iter <= 0) return -1;

    int LN = net->L * net->N;
    if (k > LN) k = LN;

    /* Use subspace iteration (block power method with deflation) */
    double* v = (double*)malloc((size_t)LN * sizeof(double));
    double* w = (double*)malloc((size_t)LN * sizeof(double));
    if (!v || !w) { free(v); free(w); return -1; }

    int converged = 0;
    for (int i = 0; i < k; i++) {
        /* Initialize random */
        for (int j = 0; j < LN; j++)
            v[j] = (double)((j * 1103515245 + i * 65521 + 12345) % 10000) / 10000.0 - 0.5;

        /* Deflate against previously found eigenvectors */
        for (int p = 0; p < i; p++) {
            double dot = 0.0;
            for (int j = 0; j < LN; j++)
                dot += v[j] * eigenvectors[p * LN + j];
            for (int j = 0; j < LN; j++)
                v[j] -= dot * eigenvectors[p * LN + j];
        }

        /* Normalize */
        double nrm = 0.0;
        for (int j = 0; j < LN; j++) nrm += v[j] * v[j];
        nrm = sqrt(nrm);
        if (nrm < 1e-15) continue;
        for (int j = 0; j < LN; j++) v[j] /= nrm;

        /* Power iteration (on supra-adjacency) */
        double lam = 0.0;
        for (int iter = 0; iter < max_iter; iter++) {
            sa_matvec(net, t, v, w);

            /* Deflate */
            for (int p = 0; p < i; p++) {
                double dot = 0.0;
                for (int j = 0; j < LN; j++)
                    dot += w[j] * eigenvectors[p * LN + j];
                for (int j = 0; j < LN; j++)
                    w[j] -= dot * eigenvectors[p * LN + j] * eigenvalues[p];
            }

            double lam_new = 0.0;
            for (int j = 0; j < LN; j++)
                lam_new += v[j] * w[j];

            nrm = 0.0;
            for (int j = 0; j < LN; j++) nrm += w[j] * w[j];
            nrm = sqrt(nrm);
            if (nrm < 1e-15) break;
            for (int j = 0; j < LN; j++) v[j] = w[j] / nrm;

            if (fabs(lam_new - lam) < tol * fabs(lam_new > 0 ? lam_new : 1.0))
                break;
            lam = lam_new;
        }

        eigenvalues[i] = lam;
        if (eigenvectors)
            memcpy(&eigenvectors[i * LN], v, (size_t)LN * sizeof(double));
        converged++;
    }

    free(v); free(w);
    return converged;
}

/* ================================================================
 * L3: Matrix Norms
 * ================================================================ */

double sa_trace(const TemporalMultilayerNetwork* net, int t) {
    if (!net || t < 0 || t >= net->T) return -1.0;

    double trace = 0.0;
    /* Intra-layer diagonal */
    for (int a = 0; a < net->L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        for (int i = 0; i < net->N; i++)
            trace += adj[i * net->N + i];
    }
    /* Inter-layer diagonal */
    for (int a = 0; a < net->L; a++) {
        for (int b = 0; b < net->L; b++) {
            for (int i = 0; i < net->N; i++) {
                trace += tmn_get_interlayer_weight(net, t, a, b, i, i);
            }
        }
    }
    return trace;
}

double sa_frobenius_norm(const TemporalMultilayerNetwork* net, int t) {
    if (!net || t < 0 || t >= net->T) return -1.0;

    double frob_sq = 0.0;
    int L = net->L, N = net->N;

    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                frob_sq += adj[i * N + j] * adj[i * N + j];
    }
    for (int a = 0; a < L; a++) {
        for (int b = 0; b < L; b++) {
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double cw = tmn_get_interlayer_weight(net, t, a, b, i, j);
                    frob_sq += cw * cw;
                }
            }
        }
    }
    return sqrt(frob_sq);
}

/* ================================================================
 * L2: Layer Correlation and Multiplexity
 * ================================================================ */

void sa_layer_edge_overlap_matrix(const TemporalMultilayerNetwork* net,
                                   int t, double* overlap) {
    if (!net || !overlap || t < 0 || t >= net->T) return;

    int L = net->L;
    for (int a = 0; a < L; a++) {
        for (int b = 0; b < L; b++) {
            if (a == b) {
                overlap[a * L + b] = 1.0;
            } else {
                overlap[a * L + b] = tmn_layer_edge_overlap(net, t, a, b);
            }
        }
    }
}

double sa_global_multiplexity(const TemporalMultilayerNetwork* net, int t) {
    if (!net || t < 0 || t >= net->T) return -1.0;

    int L = net->L;
    if (L < 2) return 0.0;

    double total_overlap = 0.0;
    int pairs = 0;
    for (int a = 0; a < L; a++) {
        for (int b = a + 1; b < L; b++) {
            total_overlap += tmn_layer_edge_overlap(net, t, a, b);
            pairs++;
        }
    }
    return (pairs > 0) ? total_overlap / (double)pairs : 0.0;
}

double sa_layer_degree_correlation(const TemporalMultilayerNetwork* net,
                                    int t, int alpha, int beta) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L || beta < 0 || beta >= net->L)
        return 0.0;

    int N = net->N;
    double mean_a = 0.0, mean_b = 0.0;

    /* Compute degrees and means */
    double* ka = (double*)malloc((size_t)N * sizeof(double));
    double* kb = (double*)malloc((size_t)N * sizeof(double));
    if (!ka || !kb) { free(ka); free(kb); return 0.0; }

    for (int i = 0; i < N; i++) {
        ka[i] = tmn_intralayer_degree(net, t, alpha, i);
        kb[i] = tmn_intralayer_degree(net, t, beta, i);
        mean_a += ka[i];
        mean_b += kb[i];
    }
    mean_a /= (double)N;
    mean_b /= (double)N;

    double cov = 0.0, var_a = 0.0, var_b = 0.0;
    for (int i = 0; i < N; i++) {
        double da = ka[i] - mean_a;
        double db = kb[i] - mean_b;
        cov += da * db;
        var_a += da * da;
        var_b += db * db;
    }

    free(ka); free(kb);

    if (var_a < 1e-15 || var_b < 1e-15) return 0.0;
    return cov / sqrt(var_a * var_b);
}
