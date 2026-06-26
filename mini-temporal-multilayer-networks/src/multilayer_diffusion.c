/*
 * multilayer_diffusion.c — Diffusion and Dynamics on Multilayer Networks
 *
 * L3/L5 Implementations:
 *   - Supra-Laplacian construction
 *   - Euler / RK4 integration of continuous-time diffusion
 *   - Discrete-time diffusion
 *   - Fiedler eigenvalue (algebraic connectivity)
 *   - Spectral radius of supra-Laplacian
 *   - Super-diffusion threshold detection
 *   - Layer mixing time and coherence
 *   - Temporal (piecewise) diffusion
 *   - Epidemic threshold on multilayer
 *
 * References: see multilayer_diffusion.h
 */

#include "multilayer_diffusion.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================
 * L3: Supra-Laplacian Construction
 * ================================================================ */

void md_build_supra_laplacian(const TemporalMultilayerNetwork* net,
                               int t, double D_x, double* out_L) {
    if (!net || !out_L || t < 0 || t >= net->T) return;

    int L = net->L, N = net->N;
    int LN = L * N;
    memset(out_L, 0, (size_t)(LN * LN) * sizeof(double));

    /* Intra-layer Laplacian blocks */
    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        /* Compute degree of each node in this layer */
        double* deg = (double*)calloc((size_t)N, sizeof(double));
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                deg[i] += adj[i * N + j];

        int base_a = a * N;
        for (int i = 0; i < N; i++) {
            int row = (base_a + i) * LN;
            for (int j = 0; j < N; j++) {
                int col = base_a + j;
                if (i == j) {
                    /* L_{ii} = deg(i) - A_{ii} (A_{ii}=0 for simple graphs) */
                    out_L[row + col] = deg[i];
                } else {
                    /* L_{ij} = -A_{ij} */
                    out_L[row + col] = -adj[i * N + j];
                }
            }
            /* Add inter-layer coupling to diagonal */
            out_L[row + (base_a + i)] += D_x * (double)(L - 1);
        }
        free(deg);
    }

    /* Inter-layer coupling: -D_x for same node across layers */
    for (int a = 0; a < L; a++) {
        for (int b = 0; b < L; b++) {
            if (a == b) continue;
            for (int i = 0; i < N; i++) {
                int row = (a * N + i) * LN;
                int col = b * N + i;
                out_L[row + col] = -D_x;
            }
        }
    }
}

void md_build_transition_matrix(const TemporalMultilayerNetwork* net,
                                 int t, double D_x, double eps,
                                 double* out_P) {
    if (!net || !out_P || t < 0 || t >= net->T) return;

    int LN = net->L * net->N;
    double* L = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    if (!L) return;

    md_build_supra_laplacian(net, t, D_x, L);

    /* P = I - eps * L */
    for (int i = 0; i < LN; i++) {
        int row = i * LN;
        for (int j = 0; j < LN; j++) {
            out_P[row + j] = -eps * L[row + j];
        }
        out_P[row + i] += 1.0; /* I - eps*L */
    }

    free(L);
}

/* ================================================================
 * L5: Continuous-Time Diffusion
 * ================================================================ */

/* Helper: multiply supra-Laplacian by vector */
static void _L_matvec(const TemporalMultilayerNetwork* net, int t,
                       double D_x, const double* x, double* y) {
    int L = net->L, N = net->N;
    int LN = L * N;
    memset(y, 0, (size_t)LN * sizeof(double));

    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        for (int i = 0; i < N; i++) {
            double deg_i = 0.0;
            for (int j = 0; j < N; j++) deg_i += adj[i * N + j];
            y[a * N + i] = deg_i * x[a * N + i];

            for (int j = 0; j < N; j++) {
                y[a * N + i] -= adj[i * N + j] * x[a * N + j];
            }

            /* Inter-layer diffusion */
            y[a * N + i] += D_x * (double)(L - 1) * x[a * N + i];
            for (int b = 0; b < L; b++) {
                if (b != a)
                    y[a * N + i] -= D_x * x[b * N + i];
            }
        }
    }
}

int md_diffuse_euler(const TemporalMultilayerNetwork* net,
                      int t, const double* x0, double* x_out,
                      double t_max, double dt, double D_x) {
    if (!net || !x0 || !x_out || t < 0 || t >= net->T ||
        t_max <= 0.0 || dt <= 0.0) return -1;

    int LN = net->L * net->N;
    double* x = (double*)malloc((size_t)LN * sizeof(double));
    double* dx = (double*)malloc((size_t)LN * sizeof(double));
    if (!x || !dx) { free(x); free(dx); return -1; }

    memcpy(x, x0, (size_t)LN * sizeof(double));

    int n_steps = (int)(t_max / dt);
    for (int step = 0; step < n_steps; step++) {
        /* dx/dt = -L * x */
        _L_matvec(net, t, D_x, x, dx);
        for (int k = 0; k < LN; k++)
            x[k] -= dt * dx[k];
    }

    memcpy(x_out, x, (size_t)LN * sizeof(double));
    free(x); free(dx);
    return n_steps;
}

int md_diffuse_rk4(const TemporalMultilayerNetwork* net,
                    int t, const double* x0, double* x_out,
                    double t_max, double dt, double D_x) {
    if (!net || !x0 || !x_out || t < 0 || t >= net->T ||
        t_max <= 0.0 || dt <= 0.0) return -1;

    int LN = net->L * net->N;
    double* k1 = (double*)malloc((size_t)LN * sizeof(double));
    double* k2 = (double*)malloc((size_t)LN * sizeof(double));
    double* k3 = (double*)malloc((size_t)LN * sizeof(double));
    double* k4 = (double*)malloc((size_t)LN * sizeof(double));
    double* tmp = (double*)malloc((size_t)LN * sizeof(double));
    double* x = (double*)malloc((size_t)LN * sizeof(double));
    if (!k1 || !k2 || !k3 || !k4 || !tmp || !x) {
        free(k1); free(k2); free(k3); free(k4); free(tmp); free(x); return -1;
    }

    memcpy(x, x0, (size_t)LN * sizeof(double));

    int n_steps = (int)(t_max / dt);
    for (int step = 0; step < n_steps; step++) {
        /* k1 = -L * x */
        _L_matvec(net, t, D_x, x, k1);
        for (int k = 0; k < LN; k++) k1[k] = -k1[k];

        /* k2 = -L * (x + dt/2 * k1) */
        for (int k = 0; k < LN; k++) tmp[k] = x[k] + 0.5 * dt * k1[k];
        _L_matvec(net, t, D_x, tmp, k2);
        for (int k = 0; k < LN; k++) k2[k] = -k2[k];

        /* k3 = -L * (x + dt/2 * k2) */
        for (int k = 0; k < LN; k++) tmp[k] = x[k] + 0.5 * dt * k2[k];
        _L_matvec(net, t, D_x, tmp, k3);
        for (int k = 0; k < LN; k++) k3[k] = -k3[k];

        /* k4 = -L * (x + dt * k3) */
        for (int k = 0; k < LN; k++) tmp[k] = x[k] + dt * k3[k];
        _L_matvec(net, t, D_x, tmp, k4);
        for (int k = 0; k < LN; k++) k4[k] = -k4[k];

        /* x += dt/6 * (k1 + 2*k2 + 2*k3 + k4) */
        for (int k = 0; k < LN; k++)
            x[k] += (dt / 6.0) * (k1[k] + 2.0*k2[k] + 2.0*k3[k] + k4[k]);
    }

    memcpy(x_out, x, (size_t)LN * sizeof(double));
    free(k1); free(k2); free(k3); free(k4); free(tmp); free(x);
    return n_steps;
}

double md_diffuse_steady_state(const TemporalMultilayerNetwork* net,
                                int t, const double* x0,
                                double* x_steady) {
    if (!net || !x0 || t < 0 || t >= net->T) return -1.0;

    int LN = net->L * net->N;
    double mean = 0.0;
    for (int k = 0; k < LN; k++) mean += x0[k];
    mean /= (double)LN;

    if (x_steady) {
        for (int k = 0; k < LN; k++) x_steady[k] = mean;
    }
    return mean;
}

/* ================================================================
 * L5: Discrete-Time Diffusion
 * ================================================================ */

int md_diffuse_discrete(const TemporalMultilayerNetwork* net,
                         int t, const double* x0, double* x_out,
                         int n_steps, double epsilon, double D_x) {
    if (!net || !x0 || !x_out || t < 0 || t >= net->T ||
        n_steps <= 0 || epsilon <= 0.0) return -1;

    int LN = net->L * net->N;
    double* P = (double*)malloc((size_t)(LN * LN) * sizeof(double));
    double* x = (double*)malloc((size_t)LN * sizeof(double));
    double* x_new = (double*)malloc((size_t)LN * sizeof(double));
    if (!P || !x || !x_new) { free(P); free(x); free(x_new); return -1; }

    md_build_transition_matrix(net, t, D_x, epsilon, P);
    memcpy(x, x0, (size_t)LN * sizeof(double));

    for (int step = 0; step < n_steps; step++) {
        for (int i = 0; i < LN; i++) {
            double sum = 0.0;
            int row = i * LN;
            for (int j = 0; j < LN; j++)
                sum += P[row + j] * x[j];
            x_new[i] = sum;
        }
        memcpy(x, x_new, (size_t)LN * sizeof(double));
    }

    memcpy(x_out, x, (size_t)LN * sizeof(double));
    free(P); free(x); free(x_new);
    return 0;
}

/* ================================================================
 * L4: Spectral Properties — Power Iteration
 * ================================================================ */

/* Power iteration for largest eigenvalue of supra-Laplacian */
double md_spectral_radius_laplacian(const TemporalMultilayerNetwork* net,
                                     int t, double D_x,
                                     int max_iter, double tol) {
    if (!net || t < 0 || t >= net->T || max_iter <= 0) return -1.0;

    int LN = net->L * net->N;
    if (LN <= 0) return -1.0;

    double* v = (double*)malloc((size_t)LN * sizeof(double));
    double* w = (double*)malloc((size_t)LN * sizeof(double));
    if (!v || !w) { free(v); free(w); return -1.0; }

    /* Try with a pseudo-random initialization to avoid orthogonality
     * to the dominant eigenvector */
    for (int k = 0; k < LN; k++)
        v[k] = (double)((k * 6364136223846793005ULL + 1442695040888963407ULL)
                % 1000000) / 1000000.0 - 0.5;

    /* Normalize */
    double nrm2 = 0.0;
    for (int k = 0; k < LN; k++) nrm2 += v[k] * v[k];
    nrm2 = sqrt(nrm2);
    if (nrm2 < 1e-15) { free(v); free(w); return -1.0; }
    for (int k = 0; k < LN; k++) v[k] /= nrm2;

    double lambda = 0.0;
    for (int iter = 0; iter < max_iter; iter++) {
        _L_matvec(net, t, D_x, v, w);

        /* Rayleigh quotient */
        double num = 0.0, den = 0.0;
        for (int k = 0; k < LN; k++) {
            num += v[k] * w[k];
            den += v[k] * v[k];
        }
        double lambda_new = (den > 1e-15) ? num / den : lambda;

        double norm = 0.0;
        for (int k = 0; k < LN; k++) norm += w[k] * w[k];
        norm = sqrt(norm);
        if (norm < 1e-15) break;

        for (int k = 0; k < LN; k++) v[k] = w[k] / norm;

        if (fabs(lambda_new - lambda) < tol * (fabs(lambda_new) + 1e-12)) {
            lambda = lambda_new;
            break;
        }
        lambda = lambda_new;
    }

    free(v); free(w);
    return lambda;
}

/* Fiedler eigenvalue via power iteration with deflation */
double md_fiedler_eigenvalue(const TemporalMultilayerNetwork* net,
                              int t, double D_x,
                              int max_iter, double tol) {
    if (!net || t < 0 || t >= net->T || max_iter <= 0) return -1.0;

    int LN = net->L * net->N;
    double* v = (double*)malloc((size_t)LN * sizeof(double));
    double* w = (double*)malloc((size_t)LN * sizeof(double));
    double* u1 = (double*)malloc((size_t)LN * sizeof(double));
    if (!v || !w || !u1) { free(v); free(w); free(u1); return -1.0; }

    /* First, get the largest eigenvalue and eigenvector (λ_max) */
    double lambda_max = md_spectral_radius_laplacian(net, t, D_x, max_iter, tol);

    /* Compute dominant eigenvector */
    for (int k = 0; k < LN; k++) v[k] = 1.0 / sqrt((double)LN);
    for (int iter = 0; iter < max_iter; iter++) {
        _L_matvec(net, t, D_x, v, w);
        double norm = 0.0;
        for (int k = 0; k < LN; k++) norm += w[k] * w[k];
        norm = sqrt(norm);
        if (norm < 1e-15) break;
        for (int k = 0; k < LN; k++) v[k] = w[k] / norm;

        /* Check convergence */
        _L_matvec(net, t, D_x, v, w);
        double rq = 0.0;
        for (int k = 0; k < LN; k++) rq += v[k] * w[k];
        if (fabs(rq - lambda_max) < tol * lambda_max) break;
    }
    memcpy(u1, v, (size_t)LN * sizeof(double));

    /* Now find second eigenvalue via deflated power iteration */
    /* Initialize random, orthogonalize against u1, iterate */
    for (int k = 0; k < LN; k++) v[k] = (double)(k % 7 + 1) / 7.0;
    /* Orthogonalize */
    double dot = 0.0;
    for (int k = 0; k < LN; k++) dot += v[k] * u1[k];
    for (int k = 0; k < LN; k++) v[k] -= dot * u1[k];
    double norm = 0.0;
    for (int k = 0; k < LN; k++) norm += v[k] * v[k];
    norm = sqrt(norm);
    if (norm > 1e-15)
        for (int k = 0; k < LN; k++) v[k] /= norm;

    double lambda2 = 0.0;
    for (int iter = 0; iter < max_iter; iter++) {
        _L_matvec(net, t, D_x, v, w);
        /* Deflate: w = w - (u1' * w) * lambda_max * u1 */
        double proj = 0.0;
        for (int k = 0; k < LN; k++) proj += u1[k] * w[k];
        for (int k = 0; k < LN; k++) w[k] -= proj * u1[k];

        double nrm = 0.0;
        for (int k = 0; k < LN; k++) nrm += w[k] * w[k];
        nrm = sqrt(nrm);
        if (nrm < 1e-15) break;
        for (int k = 0; k < LN; k++) v[k] = w[k] / nrm;

        /* Rayleigh quotient */
        _L_matvec(net, t, D_x, v, w);
        double num = 0.0, den = 0.0;
        for (int k = 0; k < LN; k++) {
            num += v[k] * w[k];
            den += v[k] * v[k];
        }
        double lambda2_new = (den > 1e-15) ? num / den : 0.0;

        if (fabs(lambda2_new - lambda2) < tol * fabs(lambda2_new > 0.0 ? lambda2_new : 1.0))
            break;
        lambda2 = lambda2_new;
    }

    free(v); free(w); free(u1);
    return lambda2;
}

double md_spectral_gap(const TemporalMultilayerNetwork* net,
                        int t, double D_x,
                        int max_iter, double tol) {
    double lambda_max = md_spectral_radius_laplacian(net, t, D_x, max_iter, tol);
    double lambda2   = md_fiedler_eigenvalue(net, t, D_x, max_iter, tol);

    if (lambda_max <= 0.0 || lambda2 < 0.0) return -1.0;
    return lambda2 / lambda_max;
}

/* ================================================================
 * L5: Super-Diffusion Threshold
 * ================================================================ */

double md_super_diffusion_threshold(const TemporalMultilayerNetwork* net,
                                     int t, int max_iter, double tol) {
    if (!net || t < 0 || t >= net->T) return -1.0;

    /* Bisection search for D_x where spectral gap saturates */
    double D_low = 0.0, D_high = 10.0;

    /* First, find an upper bound */
    double gap_high = md_spectral_gap(net, t, D_high, max_iter, tol);
    double gap_low  = md_spectral_gap(net, t, D_low, max_iter, tol);

    /* Expand upper bound if needed */
    int expand_count = 0;
    while (gap_high > gap_low * 1.01 && expand_count < 20) {
        D_high *= 2.0;
        gap_high = md_spectral_gap(net, t, D_high, max_iter, tol);
        expand_count++;
    }

    /* Bisect */
    for (int iter = 0; iter < 20; iter++) {
        double D_mid = (D_low + D_high) / 2.0;
        double gap_mid = md_spectral_gap(net, t, D_mid, max_iter, tol);

        /* Check if gap has saturated */
        if (fabs(gap_mid - gap_high) / (fabs(gap_high) + 1e-15) < 0.01) {
            D_high = D_mid;
            gap_high = gap_mid;
        } else {
            D_low = D_mid;
            gap_low = gap_mid;
        }

        if (D_high - D_low < tol) break;
    }

    return (D_low + D_high) / 2.0;
}

void md_layer_diffusion_timescales(const TemporalMultilayerNetwork* net,
                                    int t, double* out_tau) {
    if (!net || !out_tau || t < 0 || t >= net->T) return;

    int L = net->L, N = net->N;

    for (int a = 0; a < L; a++) {
        /* Build single-layer Laplacian and compute Fiedler value */
        const double* adj = net->snaps[t].layers[a].adj;
        double* deg = (double*)calloc((size_t)N, sizeof(double));
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                deg[i] += adj[i * N + j];

        /* Power method for single layer (small N typically) */
        double* v = (double*)malloc((size_t)N * sizeof(double));
        double* w = (double*)malloc((size_t)N * sizeof(double));
        if (v && w) {
            for (int i = 0; i < N; i++) v[i] = 1.0 / sqrt((double)N);

            /* Deflate against constant vector */
            double mean_v = 0.0;
            for (int i = 0; i < N; i++) mean_v += v[i];
            mean_v /= (double)N;
            for (int i = 0; i < N; i++) v[i] -= mean_v;

            double lam = 0.0;
            for (int iter = 0; iter < 100; iter++) {
                /* L * v */
                for (int i = 0; i < N; i++) {
                    w[i] = deg[i] * v[i];
                    for (int j = 0; j < N; j++)
                        w[i] -= adj[i * N + j] * v[j];
                }
                double nrm = 0.0;
                for (int i = 0; i < N; i++) nrm += w[i] * w[i];
                nrm = sqrt(nrm);
                if (nrm < 1e-15) break;
                for (int i = 0; i < N; i++) v[i] = w[i] / nrm;

                /* Rayleigh quotient */
                for (int i = 0; i < N; i++) {
                    w[i] = deg[i] * v[i];
                    for (int j = 0; j < N; j++)
                        w[i] -= adj[i * N + j] * v[j];
                }
                double lam_new = 0.0;
                for (int i = 0; i < N; i++) lam_new += v[i] * w[i];
                if (fabs(lam_new - lam) < 1e-8) break;
                lam = lam_new;
            }
            out_tau[a] = (lam > 1e-15) ? 1.0 / lam : DBL_MAX;
            free(v); free(w);
        } else {
            out_tau[a] = -1.0;
            free(v); free(w);
        }
        free(deg);
    }
}

/* ================================================================
 * L2: Layer Mixing Metrics
 * ================================================================ */

double md_layer_mixing_time(const TemporalMultilayerNetwork* net,
                             int t, double D_x, double threshold) {
    if (!net || t < 0 || t >= net->T || threshold <= 0.0) return -1.0;

    int L = net->L, N = net->N;
    int LN = L * N;

    /* Initial state: all mass in layer 0, uniformly distributed */
    double* x0 = (double*)calloc((size_t)LN, sizeof(double));
    if (!x0) return -1.0;
    for (int i = 0; i < N; i++) x0[0 * N + i] = 1.0 / (double)N;

    /* Diffuse and check inter-layer concentration */
    double* x = (double*)malloc((size_t)LN * sizeof(double));
    if (!x) { free(x0); return -1.0; }
    memcpy(x, x0, (size_t)LN * sizeof(double));

    double dt = 0.01;
    double t_cur = 0.0;
    int max_steps = 10000;

    for (int step = 0; step < max_steps; step++) {
        /* Check if layer concentrations are within threshold */
        double max_conc = 0.0, min_conc = 1.0;
        for (int a = 0; a < L; a++) {
            double conc = 0.0;
            for (int i = 0; i < N; i++) conc += x[a * N + i];
            if (conc > max_conc) max_conc = conc;
            if (conc < min_conc) min_conc = conc;
        }
        double target = 1.0 / (double)L;
        if (max_conc - target < threshold && target - min_conc < threshold) {
            free(x0); free(x);
            return t_cur;
        }

        /* Euler step */
        double* dx = (double*)malloc((size_t)LN * sizeof(double));
        if (!dx) break;
        _L_matvec(net, t, D_x, x, dx);
        for (int k = 0; k < LN; k++) x[k] -= dt * dx[k];
        free(dx);
        t_cur += dt;
    }

    free(x0); free(x);
    return t_cur;
}

void md_layer_coherence(const TemporalMultilayerNetwork* net,
                         int t, double D_x, double* coh) {
    if (!net || !coh || t < 0 || t >= net->T) return;

    int L = net->L, N = net->N;
    int LN = L * N;

    /* Diffuse a random initial state to near-equilibrium */
    double* x0 = (double*)malloc((size_t)LN * sizeof(double));
    double* x = (double*)malloc((size_t)LN * sizeof(double));
    if (!x0 || !x) { free(x0); free(x); return; }

    for (int k = 0; k < LN; k++)
        x0[k] = (double)((k * 1103515245 + 12345) % 1000) / 1000.0;

    /* Normalize */
    double sum = 0.0;
    for (int k = 0; k < LN; k++) sum += x0[k];
    for (int k = 0; k < LN; k++) x0[k] /= sum;

    md_diffuse_euler(net, t, x0, x, 10.0, 0.01, D_x);

    /* Compute correlation */
    for (int a = 0; a < L; a++) {
        for (int b = 0; b < L; b++) {
            double mean_a = 0.0, mean_b = 0.0;
            for (int i = 0; i < N; i++) {
                mean_a += x[a * N + i];
                mean_b += x[b * N + i];
            }
            mean_a /= (double)N;
            mean_b /= (double)N;

            double cov = 0.0, var_a = 0.0, var_b = 0.0;
            for (int i = 0; i < N; i++) {
                double da = x[a * N + i] - mean_a;
                double db = x[b * N + i] - mean_b;
                cov += da * db;
                var_a += da * da;
                var_b += db * db;
            }
            coh[a * L + b] = (var_a > 1e-15 && var_b > 1e-15) ?
                             cov / sqrt(var_a * var_b) : 0.0;
        }
    }

    free(x0); free(x);
}

/* ================================================================
 * L5: Temporal Diffusion
 * ================================================================ */

int md_temporal_diffusion(const TemporalMultilayerNetwork* net,
                           const double* x0, double* x_out,
                           double dt_per_step, double D_x) {
    if (!net || !x0 || !x_out || dt_per_step <= 0.0) return -1;

    int LN = net->L * net->N;
    memcpy(x_out, x0, (size_t)LN * sizeof(double));

    for (int t = 0; t < net->T; t++) {
        double* temp = (double*)malloc((size_t)LN * sizeof(double));
        if (!temp) return -1;
        md_diffuse_euler(net, t, x_out, temp, dt_per_step,
                         dt_per_step / 10.0, D_x);
        memcpy(x_out, temp, (size_t)LN * sizeof(double));
        free(temp);
    }
    return 0;
}

/* ================================================================
 * L2: Epidemic Threshold
 * ================================================================ */

double md_epidemic_threshold(const TemporalMultilayerNetwork* net,
                              int t) {
    if (!net || t < 0 || t >= net->T) return -1.0;

    int L = net->L, N = net->N;
    int LN = L * N;

    /* Compute spectral radius of supra-adjacency */
    /* Using power iteration since supra-adjacency is non-negative */

    double* v = (double*)malloc((size_t)LN * sizeof(double));
    double* w = (double*)malloc((size_t)LN * sizeof(double));
    if (!v || !w) { free(v); free(w); return -1.0; }

    for (int k = 0; k < LN; k++) v[k] = 1.0 / sqrt((double)LN);

    double rho = 0.0;
    for (int iter = 0; iter < 200; iter++) {
        /* w = A_supra * v */
        memset(w, 0, (size_t)LN * sizeof(double));
        for (int a = 0; a < L; a++) {
            const double* adj = net->snaps[t].layers[a].adj;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    w[a * N + i] += adj[i * N + j] * v[a * N + j];
                }
            }
        }
        for (int a = 0; a < L; a++) {
            for (int b = 0; b < L; b++) {
                if (a == b) continue;
                const double* cpl = net->snaps[t].coupling;
                for (int i = 0; i < N; i++) {
                    for (int j = 0; j < N; j++) {
                        int cidx = ((a * L + b) * N + i) * N + j;
                        w[a * N + i] += cpl[cidx] * v[b * N + j];
                    }
                }
            }
        }

        double rho_new = 0.0;
        for (int k = 0; k < LN; k++) rho_new += v[k] * w[k];

        double nrm = 0.0;
        for (int k = 0; k < LN; k++) nrm += w[k] * w[k];
        nrm = sqrt(nrm);
        if (nrm < 1e-15) break;
        for (int k = 0; k < LN; k++) v[k] = w[k] / nrm;

        if (fabs(rho_new - rho) < 1e-8) break;
        rho = rho_new;
    }

    free(v); free(w);

    /* λ_c = 1 / ρ */
    return (rho > 1e-15) ? 1.0 / rho : DBL_MAX;
}
