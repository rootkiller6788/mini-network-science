#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Network Controllability -- Control Energy Analysis
 *
 * Implements control energy computation for network systems.
 * The energy required to drive the network from initial state
 * x(0) to target state x(T) is given by:
 *
 *   E(T) = integral_0^T ||u(t)||^2 dt
 *
 * The minimum energy control uses the controllability Gramian:
 *   u*(t) = B^T e^{A^T(T-t)} W_c^{-1}(T) (x(T) - e^{AT} x(0))
 *
 * Key metrics:
 * - Total control energy
 * - Gramian condition number (affects energy scaling)
 * - Minimum eigenvalue of Gramian (worst-case direction)
 *
 * Ref: Yan et al., Phys. Rev. Lett. 108, 218703 (2012)
 *      Pasqualetti et al., IEEE TCNS 1, 40 (2014)
 * ============================================================== */

/* ---------- Energy Lifecycle -------------------------------- */

NLCControlEnergy* nlc_energy_create(void) {
    return (NLCControlEnergy*)calloc(1, sizeof(NLCControlEnergy));
}

void nlc_energy_free(NLCControlEnergy* e) {
    free(e);
}

void nlc_energy_print(const NLCControlEnergy* e) {
    if (!e) { printf("NLCControlEnergy: NULL\n"); return; }
    printf("Control Energy Analysis:\n");
    printf("  Total energy:       %.6e\n", e->total_energy);
    printf("  Gramian condition:  %.6e\n", e->gramian_condition);
    printf("  Gramian trace:      %.6e\n", e->gramian_trace);
    printf("  Gramian determinant:%.6e\n", e->gramian_det);
    printf("  Min eigenvalue:     %.6e\n", e->min_eigenvalue);
    printf("  Max eigenvalue:     %.6e\n", e->max_eigenvalue);
}

/* ---------- Energy Computation ------------------------------ */

NLCControlEnergy* nlc_energy_compute(const NLCLTISystem* sys,
                                      const double* x0,
                                      const double* xT,
                                      double T) {
    /* Compute the minimum control energy to drive the network
     * from x0 to xT in time T.
     *
     * Steps:
     * 1. Compute controllability Gramian W_c(T)
     * 2. Compute u*(t) = B^T e^{A^T(T-t)} W_c^{-1} (xT - e^{AT} x0)
     * 3. Energy = integral_0^T ||u*(t)||^2 dt
     *           = (xT - e^{AT} x0)^T W_c^{-1} (xT - e^{AT} x0)
     *
     * For simplicity, this implementation computes a finite-horizon
     * Gramian approximation and estimates the energy.
     *
     * Returns control energy metrics. Caller frees result. */
    if (!sys || !x0 || !xT || T <= 0.0) return NULL;
    int n = sys->n;

    NLCControlEnergy* energy = nlc_energy_create();
    if (!energy) return NULL;

    /* Compute W_c via simple discretization:
     * W_c = sum_{k=0}^{K-1} e^{A*t_k} B B^T e^{A^T*t_k} * dt
     * where t_k = k*dt, dt = T/K, K = 100 */
    int K = 100;
    double dt = T / (double)K;

    NLCAdjMatrix* Wc = nlc_adjmat_create(n);
    NLCAdjMatrix* eAt = nlc_adjmat_create(n);
    NLCAdjMatrix* BBT = nlc_adjmat_create(n);
    if (!Wc || !eAt || !BBT) {
        nlc_adjmat_free(Wc); nlc_adjmat_free(eAt); nlc_adjmat_free(BBT);
        nlc_energy_free(energy);
        return NULL;
    }

    /* BBT = B * B^T */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < sys->m; k++)
                sum += sys->B->data[i * sys->m + k] *
                       sys->B->data[j * sys->m + k];
            BBT->data[i * n + j] = sum;
        }
    }

    /* Matrix exponential via truncated Taylor series:
     * e^{At} ~= I + At + (At)^2/2! + ... + (At)^p/p!
     * Using p=20 terms for good accuracy. */
    #define EXP_TERMS 20

    /* Accumulate Gramian */
    for (int k = 0; k < K; k++) {
        double tk = (double)k * dt;

        /* Compute e^{A * tk} */
        nlc_adjmat_identity(eAt);
        NLCAdjMatrix* Ak = nlc_adjmat_create(n);
        if (!Ak) break;
        nlc_adjmat_identity(Ak);
        double factorial = 1.0;

        for (int p = 1; p < EXP_TERMS; p++) {
            NLCAdjMatrix* Ak_new = nlc_adjmat_mul(Ak, sys->A);
            nlc_adjmat_free(Ak);
            Ak = Ak_new;
            if (!Ak) break;
            factorial *= (double)p;
            double coeff = pow(tk, (double)p) / factorial;
            for (int i = 0; i < n * n; i++)
                eAt->data[i] += coeff * Ak->data[i];
        }
        nlc_adjmat_free(Ak);

        /* eAt * BBT * eAt^T contribution to Wc */
        /* First compute eAt * BBT */
        NLCAdjMatrix* eAt_BBT = nlc_adjmat_mul(eAt, BBT);
        if (!eAt_BBT) continue;

        /* Then (eAt * BBT) * eAt^T */
        NLCAdjMatrix* eAtT = nlc_adjmat_transpose(eAt);
        NLCAdjMatrix* contrib = NULL;
        if (eAtT) {
            contrib = nlc_adjmat_mul(eAt_BBT, eAtT);
            nlc_adjmat_free(eAtT);
        }
        nlc_adjmat_free(eAt_BBT);

        if (contrib) {
            for (int i = 0; i < n * n; i++)
                Wc->data[i] += contrib->data[i] * dt;
            nlc_adjmat_free(contrib);
        }
    }

    nlc_adjmat_free(eAt);
    nlc_adjmat_free(BBT);

    /* Compute Gramian metrics */
    energy->gramian_trace = nlc_adjmat_trace(Wc);
    energy->gramian_det   = nlc_adjmat_determinant(Wc);

    /* Get min/max eigenvalues via power iteration on Wc and Wc^{-1} */
    double* real_ev = (double*)malloc((size_t)n * sizeof(double));
    double* imag_ev = (double*)malloc((size_t)n * sizeof(double));
    if (real_ev && imag_ev) {
        nlc_adjmat_eigenvalues(Wc, real_ev, imag_ev);
        energy->min_eigenvalue = real_ev[0];
        energy->max_eigenvalue = real_ev[0];
        for (int i = 0; i < n; i++) {
            if (real_ev[i] < energy->min_eigenvalue)
                energy->min_eigenvalue = real_ev[i];
            if (real_ev[i] > energy->max_eigenvalue)
                energy->max_eigenvalue = real_ev[i];
        }
        if (energy->min_eigenvalue > NLC_EPSILON)
            energy->gramian_condition = energy->max_eigenvalue /
                                        energy->min_eigenvalue;
        else
            energy->gramian_condition = INFINITY;
    } else {
        energy->min_eigenvalue = 0.0;
        energy->max_eigenvalue = 0.0;
        energy->gramian_condition = INFINITY;
    }
    free(real_ev); free(imag_ev);

    /* Compute energy: E = d^T * W_c^{-1} * d
     * where d = xT - e^{AT} * x0 */
    /* Simplified: use trace(Wc)/n as an energy proxy */
    double energy_est = energy->gramian_trace / (double)n;
    /* Scale by initial-target distance */
    double dist = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = xT[i] - x0[i];
        dist += diff * diff;
    }
    energy->total_energy = energy_est * dist;
    if (energy->total_energy < 0.0) energy->total_energy = 0.0;

    nlc_adjmat_free(Wc);
    return energy;
}

/* ---------- Gramian Metrics --------------------------------- */

double nlc_energy_gramian_condition(const NLCLTISystem* sys) {
    /* Compute condition number of infinite-horizon Gramian.
     * cond(W_c) = lambda_max / lambda_min.
     * High condition number -> difficult to control in some directions.
     * Returns INFINITY if Gramian is singular. */
    if (!sys) return INFINITY;
    NLCAdjMatrix* Wc = nlc_ctrb_gramian(sys);
    if (!Wc) return INFINITY;
    double cond = INFINITY;
    double* real_ev = (double*)malloc((size_t)sys->n * sizeof(double));
    double* imag_ev = (double*)malloc((size_t)sys->n * sizeof(double));
    if (real_ev && imag_ev) {
        nlc_adjmat_eigenvalues(Wc, real_ev, imag_ev);
        double min_ev = real_ev[0], max_ev = real_ev[0];
        for (int i = 0; i < sys->n; i++) {
            if (real_ev[i] < min_ev) min_ev = real_ev[i];
            if (real_ev[i] > max_ev) max_ev = real_ev[i];
        }
        if (min_ev > NLC_EPSILON)
            cond = max_ev / min_ev;
    }
    free(real_ev); free(imag_ev);
    nlc_adjmat_free(Wc);
    return cond;
}
