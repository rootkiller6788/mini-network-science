/*
 * multilayer_centrality.c — Centrality Measures for Multilayer Networks
 *
 * L3/L5 Implementations:
 *   - Multilayer degree centrality (vector and scalar)
 *   - Eigenvector centrality (power iteration on supra-adjacency)
 *   - Multilayer PageRank (De Domenico formalism)
 *   - Versatility (layer-variance of PageRank)
 *   - Betweenness centrality (Brandes on supra-graph)
 *   - Katz centrality (iterative)
 *   - Layer importance and coupling strength
 *   - Time-averaged and burstiness-weighted centrality
 *
 * References: see multilayer_centrality.h
 */

#include "multilayer_centrality.h"
#include "temporal_path.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================
 * L3: Multilayer Degree Centrality
 * ================================================================ */

void mc_intralayer_degree_vector(const TemporalMultilayerNetwork* net,
                                  int t, int i, double* out_deg) {
    if (!net || !out_deg || t < 0 || t >= net->T || i < 0 || i >= net->N)
        return;

    for (int a = 0; a < net->L; a++) {
        out_deg[a] = tmn_intralayer_degree(net, t, a, i);
    }
}

double mc_multilayer_degree(const TemporalMultilayerNetwork* net,
                            int t, int i) {
    if (!net || t < 0 || t >= net->T || i < 0 || i >= net->N) return -1.0;

    double deg = 0.0;
    for (int a = 0; a < net->L; a++) {
        deg += tmn_intralayer_degree(net, t, a, i);
    }
    /* Inter-layer coupling contributions (diagonal coupling) */
    for (int a = 0; a < net->L; a++) {
        for (int b = a + 1; b < net->L; b++) {
            double cw = tmn_get_interlayer_weight(net, t, a, b, i, i);
            if (cw > 0.0) deg += 2.0 * cw;
        }
    }
    return deg;
}

void mc_all_multilayer_degrees(const TemporalMultilayerNetwork* net,
                               int t, double* out_deg, double* out_inter) {
    if (!net || t < 0 || t >= net->T) return;
    for (int i = 0; i < net->N; i++) {
        double intra = 0.0, inter = 0.0;
        for (int a = 0; a < net->L; a++) {
            intra += tmn_intralayer_degree(net, t, a, i);
        }
        for (int a = 0; a < net->L; a++) {
            for (int b = a + 1; b < net->L; b++) {
                double cw = tmn_get_interlayer_weight(net, t, a, b, i, i);
                if (cw > 0.0) inter += 2.0 * cw;
            }
        }
        if (out_deg) out_deg[i] = intra + inter;
        if (out_inter) out_inter[i] = inter;
    }
}

/* ================================================================
 * L5: Eigenvector Centrality via Power Iteration
 * ================================================================ */

/* Supra-adjacency mat-vec for eigenvector computation */
static void _supra_matvec_ev(const TemporalMultilayerNetwork* net, int t,
                              const double* x, double* y) {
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
    /* Inter-layer coupling */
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

int mc_eigenvector_centrality(const TemporalMultilayerNetwork* net,
                               int t, double* eig_centrality,
                               int max_iter, double tol) {
    if (!net || !eig_centrality || t < 0 || t >= net->T ||
        max_iter <= 0 || tol <= 0.0) return -1;

    int LN = net->L * net->N;
    double* v = (double*)malloc((size_t)LN * sizeof(double));
    double* w = (double*)malloc((size_t)LN * sizeof(double));
    if (!v || !w) { free(v); free(w); return -1; }

    /* Initialize with 1/LN */
    for (int k = 0; k < LN; k++) v[k] = 1.0 / (double)LN;

    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        _supra_matvec_ev(net, t, v, w);

        /* Compute norm */
        double norm = 0.0;
        for (int k = 0; k < LN; k++) norm += w[k] * w[k];
        norm = sqrt(norm);
        if (norm < 1e-15) { free(v); free(w); return -1; }

        /* Normalize */
        for (int k = 0; k < LN; k++) w[k] /= norm;

        /* Check convergence */
        double diff = 0.0;
        for (int k = 0; k < LN; k++) {
            double d = w[k] - v[k];
            diff += d * d;
        }
        memcpy(v, w, (size_t)LN * sizeof(double));
        if (sqrt(diff) < tol) break;
    }

    memcpy(eig_centrality, v, (size_t)LN * sizeof(double));
    free(v); free(w);
    return iter + 1;
}

void mc_marginal_eigenvector_centrality(const TemporalMultilayerNetwork* net,
                                         int t, double* marg_centrality,
                                         int max_iter, double tol) {
    if (!net || !marg_centrality) return;

    int LN = net->L * net->N;
    double* full_ev = (double*)malloc((size_t)LN * sizeof(double));
    if (!full_ev) return;

    mc_eigenvector_centrality(net, t, full_ev, max_iter, tol);

    for (int i = 0; i < net->N; i++) {
        double sum = 0.0;
        for (int a = 0; a < net->L; a++) {
            sum += full_ev[a * net->N + i];
        }
        marg_centrality[i] = sum;
    }
    free(full_ev);
}

/* ================================================================
 * L5: Multilayer PageRank
 * ================================================================ */

int mc_multilayer_pagerank(const TemporalMultilayerNetwork* net,
                           int t, double* pagerank,
                           double d, int max_iter, double tol) {
    if (!net || !pagerank || t < 0 || t >= net->T ||
        d < 0.0 || d >= 1.0 || max_iter <= 0) return -1;

    int L = net->L, N = net->N;
    int LN = L * N;
    double* pr = (double*)malloc((size_t)LN * sizeof(double));
    double* pr_next = (double*)malloc((size_t)LN * sizeof(double));
    if (!pr || !pr_next) { free(pr); free(pr_next); return -1; }

    /* Initialize uniform */
    for (int k = 0; k < LN; k++) pr[k] = 1.0 / (double)LN;

    /* Compute out-degree for each supra-node.
     * Track which nodes have TRUE zero out-degree (isolated). */
    double* out_deg = (double*)malloc((size_t)LN * sizeof(double));
    int* is_zero_deg = (int*)calloc((size_t)LN, sizeof(int));
    if (!out_deg || !is_zero_deg) {
        free(pr); free(pr_next); free(out_deg); free(is_zero_deg);
        return -1;
    }

    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        for (int i = 0; i < N; i++) {
            double deg = 0.0;
            for (int j = 0; j < N; j++)
                deg += adj[i * N + j];
            for (int b = 0; b < L; b++) {
                if (b == a) continue;
                deg += net->snaps[t].coupling[
                    ((a * L + b) * N + i) * N + i];
            }
            int sup = a * N + i;
            if (deg < 1e-15) {
                is_zero_deg[sup] = 1;
                out_deg[sup] = 1.0;  /* avoid division by zero */
            } else {
                out_deg[sup] = deg;
            }
        }
    }

    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        double dangling_sum = 0.0;
        for (int k = 0; k < LN; k++) {
            if (is_zero_deg[k])
                dangling_sum += pr[k];
        }

        for (int a = 0; a < L; a++) {
            const double* adj = net->snaps[t].layers[a].adj;
            for (int i = 0; i < N; i++) {
                int row = a * N + i;
                double sum = 0.0;

                /* Intra-layer contributions */
                for (int j = 0; j < N; j++) {
                    if (adj[j * N + i] > 0.0) { /* incoming from (a,j) */
                        sum += pr[a * N + j] / out_deg[a * N + j];
                    }
                }

                /* Inter-layer contributions */
                for (int b = 0; b < L; b++) {
                    if (b == a) continue;
                    double cw = net->snaps[t].coupling[
                        ((b * L + a) * N + i) * N + i];
                    if (cw > 0.0) {
                        sum += pr[b * N + i] / out_deg[b * N + i];
                    }
                }

                pr_next[row] = (1.0 - d) / (double)LN +
                               d * (sum + dangling_sum / (double)LN);
            }
        }

        /* Check convergence */
        double diff = 0.0;
        for (int k = 0; k < LN; k++) {
            diff += fabs(pr_next[k] - pr[k]);
            pr[k] = pr_next[k];
        }
        if (diff < tol) break;
    }

    /* Normalize output to sum to 1 */
    double total = 0.0;
    for (int k = 0; k < LN; k++) total += pr[k];
    if (total > 1e-15) {
        for (int k = 0; k < LN; k++) pr[k] /= total;
    }

    memcpy(pagerank, pr, (size_t)LN * sizeof(double));
    free(pr); free(pr_next); free(out_deg); free(is_zero_deg);
    return iter + 1;
}

void mc_marginal_pagerank(const TemporalMultilayerNetwork* net,
                          int t, double* marg_pr,
                          double d, int max_iter, double tol) {
    if (!net || !marg_pr) return;

    int LN = net->L * net->N;
    double* full_pr = (double*)malloc((size_t)LN * sizeof(double));
    if (!full_pr) return;

    mc_multilayer_pagerank(net, t, full_pr, d, max_iter, tol);

    for (int i = 0; i < net->N; i++) {
        double sum = 0.0;
        for (int a = 0; a < net->L; a++) {
            sum += full_pr[a * net->N + i];
        }
        marg_pr[i] = sum;
    }
    free(full_pr);
}

void mc_versatility(const TemporalMultilayerNetwork* net,
                    int t, double* versatility,
                    double d, int max_iter, double tol) {
    if (!net || !versatility) return;

    int L = net->L, N = net->N;
    int LN = L * N;
    double* pr = (double*)malloc((size_t)LN * sizeof(double));
    if (!pr) return;

    mc_multilayer_pagerank(net, t, pr, d, max_iter, tol);

    for (int i = 0; i < N; i++) {
        double mean = 0.0;
        for (int a = 0; a < L; a++) mean += pr[a * N + i];
        mean /= (double)L;

        double var = 0.0;
        for (int a = 0; a < L; a++) {
            double diff = pr[a * N + i] - mean;
            var += diff * diff;
        }
        versatility[i] = var / (double)L;
    }
    free(pr);
}

/* ================================================================
 * L5: Katz Centrality
 * ================================================================ */

int mc_katz_centrality(const TemporalMultilayerNetwork* net,
                        int t, double* katz,
                        double alpha, double beta,
                        int max_iter, double tol) {
    if (!net || !katz || t < 0 || t >= net->T ||
        alpha <= 0.0 || beta <= 0.0 || max_iter <= 0) return -1;

    int LN = net->L * net->N;
    double* x = (double*)malloc((size_t)LN * sizeof(double));
    double* y = (double*)malloc((size_t)LN * sizeof(double));
    if (!x || !y) { free(x); free(y); return -1; }

    /* Initialize with beta */
    for (int k = 0; k < LN; k++) x[k] = beta;

    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        _supra_matvec_ev(net, t, x, y);

        double diff = 0.0;
        for (int k = 0; k < LN; k++) {
            double new_val = alpha * y[k] + beta;
            diff += fabs(new_val - x[k]);
            x[k] = new_val;
        }
        if (diff < tol) break;
    }

    memcpy(katz, x, (size_t)LN * sizeof(double));
    free(x); free(y);
    return iter + 1;
}

/* ================================================================
 * L2: Layer Importance & Coupling
 * ================================================================ */

double mc_layer_importance(const TemporalMultilayerNetwork* net,
                           int t, int alpha) {
    if (!net || t < 0 || t >= net->T || alpha < 0 || alpha >= net->L)
        return -1.0;

    double total_weight = 0.0;
    const double* adj = net->snaps[t].layers[alpha].adj;
    for (int i = 0; i < net->N; i++)
        for (int j = 0; j < net->N; j++)
            total_weight += adj[i * net->N + j];

    /* Normalize by total across all layers */
    double grand_total = 0.0;
    for (int a = 0; a < net->L; a++) {
        const double* a_adj = net->snaps[t].layers[a].adj;
        for (int i = 0; i < net->N; i++)
            for (int j = 0; j < net->N; j++)
                grand_total += a_adj[i * net->N + j];
    }

    return (grand_total > 0.0) ? total_weight / grand_total : 0.0;
}

double mc_interlayer_coupling_strength(const TemporalMultilayerNetwork* net,
                                        int t, int alpha, int beta) {
    if (!net || t < 0 || t >= net->T ||
        alpha < 0 || alpha >= net->L || beta < 0 || beta >= net->L ||
        alpha == beta) return -1.0;

    double frob_sq = 0.0;
    for (int i = 0; i < net->N; i++) {
        for (int j = 0; j < net->N; j++) {
            double cw = tmn_get_interlayer_weight(net, t, alpha, beta, i, j);
            frob_sq += cw * cw;
        }
    }
    return sqrt(frob_sq) / sqrt((double)net->N);
}

/* ================================================================
 * L5: Betweenness Centrality (Simplified Brandes)
 * ================================================================ */

int mc_multilayer_betweenness(const TemporalMultilayerNetwork* net,
                               int t, double* betweenness,
                               int n_samples) {
    if (!net || !betweenness || t < 0 || t >= net->T) return -1;

    int L = net->L, N = net->N;
    int LN = L * N;

    for (int k = 0; k < LN; k++) betweenness[k] = 0.0;

    /* Determine source nodes: all if n_samples <= 0, else random sample */
    int n_sources = (n_samples > 0 && n_samples < LN) ? n_samples : LN;
    int stride = (LN > n_sources) ? LN / n_sources : 1;

    double* dist = (double*)malloc((size_t)LN * sizeof(double));
    double* sigma = (double*)malloc((size_t)LN * sizeof(double));
    double* delta = (double*)malloc((size_t)LN * sizeof(double));
    int*    q = (int*)malloc((size_t)LN * sizeof(int));
    if (!dist || !sigma || !delta || !q) {
        free(dist); free(sigma); free(delta); free(q); return -1;
    }

    for (int s_idx = 0; s_idx < LN; s_idx += stride) {
        if (s_idx >= LN) break;
        int s = s_idx;

        /* BFS/SSSP from s on supra-graph (unweighted for simplicity) */
        for (int k = 0; k < LN; k++) {
            dist[k] = DBL_MAX;
            sigma[k] = 0.0;
        }
        dist[s] = 0.0;
        sigma[s] = 1.0;

        int q_head = 0, q_tail = 0;
        q[q_tail++] = s;

        while (q_head < q_tail) {
            int v = q[q_head++];
            int v_layer = v / N, v_node = v % N;

            /* Intra-layer neighbors */
            const double* adj = net->snaps[t].layers[v_layer].adj;
            for (int nb = 0; nb < N; nb++) {
                if (nb != v_node && adj[v_node * N + nb] > 0.0) {
                    int w = v_layer * N + nb;
                    if (dist[w] > dist[v] + 1.0) {
                        dist[w] = dist[v] + 1.0;
                        sigma[w] = sigma[v];
                        q[q_tail++] = w;
                    } else if (dist[w] == dist[v] + 1.0) {
                        sigma[w] += sigma[v];
                    }
                }
            }

            /* Inter-layer neighbors */
            for (int lb = 0; lb < L; lb++) {
                if (lb == v_layer) continue;
                double cw = net->snaps[t].coupling[
                    ((v_layer * L + lb) * N + v_node) * N + v_node];
                if (cw > 0.0) {
                    int w = lb * N + v_node;
                    if (dist[w] > dist[v] + 1.0) {
                        dist[w] = dist[v] + 1.0;
                        sigma[w] = sigma[v];
                        q[q_tail++] = w;
                    } else if (dist[w] == dist[v] + 1.0) {
                        sigma[w] += sigma[v];
                    }
                }
            }
        }

        /* Accumulate Brandes delta */
        for (int k = 0; k < LN; k++) delta[k] = 0.0;

        /* Process in reverse BFS order */
        for (int k = q_tail - 1; k >= 0; k--) {
            int w = q[k];
            int w_layer = w / N, w_node = w % N;
            double coeff = (1.0 + delta[w]) / (sigma[w] + 1e-15);

            /* Predecessors: intra-layer */
            const double* adj = net->snaps[t].layers[w_layer].adj;
            for (int nb = 0; nb < N; nb++) {
                if (nb != w_node && adj[nb * N + w_node] > 0.0) {
                    int v = w_layer * N + nb;
                    if (dist[v] + 1.0 == dist[w]) {
                        delta[v] += sigma[v] * coeff;
                    }
                }
            }
            /* Inter-layer predecessors */
            for (int lb = 0; lb < L; lb++) {
                if (lb == w_layer) continue;
                double cw = net->snaps[t].coupling[
                    ((lb * L + w_layer) * N + w_node) * N + w_node];
                if (cw > 0.0) {
                    int v = lb * N + w_node;
                    if (dist[v] + 1.0 == dist[w]) {
                        delta[v] += sigma[v] * coeff;
                    }
                }
            }

            if (w != s) betweenness[w] += delta[w];
        }
    }

    free(dist); free(sigma); free(delta); free(q);
    return 0;
}

int mc_temporal_betweenness(const TemporalMultilayerNetwork* net,
                             double* betweenness,
                             int n_samples) {
    /* Average betweenness across time */
    if (!net || !betweenness) return -1;

    int LN = net->L * net->N;
    for (int k = 0; k < LN; k++) betweenness[k] = 0.0;

    double* temp_betw = (double*)malloc((size_t)LN * sizeof(double));
    if (!temp_betw) return -1;

    for (int t = 0; t < net->T; t++) {
        if (mc_multilayer_betweenness(net, t, temp_betw, n_samples) == -1)
            continue;
        for (int k = 0; k < LN; k++)
            betweenness[k] += temp_betw[k];
    }
    /* Normalize */
    for (int k = 0; k < LN; k++)
        betweenness[k] /= (double)net->T;

    free(temp_betw);
    return 0;
}

/* ================================================================
 * L5: Time-Averaged & Burstiness-Weighted
 * ================================================================ */

void mc_time_averaged_degree(const TemporalMultilayerNetwork* net,
                             double* out_deg) {
    if (!net || !out_deg) return;
    for (int i = 0; i < net->N; i++) {
        double sum = 0.0;
        for (int t = 0; t < net->T; t++) {
            sum += mc_multilayer_degree(net, t, i);
        }
        out_deg[i] = sum / (double)net->T;
    }
}

void mc_burstiness_weighted_centrality(const TemporalMultilayerNetwork* net,
                                        double* out_cent,
                                        double d, int max_iter, double tol) {
    if (!net || !out_cent) return;

    int LN = net->L * net->N;
    double* cent_t = (double*)malloc((size_t)LN * sizeof(double));
    if (!cent_t) return;

    for (int k = 0; k < LN; k++) out_cent[k] = 0.0;
    double total_weight = 0.0;

    for (int t = 0; t < net->T; t++) {
        mc_multilayer_pagerank(net, t, cent_t, d, max_iter, tol);

        /* Burstiness weight: average burstiness across all layers */
        double bw = 0.0;
        for (int a = 0; a < net->L; a++) {
            bw += tp_layer_burstiness(net, a);
        }
        bw = (bw / (double)net->L) + 1.0; /* shift to positive */

        for (int k = 0; k < LN; k++)
            out_cent[k] += bw * cent_t[k];
        total_weight += bw;
    }

    if (total_weight > 0.0) {
        for (int k = 0; k < LN; k++)
            out_cent[k] /= total_weight;
    }

    free(cent_t);
}