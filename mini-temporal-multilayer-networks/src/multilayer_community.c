/*
 * multilayer_community.c — Community Detection in Multilayer Networks
 *
 * L5 Implementations:
 *   - Multislice modularity (Mucha et al. 2010)
 *   - Generalized Louvain algorithm for multilayer
 *   - Greedy modularity maximization
 *   - Community NMI / loyalty / evolution tracking
 *   - Consensus community detection
 *   - Structural metrics
 *
 * References: see multilayer_community.h
 */

#include "multilayer_community.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================
 * L1: Community Assignment CRUD
 * ================================================================ */

MultilayerCommunity* mc_create_community(int T, int L, int N) {
    if (T <= 0 || L <= 0 || N <= 0) return NULL;

    MultilayerCommunity* comm =
        (MultilayerCommunity*)malloc(sizeof(MultilayerCommunity));
    if (!comm) return NULL;

    comm->T = T;
    comm->L = L;
    comm->N = N;

    size_t total = (size_t)T * (size_t)L * (size_t)N;
    comm->assignments = (int*)calloc(total, sizeof(int));
    if (!comm->assignments) { free(comm); return NULL; }

    comm->n_communities = 1; /* initially one community */
    comm->modularity = 0.0;
    return comm;
}

void mc_destroy_community(MultilayerCommunity* comm) {
    if (!comm) return;
    free(comm->assignments);
    free(comm);
}

int mc_get_community(const MultilayerCommunity* comm,
                     int t, int alpha, int i) {
    if (!comm || t < 0 || t >= comm->T ||
        alpha < 0 || alpha >= comm->L || i < 0 || i >= comm->N)
        return -1;
    return comm->assignments[(t * comm->L + alpha) * comm->N + i];
}

void mc_set_community(MultilayerCommunity* comm,
                      int t, int alpha, int i, int community_id) {
    if (!comm || t < 0 || t >= comm->T ||
        alpha < 0 || alpha >= comm->L || i < 0 || i >= comm->N)
        return;
    comm->assignments[(t * comm->L + alpha) * comm->N + i] = community_id;
}

/* Helper: flat index into assignments */
static inline int _comm_idx(int T_idx, int L_idx, int N_idx, int L, int N) {
    return (T_idx * L + L_idx) * N + N_idx;
}

int mc_count_communities(const MultilayerCommunity* comm) {
    if (!comm) return 0;

    /* Find max community ID + 1 */
    int max_id = -1;
    size_t total = (size_t)comm->T * (size_t)comm->L * (size_t)comm->N;
    for (size_t k = 0; k < total; k++) {
        if (comm->assignments[k] > max_id)
            max_id = comm->assignments[k];
    }

    /* Count distinct IDs */
    int* seen = (int*)calloc((size_t)(max_id + 2), sizeof(int));
    if (!seen) return max_id + 1; /* approximate */

    int distinct = 0;
    for (size_t k = 0; k < total; k++) {
        int cid = comm->assignments[k];
        if (!seen[cid]) {
            seen[cid] = 1;
            distinct++;
        }
    }
    free(seen);
    return distinct;
}

/* ================================================================
 * L5: Multislice Modularity (Mucha et al. 2010)
 * ================================================================ */

double mc_multislice_modularity(const TemporalMultilayerNetwork* net,
                                const MultilayerCommunity* comm,
                                double gamma, double omega) {
    if (!net || !comm) return 0.0;
    if (net->T != comm->T || net->L != comm->L || net->N != comm->N)
        return 0.0;

    int L = net->L, N = net->N, T = net->T;
    double Q = 0.0;
    double two_mu = 0.0; /* total weight */

    /* First pass: compute total weight (including inter-layer coupling) */
    for (int t = 0; t < T; t++) {
        for (int a = 0; a < L; a++) {
            const double* adj = net->snaps[t].layers[a].adj;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    two_mu += adj[i * N + j];
                }
            }
        }
        /* Inter-layer coupling weight */
        for (int a = 0; a < L; a++) {
            for (int b = a + 1; b < L; b++) {
                for (int i = 0; i < N; i++) {
                    double cw = tmn_get_interlayer_weight(net, t, a, b, i, i);
                    two_mu += 2.0 * cw * omega; /* ω-weighted coupling */
                }
            }
        }
    }
    if (two_mu <= 0.0) return 0.0;

    /* Second pass: compute modularity contributions */
    for (int t = 0; t < T; t++) {
        for (int a = 0; a < L; a++) {
            const double* adj = net->snaps[t].layers[a].adj;

            /* Precompute degree per node in this layer */
            double* k = (double*)malloc((size_t)N * sizeof(double));
            for (int i = 0; i < N; i++) {
                k[i] = 0.0;
                for (int j = 0; j < N; j++) k[i] += adj[i * N + j];
            }

            for (int i = 0; i < N; i++) {
                int g_i = mc_get_community(comm, t, a, i);
                for (int j = 0; j < N; j++) {
                    int g_j = mc_get_community(comm, t, a, j);
                    if (g_i == g_j) {
                        double A = adj[i * N + j];
                        double P = gamma * k[i] * k[j] /
                                   (two_mu > 0 ? two_mu : 1.0);
                        Q += A - P;
                    }
                }
            }
            free(k);
        }

        /* Inter-layer coupling term */
        for (int a = 0; a < L; a++) {
            for (int b = a + 1; b < L; b++) {
                for (int i = 0; i < N; i++) {
                    int g_ia = mc_get_community(comm, t, a, i);
                    int g_ib = mc_get_community(comm, t, b, i);
                    if (g_ia == g_ib) {
                        double cw = tmn_get_interlayer_weight(net, t, a, b, i, i);
                        Q += 2.0 * omega * cw;
                    }
                }
            }
        }
    }

    return Q / two_mu;
}

double mc_single_slice_modularity(const TemporalMultilayerNetwork* net,
                                  int t,
                                  const MultilayerCommunity* comm,
                                  double gamma) {
    if (!net || !comm || t < 0 || t >= net->T) return 0.0;

    int L = net->L, N = net->N;
    double Q = 0.0;
    double two_m = 0.0;

    /* Compute total weight */
    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                two_m += adj[i * N + j];
    }
    if (two_m <= 0.0) return 0.0;

    /* Compute modularity */
    for (int a = 0; a < L; a++) {
        const double* adj = net->snaps[t].layers[a].adj;

        double* k = (double*)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) {
            k[i] = 0.0;
            for (int j = 0; j < N; j++) k[i] += adj[i * N + j];
        }

        for (int i = 0; i < N; i++) {
            int g_i = mc_get_community(comm, t, a, i);
            for (int j = 0; j < N; j++) {
                int g_j = mc_get_community(comm, t, a, j);
                if (g_i == g_j) {
                    Q += adj[i * N + j] - gamma * k[i] * k[j] / two_m;
                }
            }
        }
        free(k);
    }
    return Q / two_m;
}

/* ================================================================
 * L5: Generalized Louvain for Multilayer
 * ================================================================ */

MultilayerCommunity* mc_louvain_multilayer(
    const TemporalMultilayerNetwork* net,
    double omega, double gamma, int max_passes) {
    if (!net || max_passes <= 0) return NULL;

    int T = net->T, L = net->L, N = net->N;
    MultilayerCommunity* comm = mc_create_community(T, L, N);
    if (!comm) return NULL;

    /* Initialize: each (t,α,i) in its own community */
    int cid = 0;
    for (int t = 0; t < T; t++) {
        for (int a = 0; a < L; a++) {
            for (int i = 0; i < N; i++) {
                mc_set_community(comm, t, a, i, cid++);
            }
        }
    }
    comm->n_communities = cid;

    int total_supra = T * L * N;
    double best_Q = mc_multislice_modularity(net, comm, gamma, omega);

    for (int pass = 0; pass < max_passes; pass++) {
        int moved = 0;

        /* Phase 1: Local moves */
        for (int t = 0; t < T; t++) {
            for (int a = 0; a < L; a++) {
                for (int i = 0; i < N; i++) {
                    int old_c = mc_get_community(comm, t, a, i);
                    double max_delta_Q = 0.0;
                    int best_c = old_c;

                    /* Consider moving to neighbor communities */
                    const double* adj = net->snaps[t].layers[a].adj;
                    int* candidate_cs = (int*)malloc(
                        (size_t)(N + L + 1) * sizeof(int));
                    int n_cand = 0;

                    /* Current community is always a candidate */
                    candidate_cs[n_cand++] = old_c;

                    /* Communities of intra-layer neighbors */
                    for (int j = 0; j < N; j++) {
                        if (adj[i * N + j] > 0.0) {
                            int nb_c = mc_get_community(comm, t, a, j);
                            int found = 0;
                            for (int k = 0; k < n_cand; k++)
                                if (candidate_cs[k] == nb_c) { found = 1; break; }
                            if (!found) candidate_cs[n_cand++] = nb_c;
                        }
                    }

                    /* Communities of inter-layer coupled nodes */
                    for (int b = 0; b < L; b++) {
                        if (b == a) continue;
                        double cw = tmn_get_interlayer_weight(net, t, a, b, i, i);
                        if (cw > 0.0) {
                            int nb_c = mc_get_community(comm, t, b, i);
                            int found = 0;
                            for (int k = 0; k < n_cand; k++)
                                if (candidate_cs[k] == nb_c) { found = 1; break; }
                            if (!found) candidate_cs[n_cand++] = nb_c;
                        }
                    }

                    /* Try each candidate */
                    for (int k = 0; k < n_cand; k++) {
                        int new_c = candidate_cs[k];
                        if (new_c == old_c) continue;

                        /* Evaluate ΔQ */
                        mc_set_community(comm, t, a, i, new_c);
                        double new_Q = mc_multislice_modularity(net, comm, gamma, omega);
                        double delta_Q = new_Q - best_Q;
                        mc_set_community(comm, t, a, i, old_c); /* revert */

                        if (delta_Q > max_delta_Q) {
                            max_delta_Q = delta_Q;
                            best_c = new_c;
                        }
                    }

                    free(candidate_cs);

                    if (best_c != old_c) {
                        mc_set_community(comm, t, a, i, best_c);
                        moved++;
                    }
                }
            }
        }

        if (moved == 0) break;

        best_Q = mc_multislice_modularity(net, comm, gamma, omega);
    }

    comm->modularity = best_Q;
    comm->n_communities = mc_count_communities(comm);
    return comm;
}

MultilayerCommunity* mc_greedy_assign(
    const TemporalMultilayerNetwork* net,
    double omega, double gamma) {
    return mc_louvain_multilayer(net, omega, gamma, 1); /* single pass */
}

/* ================================================================
 * L5: Temporal Community Tracking
 * ================================================================ */

double mc_community_nmi(const MultilayerCommunity* comm,
                        int t1, int t2) {
    if (!comm || t1 < 0 || t1 >= comm->T || t2 < 0 || t2 >= comm->T)
        return 0.0;

    int L = comm->L, N = comm->N;

    /* Collect community IDs for each time slice */
    /* Compute confusion matrix between partitions */
    /* For simplicity, use node-level agreement averaged over layers */

    double total_agreement = 0.0;
    int pairs = 0;

    for (int a = 0; a < L; a++) {
        /* Count same-community pairs within each time slice */
        int* comm_t1 = (int*)malloc((size_t)N * sizeof(int));
        int* comm_t2 = (int*)malloc((size_t)N * sizeof(int));
        if (!comm_t1 || !comm_t2) { free(comm_t1); free(comm_t2); continue; }

        for (int i = 0; i < N; i++) {
            comm_t1[i] = mc_get_community(comm, t1, a, i);
            comm_t2[i] = mc_get_community(comm, t2, a, i);
        }

        /* Count agreements */
        double a11 = 0, a10 = 0, a01 = 0, a00 = 0;
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                int same1 = (comm_t1[i] == comm_t1[j]) ? 1 : 0;
                int same2 = (comm_t2[i] == comm_t2[j]) ? 1 : 0;
                if (same1 && same2) a11++;
                else if (same1 && !same2) a10++;
                else if (!same1 && same2) a01++;
                else a00++;
            }
        }

        /* Simplified NMI: fraction of agreeing pairs */
        double total = a11 + a10 + a01 + a00;
        if (total > 0) {
            total_agreement += (a11 + a00) / total;
            pairs++;
        }

        free(comm_t1); free(comm_t2);
    }

    return (pairs > 0) ? total_agreement / (double)pairs : 0.0;
}

void mc_node_community_loyalty(const MultilayerCommunity* comm,
                               double* loyalty) {
    if (!comm || !loyalty) return;

    int T = comm->T, L = comm->L, N = comm->N;
    for (int i = 0; i < N; i++) {
        int total_comp = 0;
        int stay_count = 0;

        for (int t = 0; t < T; t++) {
            /* Reference community: most frequent across layers at time t */
            int* layer_c = (int*)malloc((size_t)L * sizeof(int));
            if (!layer_c) continue;
            for (int a = 0; a < L; a++)
                layer_c[a] = mc_get_community(comm, t, a, i);

            /* Count agreement between layers */
            for (int a = 0; a < L; a++) {
                for (int b = a + 1; b < L; b++) {
                    if (layer_c[a] == layer_c[b]) stay_count++;
                    total_comp++;
                }
            }
            free(layer_c);
        }
        loyalty[i] = (total_comp > 0) ?
                     (double)stay_count / (double)total_comp : 0.0;
    }
}

void mc_community_evolution(const MultilayerCommunity* comm,
                            int** mapping, int* n_comm_per_time) {
    if (!comm || !mapping || !n_comm_per_time) return;

    int T = comm->T, L = comm->L, N = comm->N;

    /* Count communities per time slice */
    for (int t = 0; t < T; t++) {
        int max_id = -1;
        for (int a = 0; a < L; a++) {
            for (int i = 0; i < N; i++) {
                int c = mc_get_community(comm, t, a, i);
                if (c > max_id) max_id = c;
            }
        }
        n_comm_per_time[t] = max_id + 1;
    }

    /* Allocate mapping array */
    int max_comm = 0;
    for (int t = 0; t < T; t++)
        if (n_comm_per_time[t] > max_comm) max_comm = n_comm_per_time[t];

    *mapping = (int*)malloc((size_t)(T * max_comm) * sizeof(int));
    if (!*mapping) return;

    /* Initialize to -1 */
    for (int t = 0; t < T; t++)
        for (int c = 0; c < max_comm; c++)
            (*mapping)[t * max_comm + c] = -1;

    /* For each consecutive pair of time slices, map communities */
    for (int t = 0; t < T - 1; t++) {
        int nc1 = n_comm_per_time[t];
        int nc2 = n_comm_per_time[t + 1];

        /* Jaccard overlap matrix */
        for (int c1 = 0; c1 < nc1; c1++) {
            int best_c2 = -1;
            int best_overlap = 0;

            /* Count nodes in c1 */
            int size_c1 = 0;
            for (int a = 0; a < L; a++)
                for (int i = 0; i < N; i++)
                    if (mc_get_community(comm, t, a, i) == c1)
                        size_c1++;

            for (int c2 = 0; c2 < nc2; c2++) {
                int intersect = 0, union_sz = 0;
                for (int a = 0; a < L; a++) {
                    for (int i = 0; i < N; i++) {
                        int in_c1 = (mc_get_community(comm, t, a, i) == c1);
                        int in_c2 = (mc_get_community(comm, t + 1, a, i) == c2);
                        if (in_c1 && in_c2) intersect++;
                        if (in_c1 || in_c2) union_sz++;
                    }
                }
                if (intersect > best_overlap) {
                    best_overlap = intersect;
                    best_c2 = c2;
                }
            }
            (*mapping)[t * max_comm + c1] = best_c2;
        }
    }
}

/* ================================================================
 * L5: Consensus Community Detection
 * ================================================================ */

MultilayerCommunity* mc_consensus_community(
    const TemporalMultilayerNetwork* net,
    double gamma, int n_iterations) {
    if (!net || n_iterations <= 0) return NULL;

    int L = net->L, N = net->N;
    MultilayerCommunity* consensus = mc_create_community(1, L, N);
    if (!consensus) return NULL;

    /* Compute per-layer communities, then build consensus */
    /* For each layer, run Louvain on the time-aggregated adjacency */
    for (int a = 0; a < L; a++) {
        /* Aggregate layer across time */
        double* agg_adj = (double*)calloc((size_t)(N * N), sizeof(double));
        if (!agg_adj) continue;

        for (int t = 0; t < net->T; t++) {
            const double* adj_t = net->snaps[t].layers[a].adj;
            for (int idx = 0; idx < N * N; idx++)
                agg_adj[idx] += adj_t[idx];
        }

        /* Normalize by T */
        for (int idx = 0; idx < N * N; idx++)
            agg_adj[idx] /= (double)net->T;

        /* Simple greedy: assign communities based on thresholded adjacency */
        int cid = 0;
        for (int i = 0; i < N; i++) {
            int assigned = 0;
            for (int j = 0; j < i; j++) {
                if (agg_adj[i * N + j] > 0.5) { /* strong average connection */
                    int cj = mc_get_community(consensus, 0, a, j);
                    mc_set_community(consensus, 0, a, i, cj);
                    assigned = 1;
                    break;
                }
            }
            if (!assigned) {
                mc_set_community(consensus, 0, a, i, cid++);
            }
        }
        free(agg_adj);
    }

    consensus->n_communities = mc_count_communities(consensus);
    consensus->modularity = mc_multislice_modularity(net, consensus, gamma, 0.0);
    return consensus;
}

/* ================================================================
 * L2: Community Structural Metrics
 * ================================================================ */

double mc_mean_community_size(const MultilayerCommunity* comm) {
    if (!comm) return 0.0;

    int n_comm = mc_count_communities(comm);
    if (n_comm == 0) return 0.0;

    size_t total = (size_t)comm->T * (size_t)comm->L * (size_t)comm->N;
    return (double)total / (double)n_comm;
}

int mc_community_size_distribution(const MultilayerCommunity* comm,
                                   int* sizes_out, int max_sizes) {
    if (!comm || !sizes_out || max_sizes <= 0) return 0;

    /* Count occurrences of each community ID */
    size_t total = (size_t)comm->T * (size_t)comm->L * (size_t)comm->N;

    /* First find max community ID */
    int max_id = -1;
    for (size_t k = 0; k < total; k++) {
        if (comm->assignments[k] > max_id)
            max_id = comm->assignments[k];
    }

    int* counts = (int*)calloc((size_t)(max_id + 1), sizeof(int));
    if (!counts) return 0;

    for (size_t k = 0; k < total; k++)
        counts[comm->assignments[k]]++;

    /* Copy to output (sorted descending) */
    int out_count = 0;
    for (int c = 0; c <= max_id && out_count < max_sizes; c++) {
        if (counts[c] > 0) sizes_out[out_count++] = counts[c];
    }

    /* Simple bubble sort descending */
    for (int i = 0; i < out_count - 1; i++) {
        for (int j = i + 1; j < out_count; j++) {
            if (sizes_out[j] > sizes_out[i]) {
                int tmp = sizes_out[i];
                sizes_out[i] = sizes_out[j];
                sizes_out[j] = tmp;
            }
        }
    }

    free(counts);
    return out_count;
}

void mc_communities_per_slice(const MultilayerCommunity* comm,
                              int* n_per_slice) {
    if (!comm || !n_per_slice) return;

    for (int t = 0; t < comm->T; t++) {
        /* Collect unique community IDs in this slice */
        int* seen = (int*)calloc((size_t)(comm->n_communities + 1), sizeof(int));
        if (!seen) { n_per_slice[t] = 0; continue; }

        int count = 0;
        for (int a = 0; a < comm->L; a++) {
            for (int i = 0; i < comm->N; i++) {
                int c = mc_get_community(comm, t, a, i);
                if (!seen[c]) { seen[c] = 1; count++; }
            }
        }
        n_per_slice[t] = count;
        free(seen);
    }
}
