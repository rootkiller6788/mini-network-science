#include "seir_information.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Independent Cascade Model */

IndependentCascade* seir_ic_create(int n_nodes, double** influence_prob) {
    IndependentCascade* ic = (IndependentCascade*)malloc(sizeof(IndependentCascade));
    if (!ic) return NULL;
    memset(ic, 0, sizeof(IndependentCascade));
    ic->n_nodes = n_nodes;
    ic->influence_prob = influence_prob;
    ic->active = (bool*)calloc(n_nodes, sizeof(bool));
    ic->newly_active = (bool*)calloc(n_nodes, sizeof(bool));
    ic->activation_time = (int*)malloc(n_nodes * sizeof(int));
    if (!ic->active || !ic->newly_active || !ic->activation_time) { seir_ic_free(ic); return NULL; }
    for (int i = 0; i < n_nodes; i++) ic->activation_time[i] = -1;
    return ic;
}

void seir_ic_free(IndependentCascade* ic) {
    if (!ic) return;
    free(ic->active); free(ic->newly_active); free(ic->activation_time);
    free(ic->seed_set); free(ic);
}

void seir_ic_set_seeds(IndependentCascade* ic, const int* seeds, int n_seeds) {
    if (!ic) return;
    ic->seed_set = (int*)malloc(n_seeds * sizeof(int));
    ic->n_seeds = n_seeds;
    for (int i = 0; i < n_seeds; i++) {
        ic->seed_set[i] = seeds[i];
        ic->active[seeds[i]] = true;
        ic->newly_active[seeds[i]] = true;
        ic->activation_time[seeds[i]] = 0;
    }
    ic->n_active = n_seeds;
}

void seir_ic_step(IndependentCascade* ic) {
    if (!ic) return;
    bool* next_newly = (bool*)calloc(ic->n_nodes, sizeof(bool));
    if (!next_newly) return;
    int new_activations = 0;
    for (int i = 0; i < ic->n_nodes; i++) {
        if (!ic->newly_active[i]) continue;
        for (int j = 0; j < ic->n_nodes; j++) {
            if (!ic->active[j] && ic->influence_prob[i][j] > 0) {
                if ((double)rand() / RAND_MAX < ic->influence_prob[i][j]) {
                    next_newly[j] = true;
                    new_activations++;
                }
            }
        }
    }
    for (int i = 0; i < ic->n_nodes; i++) {
        if (next_newly[i]) {
            ic->active[i] = true;
            ic->activation_time[i] = ic->activation_time[i] > 0 ? ic->activation_time[i] : 1;
        }
        ic->newly_active[i] = next_newly[i];
    }
    ic->n_active += new_activations;
    free(next_newly);
}

int seir_ic_simulate(IndependentCascade* ic) {
    if (!ic) return 0;
    int prev_active = ic->n_active;
    int stagnant = 0;
    while (stagnant < 100) {
        seir_ic_step(ic);
        if (ic->n_active == prev_active) stagnant++;
        else stagnant = 0;
        prev_active = ic->n_active;
    }
    return ic->n_active;
}

double seir_ic_expected_spread(const IndependentCascade* ic, const int* seeds, int n_seeds, int n_sims) {
    double total = 0.0;
    for (int sim = 0; sim < n_sims; sim++) {
        IndependentCascade* ic_copy = seir_ic_create(ic->n_nodes, ic->influence_prob);
        seir_ic_set_seeds(ic_copy, seeds, n_seeds);
        total += seir_ic_simulate(ic_copy);
        seir_ic_free(ic_copy);
    }
    return total / n_sims;
}

/* Linear Threshold Model */

LinearThreshold* seir_lt_create(int n_nodes) {
    LinearThreshold* lt = (LinearThreshold*)malloc(sizeof(LinearThreshold));
    if (!lt) return NULL;
    memset(lt, 0, sizeof(LinearThreshold));
    lt->n_nodes = n_nodes;
    lt->thresholds = (double*)malloc(n_nodes * sizeof(double));
    lt->active = (bool*)calloc(n_nodes, sizeof(bool));
    lt->activation_sum = (double*)calloc(n_nodes, sizeof(double));
    lt->activation_time = (int*)malloc(n_nodes * sizeof(int));
    if (!lt->thresholds || !lt->active || !lt->activation_sum || !lt->activation_time) {
        seir_lt_free(lt); return NULL;
    }
    for (int i = 0; i < n_nodes; i++) {
        lt->thresholds[i] = 0.5; lt->activation_time[i] = -1;
    }
    return lt;
}

void seir_lt_free(LinearThreshold* lt) {
    if (!lt) return;
    free(lt->thresholds); free(lt->active);
    free(lt->activation_sum); free(lt->activation_time); free(lt);
}

void seir_lt_set_weights(LinearThreshold* lt, double** weights) { if(lt) lt->weights = weights; }
void seir_lt_set_thresholds(LinearThreshold* lt, const double* thresholds) {
    if (lt && thresholds) memcpy(lt->thresholds, thresholds, lt->n_nodes * sizeof(double));
}

void seir_lt_set_seeds(LinearThreshold* lt, const int* seeds, int n_seeds) {
    if (!lt) return;
    for (int i = 0; i < n_seeds; i++) {
        lt->active[seeds[i]] = true;
        lt->activation_time[seeds[i]] = 0;
    }
    lt->n_active = n_seeds;
}

void seir_lt_step(LinearThreshold* lt) {
    if (!lt) return;
    bool* new_active = (bool*)calloc(lt->n_nodes, sizeof(bool));
    if (!new_active) return;
    for (int i = 0; i < lt->n_nodes; i++) {
        if (lt->active[i]) continue;
        double sum = 0.0;
        for (int j = 0; j < lt->n_nodes; j++) {
            if (lt->active[j] && lt->weights && lt->weights[j]) sum += lt->weights[j][i];
        }
        lt->activation_sum[i] = sum;
        if (sum >= lt->thresholds[i]) new_active[i] = true;
    }
    for (int i = 0; i < lt->n_nodes; i++) {
        if (new_active[i]) { lt->active[i] = true; lt->n_active++; }
    }
    free(new_active);
}

int seir_lt_simulate(LinearThreshold* lt) {
    if (!lt) return 0;
    int prev = lt->n_active, stagnant = 0;
    while (stagnant < 100) {
        seir_lt_step(lt);
        if (lt->n_active == prev) stagnant++; else stagnant = 0;
        prev = lt->n_active;
    }
    return lt->n_active;
}

/* DK Rumor Model */

DKRumorModel* seir_dk_rumor_create(double N, double lambda, double alpha) {
    DKRumorModel* m = (DKRumorModel*)malloc(sizeof(DKRumorModel));
    if (!m) return NULL;
    memset(m, 0, sizeof(DKRumorModel));
    m->N = N; m->lambda = lambda; m->alpha = alpha;
    m->S = N - 1; m->I = 1; m->R = 0;
    m->stifling_by_spreader = false;
    return m;
}

void seir_dk_rumor_free(DKRumorModel* m) { if(m)free(m); }

void seir_dk_rumor_step(DKRumorModel* m, double dt) {
    if (!m) return;
    double dS = -m->lambda * m->S * m->I / m->N;
    double dI = m->lambda * m->S * m->I / m->N - m->alpha * m->I * m->R / m->N;
    double dR = m->alpha * m->I * m->R / m->N;
    if (m->stifling_by_spreader) {
        dI -= m->alpha * m->I * (m->I - 1) / m->N;
        dR += m->alpha * m->I * (m->I - 1) / m->N;
    }
    m->S += dS * dt; m->I += dI * dt; m->R += dR * dt;
    if (m->S < 0) m->S = 0; if (m->I < 0) m->I = 0;
}

double seir_dk_rumor_final_size(const DKRumorModel* m) {
    return m ? (m->R / m->N) : 0.0;
}

/* MT Rumor Model */

MTRumorModel* seir_mt_rumor_create(double N, double lambda, double alpha) {
    MTRumorModel* m = (MTRumorModel*)malloc(sizeof(MTRumorModel));
    if (!m) return NULL;
    memset(m, 0, sizeof(MTRumorModel));
    m->N = N; m->lambda = lambda; m->alpha = alpha;
    m->S = N - 1; m->I = 1; m->R = 0;
    return m;
}

void seir_mt_rumor_free(MTRumorModel* m) { if(m)free(m); }

void seir_mt_rumor_step(MTRumorModel* m, double dt) {
    if (!m) return;
    double dS = -m->lambda * m->S * m->I / m->N;
    double dI = m->lambda * m->S * m->I / m->N - m->alpha * m->I * m->R / m->N;
    double dR = m->alpha * m->I * m->R / m->N;
    m->S += dS * dt; m->I += dI * dt; m->R += dR * dt;
    if (m->S < 0) m->S = 0; if (m->I < 0) m->I = 0;
}

double seir_mt_rumor_final_size(const MTRumorModel* m) {
    return m ? (m->R / m->N) : 0.0;
}

/* Info-Disease Coupled Dynamics */

InfoDiseaseCoupled* seir_info_disease_create(EpidemicNetwork* contact, EpidemicNetwork* info) {
    InfoDiseaseCoupled* idc = (InfoDiseaseCoupled*)malloc(sizeof(InfoDiseaseCoupled));
    if (!idc) return NULL;
    memset(idc, 0, sizeof(InfoDiseaseCoupled));
    idc->contact_network = contact;
    idc->information_network = info;
    idc->n_nodes = contact ? contact->n_nodes : 0;
    idc->awareness_efficacy = 0.5;
    idc->information_spread_rate = 0.3;
    idc->information_decay_rate = 0.01;
    idc->awareness_level = (double*)calloc(idc->n_nodes, sizeof(double));
    return idc;
}

void seir_info_disease_free(InfoDiseaseCoupled* idc) {
    if (!idc) return;
    free(idc->awareness_level); free(idc);
}

void seir_info_disease_step(InfoDiseaseCoupled* idc, double dt) {
    if (!idc) return;
    for (int i = 0; i < idc->n_nodes; i++) {
        double neighbor_awareness = 0.0;
        int n_neighbors = 0;
        if (idc->information_network) {
            for (int j = 0; j < idc->information_network->n_nodes; j++) {
                if (idc->information_network->adjacency[i][j] > 0) {
                    neighbor_awareness += idc->awareness_level[j];
                    n_neighbors++;
                }
            }
        }
        double avg_nbr_aware = (n_neighbors > 0) ? neighbor_awareness / n_neighbors : 0.0;
        double dawareness = idc->information_spread_rate * avg_nbr_aware * (1.0 - idc->awareness_level[i])
                          - idc->information_decay_rate * idc->awareness_level[i];
        idc->awareness_level[i] += dawareness * dt;
        if (idc->awareness_level[i] < 0) idc->awareness_level[i] = 0;
        if (idc->awareness_level[i] > 1.0) idc->awareness_level[i] = 1.0;
    }
}

double seir_info_disease_effective_transmission(const InfoDiseaseCoupled* idc, int from, int to) {
    if (!idc) return 1.0;
    double awareness_factor = 1.0 - idc->awareness_efficacy * idc->awareness_level[to];
    if (awareness_factor < 0) awareness_factor = 0;
    double base_transmission = idc->contact_network
        ? idc->contact_network->adjacency[from][to] : 1.0;
    return base_transmission * awareness_factor;
}

/* Influence Maximization (Greedy Algorithm) */

InfluenceMaximization* seir_inf_max_create(int n_nodes, int k) {
    InfluenceMaximization* im = (InfluenceMaximization*)malloc(sizeof(InfluenceMaximization));
    if (!im) return NULL;
    memset(im, 0, sizeof(InfluenceMaximization));
    im->n_nodes = n_nodes; im->k = k;
    im->best_seeds = (int*)malloc(k * sizeof(int));
    im->marginal_gain = (double*)malloc(n_nodes * sizeof(double));
    im->selected = (bool*)calloc(n_nodes, sizeof(bool));
    if (!im->best_seeds || !im->marginal_gain || !im->selected) {
        seir_inf_max_free(im); return NULL;
    }
    for (int i = 0; i < k; i++) im->best_seeds[i] = -1;
    return im;
}

void seir_inf_max_free(InfluenceMaximization* im) {
    if (!im) return;
    free(im->best_seeds); free(im->marginal_gain); free(im->selected); free(im);
}

void seir_inf_max_greedy(IndependentCascade* ic, InfluenceMaximization* im, int n_sims) {
    if (!ic || !im) return;
    for (int step = 0; step < im->k; step++) {
        double best_gain = -1.0;
        int best_node = -1;
        for (int v = 0; v < im->n_nodes; v++) {
            if (im->selected[v]) continue;
            /* Compute marginal gain of adding v to current seed set */
            int* temp_seeds = (int*)malloc((step + 1) * sizeof(int));
            for (int i = 0; i < step; i++) temp_seeds[i] = im->best_seeds[i];
            temp_seeds[step] = v;
            double spread = seir_ic_expected_spread(ic, temp_seeds, step + 1, n_sims);
            double gain = spread - im->expected_spread;
            free(temp_seeds);
            if (gain > best_gain) { best_gain = gain; best_node = v; }
        }
        if (best_node >= 0) {
            im->best_seeds[step] = best_node;
            im->selected[best_node] = true;
            im->expected_spread += best_gain;
        }
    }
}

double seir_inf_max_evaluate(const IndependentCascade* ic, const int* seeds, int k, int n_sims) {
    return seir_ic_expected_spread(ic, seeds, k, n_sims);
}

/* Cascade Statistics */

CascadeStatistics* seir_cascade_stats_create(int n_cascades) {
    CascadeStatistics* cs = (CascadeStatistics*)malloc(sizeof(CascadeStatistics));
    if (!cs) return NULL;
    memset(cs, 0, sizeof(CascadeStatistics));
    cs->n_cascades = n_cascades;
    cs->cascade_sizes = (int*)malloc(n_cascades * sizeof(int));
    if (!cs->cascade_sizes) { free(cs); return NULL; }
    return cs;
}

void seir_cascade_stats_free(CascadeStatistics* cs) {
    if (!cs) return;
    free(cs->cascade_sizes); free(cs);
}

void seir_cascade_stats_add(CascadeStatistics* cs, int size) {
    if (!cs) return;
    /* Simple append - in production, use dynamic array */
    static int idx = 0;
    if (idx < cs->n_cascades) cs->cascade_sizes[idx++] = size;
}

void seir_cascade_stats_compute(CascadeStatistics* cs) {
    if (!cs) return;
    double sum = 0.0, sum2 = 0.0;
    cs->max_size = 0;
    for (int i = 0; i < cs->n_cascades; i++) {
        int s = cs->cascade_sizes[i];
        sum += s; sum2 += (double)s * s;
        if (s > cs->max_size) cs->max_size = s;
    }
    cs->mean_size = sum / cs->n_cascades;
    cs->variance_size = sum2 / cs->n_cascades - cs->mean_size * cs->mean_size;
    /* Power-law exponent estimation via MLE: alpha = 1 + n / sum(ln(x_i/x_min)) */
    double log_sum = 0.0; int n_above = 0;
    for (int i = 0; i < cs->n_cascades; i++) {
        if (cs->cascade_sizes[i] >= 2) {
            log_sum += log((double)cs->cascade_sizes[i]);
            n_above++;
        }
    }
    cs->power_law_exponent = (n_above > 0) ? 1.0 + n_above / log_sum : 0.0;
    /* Global cascade if any cascade reaches > 10% of nodes */
    cs->giant_cascade_prob = (cs->max_size > cs->n_cascades * 0.1) ? 1.0 : 0.0;
}

bool seir_cascade_stats_is_global(const CascadeStatistics* cs, double threshold) {
    if (!cs) return false;
    return cs->giant_cascade_prob >= threshold;
}
