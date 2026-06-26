#ifndef SEIR_INFORMATION_H
#define SEIR_INFORMATION_H

#include <stdbool.h>
#include "seir_core.h"

/* Information Spreading & Influence Models on Networks
 * References:
 *   Kempe, Kleinberg & Tardos (2003) - Maximizing the spread of influence
 *   Granovetter (1978) - Threshold models of collective behavior
 *   Watts (2002) - A simple model of global cascades on random networks
 *   Centola (2010) - The spread of behavior in an online social network
 *   Daley & Kendall (1964) - Epidemics and rumours
 */

/* Independent Cascade Model (ICM)
 * Each newly activated node gets one chance to activate each neighbor
 * with probability p_ij. Process unfolds in discrete steps. */
typedef struct {
    double** influence_prob;  /* p_ij: probability i activates j */
    bool* active;             /* Whether node is active */
    bool* newly_active;       /* Activated in current step */
    int* activation_time;     /* Step at which node was activated */
    int n_nodes;
    int n_active;
    int* seed_set;
    int n_seeds;
} IndependentCascade;

/* Linear Threshold Model (LTM)
 * Each node has a threshold theta_i. Node activates when
 * sum of active neighbor weights exceeds theta_i. */
typedef struct {
    double** weights;         /* Influence weight w_ij (normalized: sum_j w_ij <= 1) */
    double* thresholds;       /* theta_i in [0,1] */
    bool* active;             /* Whether node is active */
    double* activation_sum;   /* Current weighted sum from active neighbors */
    int* activation_time;
    int n_nodes;
    int n_active;
} LinearThreshold;

/* SIR Information Model (Daley-Kendall / DK model)
 * Spreading: S (ignorant) -> I (spreader) -> R (stifler)
 * Analogous to disease SIR but with different transition rules. */
typedef struct {
    double lambda;            /* Spreading rate (S+I -> 2I) */
    double alpha;             /* Stifling rate (I+R -> 2R or I+I -> I+R) */
    double S, I, R;           /* Compartment counts */
    double N;
    bool stifling_by_spreader; /* If true, I+I -> I+R; else I+R -> 2R */
} DKRumorModel;

/* Maki-Thompson Rumor Model
 * Variant where stifling only occurs from spreader-stifler contact. */
typedef struct {
    double lambda;            /* Spreading rate */
    double alpha;             /* Stifling rate (I+R -> 2R) */
    double S, I, R;
    double N;
} MTRumorModel;

/* Information-Disease Coupled Dynamics (Awareness model)
 * Funk, Salathe & Jansen (2010):
 * Disease awareness spreads on information network,
 * reducing susceptibility on the contact network. */
typedef struct {
    EpidemicNetwork* contact_network;    /* Disease transmission */
    EpidemicNetwork* information_network; /* Information/awareness */
    double awareness_efficacy;           /* How much awareness reduces transmission */
    double information_spread_rate;      /* Rate of awareness propagation */
    double information_decay_rate;       /* Rate of awareness forgetting */
    double* awareness_level;             /* Per-node awareness [0,1] */
    int n_nodes;
} InfoDiseaseCoupled;

/* Influence Maximization Problem
 * Given a network and spreading model, find k seed nodes
 * that maximize the expected spread. NP-hard (Kempe et al. 2003). */
typedef struct {
    int* best_seeds;           /* Selected seed nodes */
    int k;                     /* Budget (number of seeds) */
    double expected_spread;    /* Expected number of activated nodes */
    int n_simulations;         /* Monte Carlo simulations for estimation */
    double* marginal_gain;     /* Marginal gain for each candidate */
    bool* selected;            /* Whether node is selected */
    int n_nodes;
} InfluenceMaximization;

/* Cascade analysis */
typedef struct {
    int* cascade_sizes;        /* Distribution of cascade sizes */
    int n_cascades;
    double mean_size;
    double variance_size;
    double power_law_exponent; /* Fitted exponent if size ~ s^(-tau) */
    int max_size;
    double giant_cascade_prob; /* Probability of global cascade */
} CascadeStatistics;

/* API - Information Spreading */
IndependentCascade* seir_ic_create(int n_nodes, double** influence_prob);
void seir_ic_free(IndependentCascade* ic);
void seir_ic_set_seeds(IndependentCascade* ic, const int* seeds, int n_seeds);
void seir_ic_step(IndependentCascade* ic);
int seir_ic_simulate(IndependentCascade* ic);
double seir_ic_expected_spread(const IndependentCascade* ic, const int* seeds, int n_seeds, int n_sims);

LinearThreshold* seir_lt_create(int n_nodes);
void seir_lt_free(LinearThreshold* lt);
void seir_lt_set_weights(LinearThreshold* lt, double** weights);
void seir_lt_set_thresholds(LinearThreshold* lt, const double* thresholds);
void seir_lt_set_seeds(LinearThreshold* lt, const int* seeds, int n_seeds);
void seir_lt_step(LinearThreshold* lt);
int seir_lt_simulate(LinearThreshold* lt);

DKRumorModel* seir_dk_rumor_create(double N, double lambda, double alpha);
void seir_dk_rumor_free(DKRumorModel* m);
void seir_dk_rumor_step(DKRumorModel* m, double dt);
double seir_dk_rumor_final_size(const DKRumorModel* m);

MTRumorModel* seir_mt_rumor_create(double N, double lambda, double alpha);
void seir_mt_rumor_free(MTRumorModel* m);
void seir_mt_rumor_step(MTRumorModel* m, double dt);
double seir_mt_rumor_final_size(const MTRumorModel* m);

InfoDiseaseCoupled* seir_info_disease_create(EpidemicNetwork* contact, EpidemicNetwork* info);
void seir_info_disease_free(InfoDiseaseCoupled* idc);
void seir_info_disease_step(InfoDiseaseCoupled* idc, double dt);
double seir_info_disease_effective_transmission(const InfoDiseaseCoupled* idc, int from, int to);

InfluenceMaximization* seir_inf_max_create(int n_nodes, int k);
void seir_inf_max_free(InfluenceMaximization* im);
void seir_inf_max_greedy(IndependentCascade* ic, InfluenceMaximization* im, int n_sims);
double seir_inf_max_evaluate(const IndependentCascade* ic, const int* seeds, int k, int n_sims);

CascadeStatistics* seir_cascade_stats_create(int n_cascades);
void seir_cascade_stats_free(CascadeStatistics* cs);
void seir_cascade_stats_add(CascadeStatistics* cs, int size);
void seir_cascade_stats_compute(CascadeStatistics* cs);
bool seir_cascade_stats_is_global(const CascadeStatistics* cs, double threshold);

#endif /* SEIR_INFORMATION_H */
