#ifndef SEIR_NETWORK_MODELS_H
#define SEIR_NETWORK_MODELS_H

#include <stdbool.h>
#include <stddef.h>
#include "seir_core.h"

/* Network-based Epidemic Models
 * References:
 *   Pastor-Satorras & Vespignani (2001) - Epidemic spreading in scale-free networks
 *   Newman (2002) - Spread of epidemic disease on networks
 *   Wang et al. (2003) - Epidemic spreading in real networks: an eigenvalue viewpoint
 *   Chakrabarti et al. (2008) - Epidemic thresholds in real networks
 *   Van Mieghem et al. (2009) - Virus spread in networks
 */

/* Degree-based mean-field (DBMF) model
 * Captures epidemic dynamics on heterogeneous networks by tracking
 * the density of infected nodes of each degree k. */
typedef struct {
    double* I_k;        /* Infected density for degree k */
    double* S_k;        /* Susceptible density for degree k */
    double* P_k;        /* Degree distribution P(k) */
    int max_degree;
    double beta;        /* Transmission rate */
    double gamma;       /* Recovery rate */
    double lambda;      /* Effective spreading rate = beta/gamma */
} DBMFModel;

/* Heterogeneous mean-field (HMF) model
 * Approximates the epidemic threshold on uncorrelated networks:
 *   lambda_c = <k> / <k^2>
 * For SIS: steady-state infected density rho = (lambda - lambda_c)/lambda */
typedef struct {
    double lambda_c;           /* Epidemic threshold */
    double endemic_rho;        /* Steady-state infected density */
    double* node_infection_prob; /* Per-node infection probability */
    int n_nodes;
    double** adjacency;
    double beta, gamma;        /* Transmission and recovery rates */
} HMFModel;

/* Quenched mean-field (QMF) model
 * Uses the exact adjacency matrix:
 *   d rho_i/dt = -gamma*rho_i + beta*(1-rho_i)*sum_j A_ij * rho_j
 * Epidemic threshold: lambda_c = 1 / lambda_max(A)
 * where lambda_max is the largest eigenvalue of the adjacency matrix. */
typedef struct {
    double lambda_c;           /* 1 / lambda_max(A) */
    double lambda_max;         /* Largest eigenvalue of adjacency matrix */
    double* rho_i;             /* Infection probability per node */
    double* eig_vector;        /* Principal eigenvector */
    int n_nodes;
} QMFModel;

/* Edge-based compartmental model (EBCM)
 * Miller (2011), Volz (2008):
 * Tracks status of edges (S-S, S-I, I-I, etc.) for more accurate network dynamics. */
typedef struct {
    double theta;              /* Fraction of edges to susceptible nodes */
    double* S_by_degree;
    double* I_by_degree;
    double* degree_dist;
    double avg_degree;
    double avg_excess_degree;  /* <k(k-1)>/<k> */
    int max_degree;
    double beta, gamma;        /* Transmission and recovery rates */
} EBCModel;

/* Message-passing approach (MPA)
 * Karrer & Newman (2010):
 * Uses belief propagation on the contact network for exact SIR dynamics on trees. */
typedef struct {
    double* H_i;               /* Probability node i hasn't been infected from outside */
    double* infected_prob;     /* Marginal infection probability */
    double* transmission_matrix; /* T_ij = 1 - exp(-beta * contact_duration) */
    int n_nodes;
    int* parents;              /* Tree parent pointers */
} MPAModel;

/* Network epidemic simulation result */
typedef struct {
    double final_epidemic_size;
    double peak_prevalence;
    double peak_time;
    double* prevalence_trajectory;
    double* incidence_trajectory;
    int n_time_points;
    int* outbreak_sizes;       /* Distribution of outbreak sizes */
    int n_outbreaks;
    double extinction_fraction;
} NetworkEpidemicResult;

/* Percolation-based epidemic model
 * Newman (2002): SIR maps to bond percolation with
 * transmission probability T = 1 - exp(-beta/gamma) */
typedef struct {
    double T;                  /* Bond occupation probability */
    double S1;                 /* Giant component size */
    double* component_sizes;
    int n_components;
    double epidemic_threshold_T; /* T_c = <k> / <k(k-1)> for configuration model */
} PercolationEpidemic;

/* API */
DBMFModel* seir_dbmf_create(const double* degree_dist, int max_k, double beta, double gamma);
void seir_dbmf_free(DBMFModel* m);
void seir_dbmf_step(DBMFModel* m, double dt);
double seir_dbmf_endemic_prevalence(const DBMFModel* m);
double seir_dbmf_epidemic_threshold(const DBMFModel* m);

HMFModel* seir_hmf_create(int n_nodes, double** adjacency, double beta, double gamma);
void seir_hmf_free(HMFModel* m);
double seir_hmf_threshold(const HMFModel* m);
void seir_hmf_simulate(HMFModel* m, double dt, int steps, double* trajectory);

QMFModel* seir_qmf_create(int n_nodes, double** adjacency, double beta, double gamma);
void seir_qmf_free(QMFModel* m);
double seir_qmf_threshold_eigenvalue(const QMFModel* m);
void seir_qmf_power_iteration(QMFModel* m, int max_iter, double tol);
void seir_qmf_simulate(QMFModel* m, double dt, int steps, double* trajectory);

EBCModel* seir_ebcm_create(const double* degree_dist, int max_k, double beta, double gamma);
void seir_ebcm_free(EBCModel* m);
void seir_ebcm_step(EBCModel* m, double dt);
double seir_ebcm_final_size(const EBCModel* m);

MPAModel* seir_mpa_create(int n_nodes, double** adjacency, double T);
void seir_mpa_free(MPAModel* m);
void seir_mpa_solve(MPAModel* m, double tol, int max_iter);
double seir_mpa_outbreak_size(const MPAModel* m, int seed_node);

PercolationEpidemic* seir_percolation_create(double T, const double* degree_dist, int max_k);
void seir_percolation_free(PercolationEpidemic* m);
double seir_percolation_epidemic_threshold(const PercolationEpidemic* m);
double seir_percolation_giant_component(const PercolationEpidemic* m);

NetworkEpidemicResult* seir_network_result_create(int n_time_points);
void seir_network_result_free(NetworkEpidemicResult* r);
void seir_network_result_record(NetworkEpidemicResult* r, int step, double prevalence, double incidence);

/* Simulation */
void seir_simulate_network_sir(EpidemicNetwork* net, const EpidemicParams* p,
    double dt, int steps, NetworkEpidemicResult* result);
void seir_simulate_network_sis(EpidemicNetwork* net, const EpidemicParams* p,
    double dt, int steps, NetworkEpidemicResult* result);

#endif /* SEIR_NETWORK_MODELS_H */
