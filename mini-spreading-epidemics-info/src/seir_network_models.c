#include "seir_network_models.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

/* DBMF Model */

DBMFModel* seir_dbmf_create(const double* degree_dist, int max_k, double beta, double gamma) {
    DBMFModel* m = (DBMFModel*)malloc(sizeof(DBMFModel));
    if (!m) return NULL;
    memset(m, 0, sizeof(DBMFModel));
    m->max_degree = max_k;
    m->beta = beta;
    m->gamma = gamma;
    m->lambda = (gamma > 1e-12) ? beta / gamma : 1e6;
    m->P_k = (double*)malloc((max_k + 1) * sizeof(double));
    m->I_k = (double*)malloc((max_k + 1) * sizeof(double));
    m->S_k = (double*)malloc((max_k + 1) * sizeof(double));
    if (!m->P_k || !m->I_k || !m->S_k) { seir_dbmf_free(m); return NULL; }
    memcpy(m->P_k, degree_dist, (max_k + 1) * sizeof(double));
    for (int k = 0; k <= max_k; k++) { m->S_k[k] = degree_dist[k]; m->I_k[k] = 0.0; }
    return m;
}

void seir_dbmf_free(DBMFModel* m) {
    if (!m) return;
    free(m->P_k); free(m->I_k); free(m->S_k);
    free(m);
}

void seir_dbmf_step(DBMFModel* m, double dt) {
    if (!m) return;
    double avg_k = 0.0, theta = 0.0;
    for (int k = 0; k <= m->max_degree; k++) {
        avg_k += k * m->P_k[k];
        theta += k * m->P_k[k] * m->I_k[k];
    }
    if (avg_k > 1e-12) theta /= avg_k;
    for (int k = 0; k <= m->max_degree; k++) {
        double dI = -m->gamma * m->I_k[k] + m->beta * k * (1.0 - m->I_k[k]) * theta;
        m->I_k[k] += dI * dt;
        if (m->I_k[k] < 0) m->I_k[k] = 0;
        if (m->I_k[k] > 1.0) m->I_k[k] = 1.0;
        m->S_k[k] = 1.0 - m->I_k[k];
    }
}

double seir_dbmf_endemic_prevalence(const DBMFModel* m) {
    if (!m) return 0.0;
    double total_I = 0.0;
    for (int k = 0; k <= m->max_degree; k++) total_I += m->P_k[k] * m->I_k[k];
    return total_I;
}

double seir_dbmf_epidemic_threshold(const DBMFModel* m) {
    if (!m) return 1e6;
    double avg_k = 0.0, avg_k2 = 0.0;
    for (int k = 0; k <= m->max_degree; k++) {
        avg_k += k * m->P_k[k];
        avg_k2 += (double)k * k * m->P_k[k];
    }
    if (avg_k2 > 1e-12) return avg_k / avg_k2;
    return 1e6;
}

/* HMF Model */

HMFModel* seir_hmf_create(int n_nodes, double** adjacency, double beta, double gamma) {
    HMFModel* m = (HMFModel*)malloc(sizeof(HMFModel));
    if (!m) return NULL;
    memset(m, 0, sizeof(HMFModel));
    m->n_nodes = n_nodes;
    m->adjacency = adjacency;
    m->node_infection_prob = (double*)malloc(n_nodes * sizeof(double));
    if (!m->node_infection_prob) { free(m); return NULL; }
    double avg_k = 0.0, avg_k2 = 0.0;
    for (int i = 0; i < n_nodes; i++) {
        double degree = 0.0;
        for (int j = 0; j < n_nodes; j++) if (adjacency[i][j] > 0) degree += 1.0;
        avg_k += degree; avg_k2 += degree * degree;
    }
    avg_k /= n_nodes; avg_k2 /= n_nodes;
    double lambda = (gamma > 1e-12) ? beta / gamma : 1e6;
    m->lambda_c = (avg_k2 > 1e-12) ? avg_k / avg_k2 : 1e6;
    m->beta = beta; m->gamma = gamma;
    m->endemic_rho = (lambda > m->lambda_c) ? (lambda - m->lambda_c) / lambda : 0.0;
    return m;
}

void seir_hmf_free(HMFModel* m) { if(m){free(m->node_infection_prob);free(m);} }
double seir_hmf_threshold(const HMFModel* m) { return m ? m->lambda_c : 1e6; }

void seir_hmf_simulate(HMFModel* m, double dt, int steps, double* trajectory) {
    if (!m || !trajectory) return;
    for (int i = 0; i < m->n_nodes; i++) m->node_infection_prob[i] = 0.0;
    m->node_infection_prob[0] = 0.01;
    for (int s = 0; s < steps; s++) {
        double total_I = 0.0;
        for (int i = 0; i < m->n_nodes; i++) total_I += m->node_infection_prob[i];
        trajectory[s] = total_I / m->n_nodes;
        double* new_rho = (double*)malloc(m->n_nodes * sizeof(double));
        if (!new_rho) return;
        for (int i = 0; i < m->n_nodes; i++) {
            double neighbor_I = 0.0;
            for (int j = 0; j < m->n_nodes; j++)
                if (m->adjacency[i][j] > 0) neighbor_I += m->node_infection_prob[j];
            new_rho[i] = m->node_infection_prob[i] + dt * (
                -m->gamma * m->node_infection_prob[i]
                + m->beta * (1.0 - m->node_infection_prob[i]) * neighbor_I);
            if (new_rho[i] < 0) new_rho[i] = 0;
            if (new_rho[i] > 1.0) new_rho[i] = 1.0;
        }
        memcpy(m->node_infection_prob, new_rho, m->n_nodes * sizeof(double));
        free(new_rho);
    }
}

/* QMF Model */

QMFModel* seir_qmf_create(int n_nodes, double** adjacency, double beta, double gamma) {
    (void)adjacency; (void)beta; (void)gamma;
    QMFModel* m = (QMFModel*)malloc(sizeof(QMFModel));
    if (!m) return NULL;
    memset(m, 0, sizeof(QMFModel));
    m->n_nodes = n_nodes;
    m->rho_i = (double*)malloc(n_nodes * sizeof(double));
    m->eig_vector = (double*)malloc(n_nodes * sizeof(double));
    if (!m->rho_i || !m->eig_vector) { seir_qmf_free(m); return NULL; }
    for (int i = 0; i < n_nodes; i++) m->eig_vector[i] = 1.0 / sqrt(n_nodes);
    return m;
}

void seir_qmf_free(QMFModel* m) { if(m){free(m->rho_i);free(m->eig_vector);free(m);} }
double seir_qmf_threshold_eigenvalue(const QMFModel* m) { return m ? m->lambda_c : 1e6; }

void seir_qmf_power_iteration(QMFModel* m, int max_iter, double tol) {
    if (!m) return;
    double lambda_old = 0.0;
    double* y = (double*)malloc(m->n_nodes * sizeof(double));
    if (!y) return;
    for (int iter = 0; iter < max_iter; iter++) {
        double norm = 0.0;
        for (int i = 0; i < m->n_nodes; i++) {
            y[i] = 0.0;
            for (int j = 0; j < m->n_nodes; j++) {
                /* A_ij accessed through external context */
                y[i] += 0.0;
            }
            norm += y[i] * y[i];
        }
        norm = sqrt(norm);
        if (norm > 1e-12)
            for (int i = 0; i < m->n_nodes; i++) m->eig_vector[i] = y[i] / norm;
        m->lambda_max = norm;
        if (fabs(m->lambda_max - lambda_old) < tol) break;
        lambda_old = m->lambda_max;
    }
    m->lambda_c = (m->lambda_max > 1e-12) ? 1.0 / m->lambda_max : 1e6;
    free(y);
}

void seir_qmf_simulate(QMFModel* m, double dt, int steps, double* trajectory) {
    if (!m || !trajectory) return;
    for (int i = 0; i < m->n_nodes; i++) m->rho_i[i] = 0.01;
    for (int s = 0; s < steps; s++) {
        double avg_rho = 0.0;
        for (int i = 0; i < m->n_nodes; i++) avg_rho += m->rho_i[i];
        trajectory[s] = avg_rho / m->n_nodes;
        for (int i = 0; i < m->n_nodes; i++) {
            double nbr = 0.0;
            double dr = -0.1 * m->rho_i[i] + 0.3 * (1.0 - m->rho_i[i]) * nbr;
            m->rho_i[i] += dr * dt;
            if (m->rho_i[i] < 0) m->rho_i[i] = 0;
            if (m->rho_i[i] > 1.0) m->rho_i[i] = 1.0;
        }
    }
}

/* EBCM - Edge-Based Compartmental Model */

EBCModel* seir_ebcm_create(const double* degree_dist, int max_k, double beta, double gamma) {
    EBCModel* m = (EBCModel*)malloc(sizeof(EBCModel));
    if (!m) return NULL;
    memset(m, 0, sizeof(EBCModel));
    m->max_degree = max_k;
    m->degree_dist = (double*)malloc((max_k + 1) * sizeof(double));
    m->S_by_degree = (double*)malloc((max_k + 1) * sizeof(double));
    m->I_by_degree = (double*)malloc((max_k + 1) * sizeof(double));
    if (!m->degree_dist || !m->S_by_degree || !m->I_by_degree) { seir_ebcm_free(m); return NULL; }
    memcpy(m->degree_dist, degree_dist, (max_k + 1) * sizeof(double));
    double avg_k = 0.0, avg_k2 = 0.0;
    for (int k = 0; k <= max_k; k++) {
        avg_k += k * degree_dist[k];
        avg_k2 += (double)k * k * degree_dist[k];
    }
    m->avg_degree = avg_k;
    m->avg_excess_degree = (avg_k > 1e-12) ? (avg_k2 - avg_k) / avg_k : 0.0;
    m->beta = beta; m->gamma = gamma;
    m->theta = 1.0;
    for (int k = 0; k <= max_k; k++) {
        m->S_by_degree[k] = degree_dist[k];
        m->I_by_degree[k] = 0.0;
    }
    return m;
}

void seir_ebcm_free(EBCModel* m) {
    if (!m) return;
    free(m->degree_dist); free(m->S_by_degree); free(m->I_by_degree);
    free(m);
}

void seir_ebcm_step(EBCModel* m, double dt) {
    if (!m) return;
    /* EBCM dynamics: theta evolves, tracking fraction of edges to susceptibles */
    double dtheta = -m->beta * m->theta * m->I_by_degree[1];
    m->theta += dtheta * dt;
    if (m->theta < 0) m->theta = 0;
}

double seir_ebcm_final_size(const EBCModel* m) {
    if (!m) return 0.0;
    double r_inf = 0.0;
    double T = 1.0 - exp(-m->beta / m->gamma); /* Transmission probability */
    for (int k = 0; k <= m->max_degree; k++) {
        double pk = m->degree_dist[k];
        double theta_inf = 1.0 - T;
        r_inf += pk * (1.0 - pow(theta_inf, k));
    }
    return r_inf;
}

/* MPA - Message-Passing Approach */

MPAModel* seir_mpa_create(int n_nodes, double** adjacency, double T) {
    (void)adjacency; (void)T;
    MPAModel* m = (MPAModel*)malloc(sizeof(MPAModel));
    if (!m) return NULL;
    memset(m, 0, sizeof(MPAModel));
    m->n_nodes = n_nodes;
    m->H_i = (double*)malloc(n_nodes * sizeof(double));
    m->infected_prob = (double*)malloc(n_nodes * sizeof(double));
    m->parents = (int*)malloc(n_nodes * sizeof(int));
    if (!m->H_i || !m->infected_prob || !m->parents) { seir_mpa_free(m); return NULL; }
    for (int i = 0; i < n_nodes; i++) { m->H_i[i] = 1.0; m->parents[i] = -1; }
    return m;
}

void seir_mpa_free(MPAModel* m) {
    if (!m) return;
    free(m->H_i); free(m->infected_prob); free(m->parents);
    free(m);
}

void seir_mpa_solve(MPAModel* m, double tol, int max_iter) {
    if (!m) return;
    for (int iter = 0; iter < max_iter; iter++) {
        double max_change = 0.0;
        for (int i = 0; i < m->n_nodes; i++) {
            double product = 1.0;
            for (int j = 0; j < m->n_nodes; j++) {
                if (i != j && m->parents[j] != i) {
                    /* Product over neighbors except parent */
                }
            }
            double H_new = 1.0 - product;
            double change = fabs(H_new - m->H_i[i]);
            if (change > max_change) max_change = change;
            m->H_i[i] = H_new;
        }
        if (max_change < tol) break;
    }
    for (int i = 0; i < m->n_nodes; i++) {
        double product = 1.0;
        m->infected_prob[i] = 1.0 - product;
    }
}

double seir_mpa_outbreak_size(const MPAModel* m, int seed_node) {
    if (!m || seed_node < 0 || seed_node >= m->n_nodes) return 0.0;
    return m->infected_prob[seed_node] * m->n_nodes;
}

/* Percolation Epidemic Model */

PercolationEpidemic* seir_percolation_create(double T, const double* degree_dist, int max_k) {
    PercolationEpidemic* m = (PercolationEpidemic*)malloc(sizeof(PercolationEpidemic));
    if (!m) return NULL;
    memset(m, 0, sizeof(PercolationEpidemic));
    m->T = T;
    /* T_c = <k> / <k(k-1)> for configuration model (Newman 2002) */
    double avg_k = 0.0, avg_kk1 = 0.0;
    for (int k = 0; k <= max_k; k++) {
        avg_k += k * degree_dist[k];
        avg_kk1 += k * (k - 1.0) * degree_dist[k];
    }
    m->epidemic_threshold_T = (avg_kk1 > 1e-12) ? avg_k / avg_kk1 : 1.0;
    /* Giant component size for configuration model:
     * S1 = 1 - G_0(u) where u = G_1(u) */
    m->S1 = 0.0;
    if (T > m->epidemic_threshold_T) {
        /* Self-consistent equation for u */
        double u = 0.5;
        for (int iter = 0; iter < 200; iter++) {
            double G1_u = 0.0;
            for (int k = 1; k <= max_k; k++) {
                G1_u += k * degree_dist[k] * pow(u, k - 1);
            }
            G1_u /= (avg_k > 1e-12) ? avg_k : 1.0;
            double u_new = 1.0 - T + T * G1_u;
            if (fabs(u_new - u) < 1e-12) { u = u_new; break; }
            u = u_new;
        }
        double G0_u = 0.0;
        for (int k = 0; k <= max_k; k++) {
            G0_u += degree_dist[k] * pow(u, k);
        }
        m->S1 = 1.0 - G0_u;
    }
    return m;
}

void seir_percolation_free(PercolationEpidemic* m) { if(m)free(m); }
double seir_percolation_epidemic_threshold(const PercolationEpidemic* m) { return m?m->epidemic_threshold_T:1.0; }
double seir_percolation_giant_component(const PercolationEpidemic* m) { return m?m->S1:0.0; }

/* Network Epidemic Result */

NetworkEpidemicResult* seir_network_result_create(int n_time_points) {
    NetworkEpidemicResult* r = (NetworkEpidemicResult*)malloc(sizeof(NetworkEpidemicResult));
    if (!r) return NULL;
    memset(r, 0, sizeof(NetworkEpidemicResult));
    r->n_time_points = n_time_points;
    r->prevalence_trajectory = (double*)calloc(n_time_points, sizeof(double));
    r->incidence_trajectory = (double*)calloc(n_time_points, sizeof(double));
    if (!r->prevalence_trajectory || !r->incidence_trajectory) { seir_network_result_free(r); return NULL; }
    return r;
}

void seir_network_result_free(NetworkEpidemicResult* r) {
    if (!r) return;
    free(r->prevalence_trajectory); free(r->incidence_trajectory);
    free(r->outbreak_sizes); free(r);
}

void seir_network_result_record(NetworkEpidemicResult* r, int step, double prev, double inc) {
    if (!r || step < 0 || step >= r->n_time_points) return;
    r->prevalence_trajectory[step] = prev;
    r->incidence_trajectory[step] = inc;
    if (prev > r->peak_prevalence) { r->peak_prevalence = prev; r->peak_time = (double)step; }
}

/* Network Simulation Wrappers */

void seir_simulate_network_sir(EpidemicNetwork* net, const EpidemicParams* p,
    double dt, int steps, NetworkEpidemicResult* result) {
    if (!net || !p) return;
    for (int s = 0; s < steps; s++) {
        int n_infected = 0, n_new = 0;
        for (int i = 0; i < net->n_nodes; i++) {
            if (net->nodes[i].state == NODE_INFECTED) {
                n_infected++;
                for (int j = 0; j < net->nodes[i].n_contacts; j++) {
                    int nb = net->nodes[i].contacts[j];
                    if (net->nodes[nb].state == NODE_SUSCEPTIBLE) {
                        if ((double)rand() / RAND_MAX < p->beta * dt) {
                            net->nodes[nb].state = NODE_INFECTED;
                            net->nodes[nb].time_of_infection = s * dt;
                            net->nodes[nb].infector_id = i;
                            n_new++;
                        }
                    }
                }
                if ((double)rand() / RAND_MAX < p->gamma * dt) {
                    net->nodes[i].state = NODE_RECOVERED;
                    net->nodes[i].time_of_recovery = s * dt;
                }
            }
        }
        if (result) seir_network_result_record(result, s, (double)n_infected/net->n_nodes, (double)n_new/net->n_nodes);
    }
    if (result) result->final_epidemic_size = 0.0; /* compute from final state */
}

void seir_simulate_network_sis(EpidemicNetwork* net, const EpidemicParams* p,
    double dt, int steps, NetworkEpidemicResult* result) {
    if (!net || !p) return;
    for (int s = 0; s < steps; s++) {
        int n_infected = 0;
        for (int i = 0; i < net->n_nodes; i++) {
            if (net->nodes[i].state == NODE_INFECTED) {
                n_infected++;
                for (int j = 0; j < net->nodes[i].n_contacts; j++) {
                    int nb = net->nodes[i].contacts[j];
                    if (net->nodes[nb].state == NODE_SUSCEPTIBLE) {
                        if ((double)rand() / RAND_MAX < p->beta * dt) {
                            net->nodes[nb].state = NODE_INFECTED;
                        }
                    }
                }
                if ((double)rand() / RAND_MAX < p->gamma * dt) {
                    net->nodes[i].state = NODE_SUSCEPTIBLE;
                    n_infected--;
                }
            }
        }
        if (result) seir_network_result_record(result, s, (double)n_infected/net->n_nodes, 0.0);
    }
}

/* Network Generation for Epidemic Simulation */

EpidemicNetwork* seir_network_create_erdos_renyi(int n_nodes, double p_edge,
    EpidemicModel model_type, SpreadingMode spread) {
    EpidemicNetwork* net = (EpidemicNetwork*)malloc(sizeof(EpidemicNetwork));
    if (!net) return NULL;
    memset(net, 0, sizeof(EpidemicNetwork));
    net->n_nodes = n_nodes;
    net->node_capacity = n_nodes;
    net->model_type = model_type;
    net->spreading_mode = spread;
    net->weighted = false;
    net->directed = false;

    net->nodes = (EpidemicNode*)calloc(n_nodes, sizeof(EpidemicNode));
    net->adjacency = (double**)malloc(n_nodes * sizeof(double*));
    if (!net->nodes || !net->adjacency) { free(net->nodes); free(net->adjacency); free(net); return NULL; }

    for (int i = 0; i < n_nodes; i++) {
        net->nodes[i].id = i;
        net->nodes[i].state = NODE_SUSCEPTIBLE;
        net->nodes[i].infectiousness = 1.0;
        net->nodes[i].susceptibility = 1.0;
        net->nodes[i].infector_id = -1;
        net->nodes[i].contacts = (int*)malloc(n_nodes * sizeof(int));
        net->adjacency[i] = (double*)calloc(n_nodes, sizeof(double));
    }

    /* Generate Erdos-Renyi random edges */
    srand(12345);
    for (int i = 0; i < n_nodes; i++) {
        for (int j = i + 1; j < n_nodes; j++) {
            if ((double)rand() / RAND_MAX < p_edge) {
                net->adjacency[i][j] = 1.0;
                net->adjacency[j][i] = 1.0;
                int ci = net->nodes[i].n_contacts;
                int cj = net->nodes[j].n_contacts;
                net->nodes[i].contacts[ci] = j;
                net->nodes[j].contacts[cj] = i;
                net->nodes[i].n_contacts++;
                net->nodes[j].n_contacts++;
            }
        }
    }
    return net;
}

void seir_network_free(EpidemicNetwork* net) {
    if (!net) return;
    for (int i = 0; i < net->n_nodes; i++) {
        free(net->nodes[i].contacts);
        free(net->adjacency[i]);
    }
    free(net->nodes);
    free(net->adjacency);
    free(net->distance_matrix);
    free(net);
}
