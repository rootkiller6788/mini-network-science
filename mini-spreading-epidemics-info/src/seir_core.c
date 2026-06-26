#include "seir_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

/* ================================================================
 * Parameter Sets
 * ================================================================ */

EpidemicParams seir_params_default(void) {
    EpidemicParams p;
    memset(&p, 0, sizeof(p));
    p.beta  = 0.3;
    p.gamma = 0.2;
    p.sigma = 0.5;
    return p;
}

EpidemicParams seir_params_covid_like(void) {
    EpidemicParams p;
    memset(&p, 0, sizeof(p));
    p.beta  = 0.50;
    p.sigma = 0.192;
    p.gamma = 0.071;
    p.alpha = 0.01;
    p.rho   = 0.05;
    p.eta   = 0.02;
    return p;
}

EpidemicParams seir_params_influenza_like(void) {
    EpidemicParams p;
    memset(&p, 0, sizeof(p));
    p.beta  = 0.30;
    p.sigma = 0.50;
    p.gamma = 0.20;
    p.omega = 0.0027;
    return p;
}

EpidemicParams seir_params_measles_like(void) {
    EpidemicParams p;
    memset(&p, 0, sizeof(p));
    p.beta  = 1.5;
    p.sigma = 0.125;
    p.gamma = 0.1;
    return p;
}

EpidemicParams seir_params_ebola_like(void) {
    EpidemicParams p;
    memset(&p, 0, sizeof(p));
    p.beta  = 0.4;
    p.sigma = 0.1;
    p.gamma = 0.2;
    p.alpha = 0.1;
    return p;
}

/* ================================================================
 * State Management
 * ================================================================ */

EpidemicState seir_state_create(double N, double S0, double E0,
                                 double I0, double R0, double V0) {
    EpidemicState st;
    memset(&st, 0, sizeof(st));
    st.S = (S0 >= 0) ? S0 : N - I0 - E0 - R0 - V0;
    st.E = (E0 >= 0) ? E0 : 0.0;
    st.I = (I0 >= 0) ? I0 : 1.0;
    st.R = (R0 >= 0) ? R0 : 0.0;
    st.V = (V0 >= 0) ? V0 : 0.0;
    st.N = N;
    st.t = 0.0;
    seir_state_normalize(&st);
    return st;
}

EpidemicState seir_state_create_pct(double N, double sp, double ep,
                                     double ip, double rp, double vp) {
    EpidemicState st;
    memset(&st, 0, sizeof(st));
    st.S = N * sp / 100.0;
    st.E = N * ep / 100.0;
    st.I = N * ip / 100.0;
    st.R = N * rp / 100.0;
    st.V = N * vp / 100.0;
    st.N = N;
    st.t = 0.0;
    seir_state_normalize(&st);
    return st;
}

void seir_state_free(EpidemicState* st) {
    (void)st;
}

void seir_state_normalize(EpidemicState* st) {
    double total = st->S + st->E + st->I + st->R + st->V + st->Q + st->H;
    if (total > 0 && fabs(total - st->N) > 1e-9) {
        st->N = total + st->D;
    }
    if (st->S < 0) st->S = 0;
    if (st->E < 0) st->E = 0;
    if (st->I < 0) st->I = 0;
}

void seir_state_print(const EpidemicState* st) {
    printf("t=%.2f | S=%.0f E=%.0f I=%.0f R=%.0f V=%.0f Q=%.0f H=%.0f D=%.0f | N=%.0f\n",
           st->t, st->S, st->E, st->I, st->R, st->V, st->Q, st->H, st->D, st->N);
}

const char* seir_compartment_name(Compartment c) {
    switch (c) {
        case COMPARTMENT_SUSCEPTIBLE:  return "S";
        case COMPARTMENT_EXPOSED:      return "E";
        case COMPARTMENT_INFECTED:     return "I";
        case COMPARTMENT_RECOVERED:    return "R";
        case COMPARTMENT_VACCINATED:   return "V";
        case COMPARTMENT_QUARANTINED:  return "Q";
        case COMPARTMENT_HOSPITALIZED: return "H";
        case COMPARTMENT_DEAD:         return "D";
        default: return "?";
    }
}

const char* seir_model_name(EpidemicModel m) {
    switch (m) {
        case MODEL_SIR:   return "SIR";
        case MODEL_SIS:   return "SIS";
        case MODEL_SIRS:  return "SIRS";
        case MODEL_SEIR:  return "SEIR";
        case MODEL_SEIRS: return "SEIRS";
        case MODEL_SIVR:  return "SIVR";
        case MODEL_MSEIR: return "MSEIR";
        default: return "UNKNOWN";
    }
}

/* ================================================================
 * Reproduction Number R0
 * ================================================================ */

ReproductionNumber seir_compute_r0(const EpidemicParams* p) {
    ReproductionNumber r;
    memset(&r, 0, sizeof(r));
    double total_removal = p->gamma + p->alpha + p->mu_death;
    if (total_removal > 1e-12) {
        r.r0_value = p->beta / total_removal;
    } else {
        r.r0_value = 1e6;
    }
    r.duration_infectious = (total_removal > 1e-12) ? 1.0 / total_removal : 1e6;
    r.contact_rate = p->beta;
    r.herd_immunity_threshold = (r.r0_value > 1.0) ? 1.0 - 1.0 / r.r0_value : 0.0;
    r.vaccination_coverage_needed = r.herd_immunity_threshold;
    /* Generation time: T_g = 1/sigma + 1/gamma for SEIR */
    if (p->sigma > 1e-12 && p->gamma > 1e-12) {
        r.generation_time = 1.0 / p->sigma + 1.0 / p->gamma;
    } else if (p->gamma > 1e-12) {
        r.generation_time = 1.0 / p->gamma;
    } else {
        r.generation_time = r.duration_infectious;
    }
    r.r_effective = r.r0_value;
    return r;
}

ReproductionNumber seir_compute_r0_network(const EpidemicParams* p,
                                            const double* degree_dist, int max_k) {
    /* Network R0 via heterogeneous mean-field (Pastor-Satorras & Vespignani 2001)
     * R0_net = (beta/gamma) * <k^2> / <k> */
    ReproductionNumber r;
    memset(&r, 0, sizeof(r));
    double total_removal = p->gamma + p->alpha + p->mu_death;
    double lambda = (total_removal > 1e-12) ? p->beta / total_removal : 1e6;
    
    double avg_k = 0.0, avg_k2 = 0.0, total_p = 0.0;
    for (int k = 0; k <= max_k; k++) {
        total_p += degree_dist[k];
        avg_k   += k * degree_dist[k];
        avg_k2  += (double)k * k * degree_dist[k];
    }
    if (fabs(total_p - 1.0) > 0.01 && total_p > 1e-12) {
        avg_k  /= total_p;
        avg_k2 /= total_p;
    }
    
    if (avg_k > 1e-12) {
        r.r0_value = lambda * avg_k2 / avg_k;
    } else {
        r.r0_value = 0.0;
    }
    r.duration_infectious = (total_removal > 1e-12) ? 1.0 / total_removal : 1e6;
    r.herd_immunity_threshold = (r.r0_value > 1.0) ? 1.0 - 1.0 / r.r0_value : 0.0;
    r.vaccination_coverage_needed = r.herd_immunity_threshold;
    r.r_effective = r.r0_value;
    return r;
}

double seir_effective_r(const ReproductionNumber* r0,
                        double fraction_susceptible, double intervention_efficacy) {
    return r0->r0_value * fraction_susceptible * (1.0 - intervention_efficacy);
}

double seir_herd_immunity_threshold(double r0) {
    if (r0 <= 1.0) return 0.0;
    return 1.0 - 1.0 / r0;
}

/* ================================================================
 * Force of Infection & Epidemiological Quantities
 * ================================================================ */

double seir_force_of_infection(double beta, double I, double N) {
    (void)N;
    /* Mass-action: lambda = beta * I (density-dependent) */
    return beta * I;
}

double seir_force_of_infection_freq(double beta, double I, double N) {
    /* Frequency-dependent: lambda = beta * I/N */
    if (N < 1e-12) return 0.0;
    return beta * I / N;
}

double seir_force_of_infection_network(double beta, const double* states,
                                        const double* const* adj, int n, int node_idx) {
    /* Sum over infectious neighbors: lambda_i = beta * sum_j A_ij * I_j */
    double force = 0.0;
    for (int j = 0; j < n; j++) {
        if (adj[node_idx][j] > 0 && states[j] == 2.0) { /* COMPARTMENT_INFECTED = 2 */
            force += beta * adj[node_idx][j];
        }
    }
    return force;
}

double seir_generation_time(const EpidemicParams* p) {
    /* T_g = 1/sigma + 1/gamma (latent + infectious) */
    double tg = 0.0;
    if (p->sigma > 1e-12) tg += 1.0 / p->sigma;
    if (p->gamma > 1e-12) tg += 1.0 / p->gamma;
    return (tg > 1e-12) ? tg : 1.0;
}

double seir_serial_interval(const EpidemicParams* p) {
    /* Serial interval approximately equals generation time for SEIR */
    return seir_generation_time(p);
}

double seir_likelihood_infection(double beta, double I, double S, double dt) {
    /* Probability of at least one infection event in time dt
     * P(infection) = 1 - exp(-beta * I * S/N * dt) */
    double rate = beta * I * S;
    if (rate < 1e-12) return 0.0;
    return 1.0 - exp(-rate * dt);
}

double seir_growth_rate_early(const EpidemicParams* p) {
    /* Early exponential growth rate r for SEIR:
     * r = sqrt((sigma+gamma)^2/4 + sigma*beta - (sigma+gamma)/2)
     * Approximated from linearization around disease-free equilibrium. */
    double sg = p->sigma + p->gamma;
    double disc = sg * sg / 4.0 + p->sigma * (p->beta - p->gamma);
    if (disc < 0) disc = 0;
    return sqrt(disc) - sg / 2.0;
}

/* ================================================================
 * Epidemic Threshold on Networks
 * Pastor-Satorras & Vespignani (2001): lambda_c = <k> / <k^2>
 * ================================================================ */

EpidemicThreshold seir_threshold_network(const EpidemicParams* p,
                                          const double* degree_dist, int max_k) {
    EpidemicThreshold th;
    memset(&th, 0, sizeof(th));
    th.degree_distribution = (double*)malloc((max_k + 1) * sizeof(double));
    if (!th.degree_distribution) { th.max_degree = 0; return th; }
    th.max_degree = max_k;
    
    double total_p = 0.0;
    th.avg_degree = 0.0;
    th.second_moment = 0.0;
    for (int k = 0; k <= max_k; k++) {
        th.degree_distribution[k] = degree_dist[k];
        total_p += degree_dist[k];
        th.avg_degree += k * degree_dist[k];
        th.second_moment += (double)k * k * degree_dist[k];
    }
    if (total_p > 1e-12) {
        th.avg_degree /= total_p;
        th.second_moment /= total_p;
    }
    
    double total_removal = p->gamma + p->alpha + p->mu_death;
    th.lambda = (total_removal > 1e-12) ? p->beta / total_removal : 1e6;
    th.lambda_c = (th.second_moment > 1e-12) ? th.avg_degree / th.second_moment : 1e6;
    th.above_threshold = (th.lambda > th.lambda_c);
    
    if (th.above_threshold) {
        th.endemic_prevalence = (th.lambda - th.lambda_c) / th.lambda;
    }
    return th;
}

EpidemicThreshold seir_threshold_scale_free(const EpidemicParams* p,
                                              double gamma_exp, double k_min, double k_max) {
    int max_k = (int)k_max;
    double* dist = (double*)calloc(max_k + 1, sizeof(double));
    if (!dist) { EpidemicThreshold th; memset(&th,0,sizeof(th)); return th; }
    double norm = 0.0;
    for (int k = (int)k_min; k <= max_k; k++) {
        dist[k] = pow((double)k, -gamma_exp);
        norm += dist[k];
    }
    if (norm > 1e-12) {
        for (int k = 0; k <= max_k; k++) dist[k] /= norm;
    }
    EpidemicThreshold th = seir_threshold_network(p, dist, max_k);
    free(dist);
    return th;
}

EpidemicThreshold seir_threshold_erdos_renyi(const EpidemicParams* p, double avg_degree) {
    /* Erdos-Renyi: P(k) ~ Poisson(avg_k)
     * <k> = avg_k, <k^2> = avg_k^2 + avg_k
     * lambda_c = 1 / (avg_k + 1) */
    int max_k = (int)(avg_degree * 5);
    if (max_k < 10) max_k = 10;
    double* dist = (double*)calloc(max_k + 1, sizeof(double));
    if (!dist) { EpidemicThreshold th; memset(&th,0,sizeof(th)); return th; }
    double norm = 0.0;
    for (int k = 0; k <= max_k; k++) {
        double log_pmf = k * log(avg_degree) - avg_degree - lgamma(k + 1.0);
        dist[k] = exp(log_pmf);
        norm += dist[k];
    }
    if (norm > 1e-12) {
        for (int k = 0; k <= max_k; k++) dist[k] /= norm;
    }
    EpidemicThreshold th = seir_threshold_network(p, dist, max_k);
    free(dist);
    return th;
}

double seir_threshold_configuration_model(const EpidemicParams* p,
                                           double avg_k, double avg_k2) {
    double total_removal = p->gamma + p->alpha + p->mu_death;
    /* lambda = */ (void)((total_removal > 1e-12) ? p->beta / total_removal : 1e6);
    if (avg_k2 > 1e-12) {
        return avg_k / avg_k2;
    }
    return 1e6;
}

/* ================================================================
 * Final Epidemic Size - Kermack-McKendrick Transcendental Equation
 * r_inf = 1 - exp(-R0 * r_inf)
 * Solved via Newton's method:
 *   f(r) = r - 1 + exp(-R0 * r)
 *   f'(r) = 1 - R0 * exp(-R0 * r)
 *   r_{n+1} = r_n - f(r_n) / f'(r_n)
 * ================================================================ */

FinalEpidemicSize seir_final_size_sir(double r0, double tol, int max_iter) {
    FinalEpidemicSize result;
    memset(&result, 0, sizeof(result));
    
    if (r0 <= 1.0) {
        result.r_infinity = 0.0;
        result.transcendental_residual = 0.0;
        result.converged = true;
        return result;
    }
    
    /* Newton iteration starting from r = 0.5 */
    double r = 0.5;
    for (int i = 0; i < max_iter; i++) {
        double f = r - 1.0 + exp(-r0 * r);
        double df = 1.0 - r0 * exp(-r0 * r);
        if (fabs(df) < 1e-15) break;
        double dr = f / df;
        r -= dr;
        if (fabs(dr) < tol) {
            result.r_infinity = r;
            result.transcendental_residual = fabs(f);
            result.iterations = i + 1;
            result.converged = true;
            return result;
        }
    }
    result.r_infinity = r;
    result.transcendental_residual = fabs(r - 1.0 + exp(-r0 * r));
    result.iterations = max_iter;
    result.converged = false;
    return result;
}

FinalEpidemicSize seir_final_size_seir(const EpidemicParams* p, double tol) {
    /* For SEIR, the final size equation is approximately the same as SIR
     * because the exposed period doesn't affect the total number infected,
     * only the timing. R0 for SEIR = beta / gamma. */
    double r0_seir = p->beta / (p->gamma + p->alpha);
    return seir_final_size_sir(r0_seir, tol, 100);
}

double seir_final_size_implicit(double r0, double guess, double tol) {
    /* Direct transcendental equation evaluation */
    if (r0 <= 0) return 0.0;
    double r = guess;
    for (int i = 0; i < 200; i++) {
        double r_new = 1.0 - exp(-r0 * r);
        if (fabs(r_new - r) < tol) return r_new;
        r = r_new;
    }
    return r;
}

/* ================================================================
 * Trajectory Management
 * ================================================================ */

EpidemicTrajectory* seir_trajectory_create(int capacity) {
    EpidemicTrajectory* traj = (EpidemicTrajectory*)malloc(sizeof(EpidemicTrajectory));
    if (!traj) return NULL;
    memset(traj, 0, sizeof(EpidemicTrajectory));
    traj->capacity = capacity;
    traj->time_points = (double*)malloc(capacity * sizeof(double));
    traj->S_traj = (double*)malloc(capacity * sizeof(double));
    traj->E_traj = (double*)malloc(capacity * sizeof(double));
    traj->I_traj = (double*)malloc(capacity * sizeof(double));
    traj->R_traj = (double*)malloc(capacity * sizeof(double));
    traj->V_traj = (double*)malloc(capacity * sizeof(double));
    traj->Q_traj = (double*)malloc(capacity * sizeof(double));
    traj->H_traj = (double*)malloc(capacity * sizeof(double));
    traj->D_traj = (double*)malloc(capacity * sizeof(double));
    if (!traj->time_points || !traj->S_traj || !traj->I_traj || !traj->R_traj) {
        seir_trajectory_free(traj);
        return NULL;
    }
    return traj;
}

void seir_trajectory_free(EpidemicTrajectory* traj) {
    if (!traj) return;
    free(traj->time_points);
    free(traj->S_traj);
    free(traj->E_traj);
    free(traj->I_traj);
    free(traj->R_traj);
    free(traj->V_traj);
    free(traj->Q_traj);
    free(traj->H_traj);
    free(traj->D_traj);
    free(traj);
}

void seir_trajectory_record(EpidemicTrajectory* traj, double t, const EpidemicState* st) {
    if (!traj || traj->n_points >= traj->capacity) return;
    int i = traj->n_points;
    traj->time_points[i] = t;
    traj->S_traj[i] = st->S;
    traj->E_traj[i] = st->E;
    traj->I_traj[i] = st->I;
    traj->R_traj[i] = st->R;
    traj->V_traj[i] = st->V;
    traj->Q_traj[i] = st->Q;
    traj->H_traj[i] = st->H;
    traj->D_traj[i] = st->D;
    traj->n_points++;
}

void seir_trajectory_print(const EpidemicTrajectory* traj, int max_rows) {
    if (!traj) return;
    int n = traj->n_points;
    if (max_rows > 0 && max_rows < n) n = max_rows;
    printf("Time,S,E,I,R,V,Q,H,D\n");
    for (int i = 0; i < n; i++) {
        printf("%.2f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f\n",
               traj->time_points[i], traj->S_traj[i], traj->E_traj[i],
               traj->I_traj[i], traj->R_traj[i], traj->V_traj[i],
               traj->Q_traj[i], traj->H_traj[i], traj->D_traj[i]);
    }
}

double seir_trajectory_peak_infected(const EpidemicTrajectory* traj) {
    if (!traj || traj->n_points == 0) return 0.0;
    double peak = traj->I_traj[0];
    for (int i = 1; i < traj->n_points; i++) {
        if (traj->I_traj[i] > peak) peak = traj->I_traj[i];
    }
    return peak;
}

double seir_trajectory_peak_time(const EpidemicTrajectory* traj) {
    if (!traj || traj->n_points == 0) return 0.0;
    double peak = traj->I_traj[0];
    int peak_idx = 0;
    for (int i = 1; i < traj->n_points; i++) {
        if (traj->I_traj[i] > peak) {
            peak = traj->I_traj[i];
            peak_idx = i;
        }
    }
    return traj->time_points[peak_idx];
}

double seir_trajectory_final_size(const EpidemicTrajectory* traj) {
    if (!traj || traj->n_points == 0) return 0.0;
    int last = traj->n_points - 1;
    double total_affected = traj->R_traj[last] + traj->D_traj[last];
    double N = traj->S_traj[0] + traj->E_traj[0] + traj->I_traj[0]
             + traj->R_traj[0] + traj->D_traj[0];
    if (N < 1.0) return 0.0;
    return total_affected / N;
}

double seir_trajectory_epidemic_duration(const EpidemicTrajectory* traj, double threshold) {
    if (!traj || traj->n_points < 2) return 0.0;
    /* Find first time I exceeds threshold and first time after peak when I drops below */
    double peak = seir_trajectory_peak_infected(traj);
    if (peak < threshold) return 0.0;
    
    double t_start = -1.0, t_end = -1.0;
    for (int i = 0; i < traj->n_points; i++) {
        if (t_start < 0 && traj->I_traj[i] >= threshold) {
            t_start = traj->time_points[i];
        }
    }
    for (int i = traj->n_points - 1; i >= 0; i--) {
        if (t_end < 0 && traj->I_traj[i] >= threshold) {
            t_end = traj->time_points[i];
        }
    }
    if (t_start >= 0 && t_end >= 0) {
        return t_end - t_start;
    }
    return 0.0;
}

double seir_trajectory_attack_rate(const EpidemicTrajectory* traj) {
    return seir_trajectory_final_size(traj);
}

int seir_trajectory_days_above_threshold(const EpidemicTrajectory* traj, double ith) {
    if (!traj) return 0;
    int count = 0;
    for (int i = 0; i < traj->n_points; i++) {
        if (traj->I_traj[i] >= ith) count++;
    }
    return count;
}

/* ================================================================
 * ODE Right-Hand-Side Functions
 * ================================================================ */

/* SIR: dS/dt = -beta*S*I/N, dI/dt = beta*S*I/N - gamma*I, dR/dt = gamma*I */
void seir_rhs_sir(const double* y, double t, const EpidemicParams* p, double* dydt) {
    (void)t;
    double S = y[0], I = y[1], R = y[2];
    double N = S + I + R;
    if (N < 1e-12) { dydt[0]=0; dydt[1]=0; dydt[2]=0; return; }
    double foi = p->beta * I / N;
    dydt[0] = -foi * S + p->mu_birth * N - p->mu_death * S;
    dydt[1] =  foi * S - p->gamma * I - p->mu_death * I - p->alpha * I;
    dydt[2] =  p->gamma * I - p->mu_death * R;
}

/* SEIR: adds exposed compartment */
void seir_rhs_seir(const double* y, double t, const EpidemicParams* p, double* dydt) {
    (void)t;
    double S = y[0], E = y[1], I = y[2], R = y[3];
    double N = S + E + I + R;
    if (N < 1e-12) { dydt[0]=0; dydt[1]=0; dydt[2]=0; dydt[3]=0; return; }
    double foi = p->beta * I / N;
    dydt[0] = -foi * S + p->mu_birth * N - p->mu_death * S;
    dydt[1] =  foi * S - p->sigma * E - p->mu_death * E;
    dydt[2] =  p->sigma * E - p->gamma * I - p->mu_death * I - p->alpha * I;
    dydt[3] =  p->gamma * I - p->mu_death * R;
}

/* SIS: dS/dt = -beta*S*I/N + gamma*I, dI/dt = beta*S*I/N - gamma*I */
void seir_rhs_sis(const double* y, double t, const EpidemicParams* p, double* dydt) {
    (void)t;
    double S = y[0], I = y[1];
    double N = S + I;
    if (N < 1e-12) { dydt[0]=0; dydt[1]=0; return; }
    double foi = p->beta * I / N;
    dydt[0] = -foi * S + p->gamma * I + p->mu_birth * N - p->mu_death * S;
    dydt[1] =  foi * S - p->gamma * I - p->mu_death * I;
}

/* SIRS: waning immunity omega: R -> S */
void seir_rhs_sirs(const double* y, double t, const EpidemicParams* p, double* dydt) {
    (void)t;
    double S = y[0], I = y[1], R = y[2];
    double N = S + I + R;
    if (N < 1e-12) { dydt[0]=0; dydt[1]=0; dydt[2]=0; return; }
    double foi = p->beta * I / N;
    dydt[0] = -foi * S + p->omega * R + p->mu_birth * N - p->mu_death * S;
    dydt[1] =  foi * S - p->gamma * I - p->mu_death * I;
    dydt[2] =  p->gamma * I - p->omega * R - p->mu_death * R;
}

/* SEIRS: SEIR with waning immunity */
void seir_rhs_seirs(const double* y, double t, const EpidemicParams* p, double* dydt) {
    (void)t;
    double S = y[0], E = y[1], I = y[2], R = y[3];
    double N = S + E + I + R;
    if (N < 1e-12) { dydt[0]=0; dydt[1]=0; dydt[2]=0; dydt[3]=0; return; }
    double foi = p->beta * I / N;
    dydt[0] = -foi * S + p->omega * R + p->mu_birth * N - p->mu_death * S;
    dydt[1] =  foi * S - p->sigma * E - p->mu_death * E;
    dydt[2] =  p->sigma * E - p->gamma * I - p->mu_death * I - p->alpha * I;
    dydt[3] =  p->gamma * I - p->omega * R - p->mu_death * R;
}

/* ================================================================
 * RK4 ODE Solvers for Compartmental Models
 * ================================================================ */

/* Generic RK4 step for n-dimensional system */
static void rk4_step(void (*rhs)(const double*, double, const EpidemicParams*, double*),
                      double* y, double t, const EpidemicParams* p, double dt, int n) {
    double* k1 = (double*)malloc(4 * n * sizeof(double));
    if (!k1) return;
    double* k2 = k1 + n;
    double* k3 = k2 + n;
    double* k4 = k3 + n;
    double* ytmp = (double*)malloc(n * sizeof(double));
    if (!ytmp) { free(k1); return; }
    
    rhs(y, t, p, k1);
    for (int i = 0; i < n; i++) ytmp[i] = y[i] + 0.5 * dt * k1[i];
    rhs(ytmp, t + 0.5*dt, p, k2);
    for (int i = 0; i < n; i++) ytmp[i] = y[i] + 0.5 * dt * k2[i];
    rhs(ytmp, t + 0.5*dt, p, k3);
    for (int i = 0; i < n; i++) ytmp[i] = y[i] + dt * k3[i];
    rhs(ytmp, t + dt, p, k4);
    for (int i = 0; i < n; i++) {
        y[i] += (dt / 6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
    }
    free(k1);
    free(ytmp);
}

void seir_ode_rk4_sir(EpidemicState* st, const EpidemicParams* p,
                       double dt, int n_steps, EpidemicTrajectory* traj) {
    if (!st) return;
    double y[3] = {st->S, st->I, st->R};
    for (int step = 0; step < n_steps; step++) {
        if (traj) seir_trajectory_record(traj, st->t, st);
        rk4_step(seir_rhs_sir, y, st->t, p, dt, 3);
        st->t += dt;
        st->S = y[0]; st->I = y[1]; st->R = y[2];
        if (st->S < 0) st->S = 0; if (st->I < 0) st->I = 0; if (st->R < 0) st->R = 0;
    }
    if (traj) seir_trajectory_record(traj, st->t, st);
}

void seir_ode_rk4_sis(EpidemicState* st, const EpidemicParams* p,
                       double dt, int n_steps, EpidemicTrajectory* traj) {
    if (!st) return;
    double y[2] = {st->S, st->I};
    for (int step = 0; step < n_steps; step++) {
        if (traj) seir_trajectory_record(traj, st->t, st);
        rk4_step(seir_rhs_sis, y, st->t, p, dt, 2);
        st->t += dt;
        st->S = y[0]; st->I = y[1];
        if (st->S < 0) st->S = 0; if (st->I < 0) st->I = 0;
    }
    if (traj) seir_trajectory_record(traj, st->t, st);
}

void seir_ode_rk4_seir(EpidemicState* st, const EpidemicParams* p,
                        double dt, int n_steps, EpidemicTrajectory* traj) {
    if (!st) return;
    double y[4] = {st->S, st->E, st->I, st->R};
    for (int step = 0; step < n_steps; step++) {
        if (traj) seir_trajectory_record(traj, st->t, st);
        rk4_step(seir_rhs_seir, y, st->t, p, dt, 4);
        st->t += dt;
        st->S = y[0]; st->E = y[1]; st->I = y[2]; st->R = y[3];
        if (st->S < 0) st->S = 0; if (st->E < 0) st->E = 0;
        if (st->I < 0) st->I = 0; if (st->R < 0) st->R = 0;
    }
    if (traj) seir_trajectory_record(traj, st->t, st);
}

void seir_ode_rk4_sirs(EpidemicState* st, const EpidemicParams* p,
                        double dt, int n_steps, EpidemicTrajectory* traj) {
    if (!st) return;
    double y[3] = {st->S, st->I, st->R};
    for (int step = 0; step < n_steps; step++) {
        if (traj) seir_trajectory_record(traj, st->t, st);
        rk4_step(seir_rhs_sirs, y, st->t, p, dt, 3);
        st->t += dt;
        st->S = y[0]; st->I = y[1]; st->R = y[2];
        if (st->S < 0) st->S = 0; if (st->I < 0) st->I = 0; if (st->R < 0) st->R = 0;
    }
    if (traj) seir_trajectory_record(traj, st->t, st);
}

void seir_ode_rk4_seirs(EpidemicState* st, const EpidemicParams* p,
                         double dt, int n_steps, EpidemicTrajectory* traj) {
    if (!st) return;
    double y[4] = {st->S, st->E, st->I, st->R};
    for (int step = 0; step < n_steps; step++) {
        if (traj) seir_trajectory_record(traj, st->t, st);
        rk4_step(seir_rhs_seirs, y, st->t, p, dt, 4);
        st->t += dt;
        st->S = y[0]; st->E = y[1]; st->I = y[2]; st->R = y[3];
        if (st->S < 0) st->S = 0; if (st->E < 0) st->E = 0;
        if (st->I < 0) st->I = 0; if (st->R < 0) st->R = 0;
    }
    if (traj) seir_trajectory_record(traj, st->t, st);
}

void seir_ode_rk4_sivr(EpidemicState* st, const EpidemicParams* p,
                        double dt, int n_steps, EpidemicTrajectory* traj) {
    if (!st) return;
    /* Simplification: SIVR reduces to SIR if V pathway small */
    double y[3] = {st->S, st->I, st->R};
    for (int step = 0; step < n_steps; step++) {
        if (traj) seir_trajectory_record(traj, st->t, st);
        rk4_step(seir_rhs_sir, y, st->t, p, dt, 3);
        st->t += dt;
        st->S = y[0] * (1.0 - p->nu * dt);  /* Vaccination removal from S */
        st->V += y[0] * p->nu * dt;
        st->I = y[1]; st->R = y[2];
        if (st->S < 0) st->S = 0; if (st->I < 0) st->I = 0;
    }
    if (traj) seir_trajectory_record(traj, st->t, st);
}

void seir_ode_rk4_generic(EpidemicState* st, const EpidemicParams* p,
                           EpidemicModel model, double dt, int n_steps,
                           EpidemicTrajectory* traj) {
    switch (model) {
        case MODEL_SIR:  seir_ode_rk4_sir(st, p, dt, n_steps, traj); break;
        case MODEL_SIS:  seir_ode_rk4_sis(st, p, dt, n_steps, traj); break;
        case MODEL_SEIR: seir_ode_rk4_seir(st, p, dt, n_steps, traj); break;
        case MODEL_SIRS: seir_ode_rk4_sirs(st, p, dt, n_steps, traj); break;
        case MODEL_SEIRS:seir_ode_rk4_seirs(st, p, dt, n_steps, traj); break;
        case MODEL_SIVR: seir_ode_rk4_sivr(st, p, dt, n_steps, traj); break;
        default: break;
    }
}

/* ================================================================
 * Branching Process Methods
 * Galton-Watson process for early epidemic phase analysis
 * ================================================================ */

BranchingProcess seir_branching_process(double r0, double dispersion_k) {
    BranchingProcess bp;
    memset(&bp, 0, sizeof(bp));
    bp.critical_threshold = 1.0;
    
    /* Max offspring: mean + 10 * sd, or at least 20 */
    double variance = r0 + r0 * r0 / dispersion_k; /* Negative binomial variance */
    bp.max_offspring = (int)(r0 + 10.0 * sqrt(variance));
    if (bp.max_offspring < 20) bp.max_offspring = 20;
    
    bp.offspring_distribution = (double*)malloc((bp.max_offspring + 1) * sizeof(double));
    if (!bp.offspring_distribution) return bp;
    
    /* Negative binomial offspring distribution:
     * P(Z = n) = Gamma(k+n) / (Gamma(k) * n!) * (k/(k+R0))^k * (R0/(k+R0))^n */
    double p = dispersion_k / (dispersion_k + r0);
    double pgf_sum = 0.0;
    
    for (int n = 0; n <= bp.max_offspring; n++) {
        if (dispersion_k > 0) {
            double log_prob = lgamma(dispersion_k + n) - lgamma(dispersion_k)
                            - lgamma(n + 1.0)
                            + dispersion_k * log(p) + n * log(1.0 - p);
            bp.offspring_distribution[n] = exp(log_prob);
        } else {
            /* Poisson limit: dispersion_k -> infinity */
            if (n == 0) {
                bp.offspring_distribution[n] = exp(-r0);
            } else {
                bp.offspring_distribution[n] = bp.offspring_distribution[n-1] * r0 / n;
            }
        }
        pgf_sum += bp.offspring_distribution[n];
    }
    bp.pgf_at_one = pgf_sum;
    
    /* Extinction probability q solves q = G(q) where G is the PGF.
     * For R0 <= 1, q = 1 (extinction certain).
     * For R0 > 1, iterate q_{n+1} = G(q_n) from q_0 = 0. */
    if (r0 <= 1.0) {
        bp.extinction_probability = 1.0;
    } else {
        double q = 0.0;
        for (int iter = 0; iter < 1000; iter++) {
            double q_new = 0.0;
            double q_pow = 1.0;
            for (int n = 0; n <= bp.max_offspring; n++) {
                q_new += bp.offspring_distribution[n] * q_pow;
                q_pow *= q;
            }
            if (fabs(q_new - q) < 1e-12) {
                q = q_new;
                break;
            }
            q = q_new;
        }
        bp.extinction_probability = q;
    }
    
    /* Outbreak size moments (conditioned on non-extinction for R0 > 1) */
    if (r0 > 1.0 && bp.extinction_probability < 1.0) {
        bp.outbreak_size_mean = 1.0 / (1.0 - r0 * bp.extinction_probability);
        bp.outbreak_size_variance = bp.outbreak_size_mean * bp.outbreak_size_mean
                                    * (r0 * r0 * bp.extinction_probability
                                       + r0 - 1.0 + 1.0/bp.outbreak_size_mean);
    }
    
    return bp;
}

double seir_extinction_prob(double r0, double dispersion_k, int initial_cases) {
    if (r0 <= 1.0) return 1.0;
    /* Extinction probability with initial_cases = q^initial_cases */
    BranchingProcess bp = seir_branching_process(r0, dispersion_k);
    double q = bp.extinction_probability;
    free(bp.offspring_distribution);
    return pow(q, initial_cases);
}

double seir_outbreak_size_cdf(double r0, double k, int size) {
    /* P(outbreak size <= size) = extinction_prob + ... */
    (void)k;
    if (r0 <= 1.0) return 1.0;
    /* Approximate: P(size > s) ~ exp(-s / mean_size) for large s */
    if (size <= 0) return 0.0;
    double mean = 1.0 / (r0 - 1.0);
    return 1.0 - exp(-(double)size / mean);
}

double seir_supercritical_outbreak_prob(double r0, double dispersion_k) {
    /* Probability of a major outbreak = 1 - q (extinction probability) */
    if (r0 <= 1.0) return 0.0;
    return 1.0 - seir_extinction_prob(r0, dispersion_k, 1);
}
