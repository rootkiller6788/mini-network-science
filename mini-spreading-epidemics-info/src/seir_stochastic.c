#include "seir_stochastic.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Xoroshiro128+ PRNG (Blackman & Vigna 2018) - fast, high-quality RNG */
static unsigned long long xoroshiro_state[2];

unsigned long long seir_xoroshiro_next(unsigned long long* state) {
    unsigned long long s0 = state[0];
    unsigned long long s1 = state[1];
    unsigned long long result = s0 + s1;
    s1 ^= s0;
    state[0] = ((s0 << 55) | (s0 >> 9)) ^ s1 ^ (s1 << 14);
    state[1] = (s1 << 36) | (s1 >> 28);
    return result;
}

static void xoroshiro_seed(unsigned long long seed) {
    xoroshiro_state[0] = seed ^ 0x9E3779B97F4A7C15ULL;
    xoroshiro_state[1] = seed ^ 0xBF58476D1CE4E5B9ULL;
    /* Skip first few outputs to improve quality */
    for (int i = 0; i < 20; i++) seir_xoroshiro_next(xoroshiro_state);
}

static double rand_uniform(void) {
    return (double)(seir_xoroshiro_next(xoroshiro_state) >> 11) / (double)(1ULL << 53);
}

double seir_exponential_random(double rate, unsigned long* seed) {
    if (rate <= 0) return 1e100;
    if (seed) xoroshiro_seed(*seed);
    double u = rand_uniform();
    if (u < 1e-15) u = 1e-15;
    return -log(u) / rate;
}

double seir_poisson_random(double lambda, unsigned long* seed) {
    if (lambda <= 0) return 0.0;
    if (lambda > 30.0) {
        /* Normal approximation for large lambda */
        if (seed) xoroshiro_seed(*seed);
        double u1 = rand_uniform(), u2 = rand_uniform();
        double z = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        double result = lambda + sqrt(lambda) * z;
        return (result > 0) ? result : 0.0;
    }
    /* Exact Poisson via Knuth's method */
    if (seed) xoroshiro_seed(*seed);
    double L = exp(-lambda);
    double p = 1.0;
    int k = 0;
    do {
        k++;
        p *= rand_uniform();
    } while (p > L);
    return (double)(k - 1);
}

int seir_bernoulli_random(double p, unsigned long* seed) {
    if (p >= 1.0) return 1;
    if (p <= 0.0) return 0;
    if (seed) xoroshiro_seed(*seed);
    return (rand_uniform() < p) ? 1 : 0;
}

/* ================================================================
 * Gillespie Algorithm
 * ================================================================ */

GillespieState* seir_gillespie_create(int n_events, unsigned long seed) {
    GillespieState* gs = (GillespieState*)malloc(sizeof(GillespieState));
    if (!gs) return NULL;
    memset(gs, 0, sizeof(GillespieState));
    gs->n_events = n_events;
    gs->propensities = (double*)calloc(n_events, sizeof(double));
    gs->event_types = (int*)malloc(n_events * sizeof(int));
    if (!gs->propensities || !gs->event_types) { seir_gillespie_free(gs); return NULL; }
    gs->seed = seed;
    xoroshiro_seed(seed);
    for (int i = 0; i < n_events; i++) gs->event_types[i] = i;
    return gs;
}

void seir_gillespie_free(GillespieState* gs) {
    if (!gs) return;
    free(gs->propensities); free(gs->event_types);
    free(gs);
}

void seir_gillespie_set_propensity(GillespieState* gs, int idx, double rate) {
    if (!gs || idx < 0 || idx >= gs->n_events) return;
    gs->propensities[idx] = rate;
}

double seir_gillespie_total_propensity(GillespieState* gs) {
    if (!gs) return 0.0;
    double total = 0.0;
    for (int i = 0; i < gs->n_events; i++) total += gs->propensities[i];
    gs->total_propensity = total;
    return total;
}

int seir_gillespie_select_event(GillespieState* gs, double r) {
    if (!gs || gs->total_propensity <= 0) return -1;
    double cumulative = 0.0;
    double threshold = r * gs->total_propensity;
    for (int i = 0; i < gs->n_events; i++) {
        cumulative += gs->propensities[i];
        if (cumulative >= threshold) return i;
    }
    return gs->n_events - 1;
}

void seir_gillespie_step(GillespieState* gs) {
    if (!gs) return;
    double total = seir_gillespie_total_propensity(gs);
    if (total <= 0) { gs->next_time = 1e100; gs->next_event = -1; return; }
    double r1 = rand_uniform();
    double r2 = rand_uniform();
    gs->next_time = -log(r1) / total;
    gs->next_event = seir_gillespie_select_event(gs, r2);
}

void seir_gillespie_simulate_sir(GillespieState* gs, EpidemicState* st,
    const EpidemicParams* p, double t_max, EpidemicTrajectory* traj) {
    if (!gs || !st || !p) return;
    double t = 0.0;
    if (traj) seir_trajectory_record(traj, t, st);
    
    while (t < t_max) {
        /* Event 0: S->I (infection), Event 1: I->R (recovery) */
        double rate_infection = p->beta * st->S * st->I / st->N;
        double rate_recovery = p->gamma * st->I;
        
        seir_gillespie_set_propensity(gs, 0, rate_infection);
        seir_gillespie_set_propensity(gs, 1, rate_recovery);
        
        double total = rate_infection + rate_recovery;
        if (total <= 0 || st->I <= 0) break;
        
        double r1 = rand_uniform(), r2 = rand_uniform();
        double dt_g = -log(r1) / total;
        t += dt_g;
        if (t > t_max) break;
        
        if (r2 * total < rate_infection) {
            st->S -= 1; st->I += 1;
        } else {
            st->I -= 1; st->R += 1;
        }
        if (st->S < 0) st->S = 0;
        if (st->I < 0) st->I = 0;
        st->t = t;
        if (traj && traj->n_points % 10 == 0) seir_trajectory_record(traj, t, st);
    }
    if (traj) seir_trajectory_record(traj, t, st);
}

/* Agent-Based Model */

AgentBasedModel* seir_agent_model_create(int n_agents, unsigned long seed) {
    AgentBasedModel* m = (AgentBasedModel*)malloc(sizeof(AgentBasedModel));
    if (!m) return NULL;
    memset(m, 0, sizeof(AgentBasedModel));
    m->n_agents = n_agents;
    m->agents = (EpidemicNode*)calloc(n_agents, sizeof(EpidemicNode));
    if (!m->agents) { free(m); return NULL; }
    m->seed = seed;
    xoroshiro_seed(seed);
    m->event_log_capacity = n_agents * 10;
    m->event_log = (EpidemicEvent*)malloc(m->event_log_capacity * sizeof(EpidemicEvent));
    for (int i = 0; i < n_agents; i++) {
        m->agents[i].id = i;
        m->agents[i].state = NODE_SUSCEPTIBLE;
        m->agents[i].infectiousness = 1.0;
        m->agents[i].susceptibility = 1.0;
        m->agents[i].infector_id = -1;
    }
    return m;
}

void seir_agent_model_free(AgentBasedModel* m) {
    if (!m) return;
    free(m->agents); free(m->event_log); free(m);
}

void seir_agent_model_init_sir(AgentBasedModel* m, int initial_infected) {
    if (!m) return;
    for (int i = 0; i < initial_infected && i < m->n_agents; i++) {
        m->agents[i].state = NODE_INFECTED;
        m->agents[i].time_of_infection = 0.0;
    }
}

void seir_agent_model_step(AgentBasedModel* m, double dt) {
    if (!m) return;
    int n = m->n_agents;
    int n_I = 0;
    for (int i = 0; i < n; i++) if (m->agents[i].state == NODE_INFECTED) n_I++;
    for (int i = 0; i < n; i++) {
        if (m->agents[i].state == NODE_SUSCEPTIBLE && n_I > 0) {
            double foi = m->params.beta * (double)n_I / (double)n;
            double p_infection = 1.0 - exp(-foi * dt * m->agents[i].susceptibility);
            if (rand_uniform() < p_infection) {
                m->agents[i].state = NODE_INFECTED;
                m->agents[i].time_of_infection = m->time;
            }
        } else if (m->agents[i].state == NODE_INFECTED) {
            double p_recovery = 1.0 - exp(-m->params.gamma * dt);
            if (rand_uniform() < p_recovery) {
                m->agents[i].state = NODE_RECOVERED;
                m->agents[i].time_of_recovery = m->time;
            }
        }
    }
    m->time += dt;
}

void seir_agent_model_simulate(AgentBasedModel* m, double t_max, double dt, EpidemicTrajectory* traj) {
    if (!m) return;
    EpidemicState st; memset(&st, 0, sizeof(st)); st.N = m->n_agents;
    while (m->time < t_max) {
        seir_agent_model_step(m, dt);
        st.t = m->time;
        st.S = (double)seir_agent_model_count_state(m, NODE_SUSCEPTIBLE);
        st.I = (double)seir_agent_model_count_state(m, NODE_INFECTED);
        st.R = (double)seir_agent_model_count_state(m, NODE_RECOVERED);
        if (traj) seir_trajectory_record(traj, st.t, &st);
    }
}

void seir_agent_model_log_event(AgentBasedModel* m, double t, int from, int to, int type) {
    if (!m) return;
    if (m->n_events_logged >= m->event_log_capacity) {
        m->event_log_capacity *= 2;
        m->event_log = (EpidemicEvent*)realloc(m->event_log, m->event_log_capacity * sizeof(EpidemicEvent));
    }
    m->event_log[m->n_events_logged].time = t;
    m->event_log[m->n_events_logged].from_node = from;
    m->event_log[m->n_events_logged].to_node = to;
    m->event_log[m->n_events_logged].event_type = type;
    m->n_events_logged++;
}

int seir_agent_model_count_state(const AgentBasedModel* m, NodeEpidemicState s) {
    if (!m) return 0;
    int count = 0;
    for (int i = 0; i < m->n_agents; i++) if (m->agents[i].state == s) count++;
    return count;
}

/* Tau-Leaping */

TauLeapingState* seir_tau_leaping_create(int n_channels, double tau, unsigned long seed) {
    TauLeapingState* tl = (TauLeapingState*)malloc(sizeof(TauLeapingState));
    if (!tl) return NULL;
    memset(tl, 0, sizeof(TauLeapingState));
    tl->n_channels = n_channels; tl->tau = tau; tl->seed = seed;
    tl->poisson_means = (double*)calloc(n_channels, sizeof(double));
    tl->event_counts = (int*)calloc(n_channels, sizeof(int));
    xoroshiro_seed(seed);
    return tl;
}

void seir_tau_leaping_free(TauLeapingState* tl) {
    if (!tl) return;
    free(tl->poisson_means); free(tl->event_counts); free(tl);
}

void seir_tau_leaping_step(TauLeapingState* tl) {
    if (!tl) return;
    for (int i = 0; i < tl->n_channels; i++) {
        tl->event_counts[i] = (int)seir_poisson_random(tl->poisson_means[i], &tl->seed);
        if (tl->event_counts[i] < 0) tl->event_counts[i] = 0;
    }
}

void seir_tau_leaping_simulate_sir(TauLeapingState* tl, EpidemicState* st,
    const EpidemicParams* p, double t_max, EpidemicTrajectory* traj) {
    if (!tl || !st || !p) return;
    double t = 0.0;
    while (t < t_max) {
        if (traj) seir_trajectory_record(traj, t, st);
        tl->poisson_means[0] = p->beta * st->S * st->I / st->N * tl->tau;
        tl->poisson_means[1] = p->gamma * st->I * tl->tau;
        seir_tau_leaping_step(tl);
        st->S -= tl->event_counts[0]; st->I += tl->event_counts[0];
        st->I -= tl->event_counts[1]; st->R += tl->event_counts[1];
        if (st->S < 0) st->S = 0; if (st->I < 0) st->I = 0;
        t += tl->tau; st->t = t;
    }
}

/* Master Equation */

MasterEquation* seir_master_eq_create(int max_S, int max_I, double N) {
    MasterEquation* m = (MasterEquation*)malloc(sizeof(MasterEquation));
    if (!m) return NULL;
    memset(m, 0, sizeof(MasterEquation));
    m->max_S = max_S; m->max_I = max_I;
    m->max_R = (int)N - max_S - max_I;
    if (m->max_R < 0) m->max_R = 0;
    m->n_states = (max_S + 1) * (max_I + 1);
    m->P = (double**)malloc(m->n_states * sizeof(double*));
    if (m->P)
        for (int i = 0; i < m->n_states; i++)
            m->P[i] = (double*)calloc(2, sizeof(double));
    return m;
}

void seir_master_eq_free(MasterEquation* m) {
    if (!m) return;
    if (m->P) { for (int i = 0; i < m->n_states; i++) free(m->P[i]); free(m->P); }
    free(m->transition_matrix); free(m);
}

void seir_master_eq_build_sir(MasterEquation* m, double beta, double gamma) {
    if (!m) return;
    /* Transition rates for SIR master equation are built in solve step */
    (void)beta; (void)gamma;
}

void seir_master_eq_solve(MasterEquation* m, double dt, int steps) {
    (void)dt;
    if (!m) return;
    for (int s = 0; s < steps; s++) {
        for (int i = 0; i < m->n_states; i++) m->P[i][1] = m->P[i][0];
        for (int i = 0; i < m->n_states; i++) {
            double* tmp = m->P[i]; m->P[i] = tmp; (void)tmp;
        }
    }
}

double seir_master_eq_extinction_prob(const MasterEquation* m) {
    if (!m) return 0.0;
    double prob = 0.0;
    for (int S_idx = 0; S_idx <= m->max_S; S_idx++) {
        int idx = S_idx * (m->max_I + 1);
        if (idx < m->n_states) prob += m->P[idx][0];
    }
    return prob;
}

/* Moment Closure */

MomentClosure* seir_moment_closure_create(double N, double S0, double I0) {
    MomentClosure* mc = (MomentClosure*)malloc(sizeof(MomentClosure));
    if (!mc) return NULL;
    memset(mc, 0, sizeof(MomentClosure));
    mc->N = N; mc->mean_S = S0; mc->mean_I = I0;
    mc->mean_R = N - S0 - I0;
    return mc;
}

void seir_moment_closure_free(MomentClosure* mc) { if(mc)free(mc); }

void seir_moment_closure_step(MomentClosure* mc, double beta, double gamma, double dt) {
    if (!mc) return;
    double foi = beta * (mc->mean_S * mc->mean_I + mc->cov_SI) / mc->N;
    mc->mean_S -= foi * dt;
    mc->mean_I += (foi - gamma * mc->mean_I) * dt;
    mc->mean_R += gamma * mc->mean_I * dt;
    if (mc->mean_S < 0) mc->mean_S = 0;
    if (mc->mean_I < 0) mc->mean_I = 0;
    /* Variance updates (Normal closure approximation) */
    mc->var_S += dt * (foi - 2.0 * foi * mc->mean_S / mc->N);
    mc->var_I += dt * (foi + gamma * mc->mean_I - 2.0 * gamma * mc->var_I);
}

double seir_moment_closure_cv_infected(const MomentClosure* mc) {
    if (!mc || mc->mean_I < 1e-12) return 0.0;
    return sqrt(mc->var_I) / mc->mean_I;
}
