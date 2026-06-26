#ifndef SEIR_STOCHASTIC_H
#define SEIR_STOCHASTIC_H

#include <stdbool.h>
#include "seir_core.h"

/* Stochastic Epidemic Simulation Methods
 * References:
 *   Gillespie (1977) - Exact stochastic simulation of coupled chemical reactions
 *   Bartlett (1949) - Some evolutionary stochastic processes
 *   Bailey (1975) - The Mathematical Theory of Infectious Diseases
 *   Keeling & Ross (2008) - On methods for studying stochastic disease dynamics
 */

/* Gillespie algorithm - exact stochastic simulation
 * Treats epidemic transitions as Poisson processes.
 * At each step, computes propensities for all possible events,
 * draws time to next event from exponential distribution,
 * and selects event type proportional to propensity. */
typedef struct {
    double* propensities;    /* Rate for each possible event */
    int* event_types;        /* Type code for each event */
    int n_events;            /* Number of possible event types */
    double total_propensity; /* Sum of all propensities */
    double next_time;        /* Time of next event */
    int next_event;          /* Index of selected event */
    unsigned long seed;      /* Random number seed */
} GillespieState;

/* Agent-based stochastic model
 * Each individual is simulated explicitly with probabilistic transitions.
 * Captures stochastic effects, finite population size, and
 * individual heterogeneity. */
typedef struct {
    EpidemicNode* agents;
    int n_agents;
    double time;
    EpidemicParams params;
    EpidemicModel model;
    unsigned long seed;
    EpidemicEvent* event_log;
    int n_events_logged;
    int event_log_capacity;
} AgentBasedModel;

/* Tau-leaping method
 * Approximate stochastic simulation that leaps over multiple events
 * in a time step tau. Faster than Gillespie for large populations.
 * Uses Poisson random numbers for each event channel. */
typedef struct {
    double tau;                 /* Leap step size */
    double* poisson_means;      /* Expected counts per channel */
    int* event_counts;          /* Realized counts this step */
    int n_channels;             /* Number of event channels */
    double leap_time;
    unsigned long seed;
} TauLeapingState;

/* Master equation for epidemic process
 * dP(x,t)/dt = sum[ W(x|x')P(x',t) - W(x'|x)P(x,t) ]
 * where W are transition rates between states.
 * Solved for small populations via numerical integration. */
typedef struct {
    double** P;                /* Probability distribution over states */
    int n_states;              /* Number of possible states */
    double* state_labels;      /* Mapping from state index to (S,I,R) */
    double** transition_matrix; /* W(x'|x) rates */
    int max_S, max_I, max_R;   /* State space bounds */
} MasterEquation;

/* Moment closure methods
 * Approximates stochastic dynamics by tracking first and second moments.
 * Closes the hierarchy by assuming a specific distribution
 * (e.g., normal, lognormal, beta-binomial). */
typedef struct {
    double mean_S, mean_I, mean_R;     /* First moments */
    double var_S, var_I, var_R;        /* Variances */
    double cov_SI, cov_SR, cov_IR;     /* Covariances */
    double N;                          /* Population size */
    double closure_type;               /* 0=normal, 1=lognormal, 2=beta */
} MomentClosure;

/* API */
GillespieState* seir_gillespie_create(int n_events, unsigned long seed);
void seir_gillespie_free(GillespieState* gs);
void seir_gillespie_set_propensity(GillespieState* gs, int idx, double rate);
double seir_gillespie_total_propensity(GillespieState* gs);
void seir_gillespie_step(GillespieState* gs);
int seir_gillespie_select_event(GillespieState* gs, double r);
void seir_gillespie_simulate_sir(GillespieState* gs, EpidemicState* st,
    const EpidemicParams* p, double t_max, EpidemicTrajectory* traj);

AgentBasedModel* seir_agent_model_create(int n_agents, unsigned long seed);
void seir_agent_model_free(AgentBasedModel* m);
void seir_agent_model_init_sir(AgentBasedModel* m, int initial_infected);
void seir_agent_model_step(AgentBasedModel* m, double dt);
void seir_agent_model_simulate(AgentBasedModel* m, double t_max, double dt,
    EpidemicTrajectory* traj);
void seir_agent_model_log_event(AgentBasedModel* m, double t, int from, int to, int type);
int seir_agent_model_count_state(const AgentBasedModel* m, NodeEpidemicState s);

TauLeapingState* seir_tau_leaping_create(int n_channels, double tau, unsigned long seed);
void seir_tau_leaping_free(TauLeapingState* tl);
void seir_tau_leaping_step(TauLeapingState* tl);
void seir_tau_leaping_simulate_sir(TauLeapingState* tl, EpidemicState* st,
    const EpidemicParams* p, double t_max, EpidemicTrajectory* traj);

MasterEquation* seir_master_eq_create(int max_S, int max_I, double N);
void seir_master_eq_free(MasterEquation* m);
void seir_master_eq_build_sir(MasterEquation* m, double beta, double gamma);
void seir_master_eq_solve(MasterEquation* m, double dt, int steps);
double seir_master_eq_extinction_prob(const MasterEquation* m);

MomentClosure* seir_moment_closure_create(double N, double S0, double I0);
void seir_moment_closure_free(MomentClosure* m);
void seir_moment_closure_step(MomentClosure* m, double beta, double gamma, double dt);
double seir_moment_closure_cv_infected(const MomentClosure* m);

double seir_poisson_random(double lambda, unsigned long* seed);
double seir_exponential_random(double rate, unsigned long* seed);
int seir_bernoulli_random(double p, unsigned long* seed);
unsigned long long seir_xoroshiro_next(unsigned long long* state);

#endif /* SEIR_STOCHASTIC_H */
