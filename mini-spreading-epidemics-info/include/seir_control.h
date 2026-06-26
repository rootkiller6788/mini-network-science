#ifndef SEIR_CONTROL_H
#define SEIR_CONTROL_H
#include <stdbool.h>
#include "seir_core.h"

/* Epidemic Control & Intervention Strategies
 * References: Anderson & May (1991), Cohen et al. (2003),
 *   Pastor-Satorras & Vespignani (2002), Nowzari et al. (2016) */

typedef enum { VACC_RANDOM=0, VACC_TARGETED_DEGREE=1, VACC_ACQUAINTANCE=2, VACC_RING=3, VACC_PAGERANK=4, VACC_BETWEENNESS=5, VACC_OPTIMAL=6 } VaccinationStrategy;

typedef struct {
    VaccinationStrategy strategy;
    double coverage, efficacy, rollout_time, cost_per_dose, total_cost;
    int n_vaccinated, *vaccinated_nodes;
} VaccinationCampaign;

typedef struct {
    double quarantine_rate, isolation_compliance;
    double test_sensitivity, test_specificity, tracing_delay;
    int quarantine_duration;
} QuarantinePolicy;

typedef struct {
    double contact_reduction, mask_efficacy, gathering_limit;
    double school_closure_effect, workplace_reduction;
    double lockdown_threshold, lockdown_release;
    bool lockdown_active;
} SocialDistancing;

typedef struct {
    double *state_trajectory, *adjoint_trajectory, *control_trajectory;
    double cost_infection, cost_control, dt;
    int n_steps; bool converged;
} OptimalControl;

typedef struct {
    int n_regions, *population, *cases, *resources_allocated, *priority_weights;
    double total_resources, equity_factor;
} ResourceAllocation;

typedef struct {
    int *traced_from, *trace_depth, *cluster_id, n_clusters;
    double *cluster_sizes, forward_trace_ratio;
} ContactTracing;

/* API */
VaccinationCampaign* seir_vaccination_create(VaccinationStrategy s, double cov, double eff);
void seir_vaccination_free(VaccinationCampaign* vc);
void seir_vaccination_random(VaccinationCampaign* vc, EpidemicNetwork* net);
void seir_vaccination_targeted_degree(VaccinationCampaign* vc, EpidemicNetwork* net);
void seir_vaccination_acquaintance(VaccinationCampaign* vc, EpidemicNetwork* net);
void seir_vaccination_apply(VaccinationCampaign* vc, EpidemicNetwork* net);
double seir_vaccination_effective_coverage(const VaccinationCampaign* vc);
QuarantinePolicy* seir_quarantine_create(double qr, double comp, double sens);
void seir_quarantine_free(QuarantinePolicy* qp);
double seir_quarantine_effective_reduction(const QuarantinePolicy* qp);
SocialDistancing* seir_distancing_create(double reduction);
void seir_distancing_free(SocialDistancing* sd);
double seir_distancing_effective_beta(const SocialDistancing* sd, double beta0);
void seir_distancing_update_lockdown(SocialDistancing* sd, double prev);
OptimalControl* seir_optimal_control_create(int n, double dt, double cI, double cu);
void seir_optimal_control_free(OptimalControl* oc);
void seir_optimal_control_solve_sir(OptimalControl* oc, const EpidemicParams* p, double S0, double I0);
double seir_optimal_control_total_cost(const OptimalControl* oc);
ResourceAllocation* seir_resource_alloc_create(int n, double total);
void seir_resource_alloc_free(ResourceAllocation* ra);
void seir_resource_alloc_proportional(ResourceAllocation* ra);
ContactTracing* seir_contact_tracing_create(int n);
void seir_contact_tracing_free(ContactTracing* ct);
void seir_contact_tracing_add_link(ContactTracing* ct, int inf, int infector);
void seir_contact_tracing_build_clusters(ContactTracing* ct);
void seir_intervention_simulate(const EpidemicParams* p, const VaccinationCampaign* vc,
    const QuarantinePolicy* qp, const SocialDistancing* sd, EpidemicState* st,
    double tmax, double dt, EpidemicTrajectory* traj);
#endif
