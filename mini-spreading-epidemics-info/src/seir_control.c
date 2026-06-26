#include "seir_control.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ================================================================
 * Vaccination Campaigns
 * ================================================================ */

VaccinationCampaign* seir_vaccination_create(VaccinationStrategy s, double cov, double eff) {
    VaccinationCampaign* vc = (VaccinationCampaign*)malloc(sizeof(VaccinationCampaign));
    if (!vc) return NULL;
    memset(vc, 0, sizeof(VaccinationCampaign));
    vc->strategy = s; vc->coverage = cov; vc->efficacy = eff;
    vc->cost_per_dose = 10.0; vc->total_cost = 0.0;
    return vc;
}

void seir_vaccination_free(VaccinationCampaign* vc) {
    if (!vc) return;
    free(vc->vaccinated_nodes); free(vc);
}

void seir_vaccination_random(VaccinationCampaign* vc, EpidemicNetwork* net) {
    if (!vc || !net) return;
    int n_target = (int)(vc->coverage * net->n_nodes);
    vc->vaccinated_nodes = (int*)malloc(n_target * sizeof(int));
    vc->n_vaccinated = 0;
    bool* chosen = (bool*)calloc(net->n_nodes, sizeof(bool));
    if (!chosen) return;
    while (vc->n_vaccinated < n_target) {
        int idx = rand() % net->n_nodes;
        if (!chosen[idx]) {
            chosen[idx] = true;
            vc->vaccinated_nodes[vc->n_vaccinated++] = idx;
        }
    }
    free(chosen);
    vc->total_cost = vc->n_vaccinated * vc->cost_per_dose;
}

void seir_vaccination_targeted_degree(VaccinationCampaign* vc, EpidemicNetwork* net) {
    if (!vc || !net) return;
    int n_target = (int)(vc->coverage * net->n_nodes);
    vc->vaccinated_nodes = (int*)malloc(n_target * sizeof(int));
    /* Sort nodes by degree (descending) */
    int* degrees = (int*)malloc(net->n_nodes * sizeof(int));
    int* indices = (int*)malloc(net->n_nodes * sizeof(int));
    if (!degrees || !indices) { free(degrees); free(indices); return; }
    for (int i = 0; i < net->n_nodes; i++) {
        degrees[i] = net->nodes[i].n_contacts; indices[i] = i;
    }
    /* Simple selection sort for top-k */
    for (int i = 0; i < n_target && i < net->n_nodes; i++) {
        int best = i;
        for (int j = i + 1; j < net->n_nodes; j++) {
            if (degrees[indices[j]] > degrees[indices[best]]) best = j;
        }
        int tmp = indices[i]; indices[i] = indices[best]; indices[best] = tmp;
        vc->vaccinated_nodes[i] = indices[i];
    }
    vc->n_vaccinated = n_target;
    vc->total_cost = n_target * vc->cost_per_dose;
    free(degrees); free(indices);
}

void seir_vaccination_acquaintance(VaccinationCampaign* vc, EpidemicNetwork* net) {
    if (!vc || !net) return;
    int n_target = (int)(vc->coverage * net->n_nodes);
    vc->vaccinated_nodes = (int*)malloc(n_target * sizeof(int));
    vc->n_vaccinated = 0;
    bool* chosen = (bool*)calloc(net->n_nodes, sizeof(bool));
    if (!chosen) return;
    while (vc->n_vaccinated < n_target) {
        int r = rand() % net->n_nodes;
        if (net->nodes[r].n_contacts > 0) {
            int friend_idx = net->nodes[r].contacts[rand() % net->nodes[r].n_contacts];
            if (!chosen[friend_idx]) {
                chosen[friend_idx] = true;
                vc->vaccinated_nodes[vc->n_vaccinated++] = friend_idx;
            }
        }
    }
    free(chosen);
    vc->total_cost = vc->n_vaccinated * vc->cost_per_dose;
}

void seir_vaccination_apply(VaccinationCampaign* vc, EpidemicNetwork* net) {
    if (!vc || !net) return;
    for (int i = 0; i < vc->n_vaccinated; i++) {
        int idx = vc->vaccinated_nodes[i];
        if (idx >= 0 && idx < net->n_nodes) {
            if (net->nodes[idx].state == NODE_SUSCEPTIBLE) {
                if ((double)rand() / RAND_MAX < vc->efficacy) {
                    net->nodes[idx].state = NODE_VACCINATED;
                }
            }
        }
    }
}

double seir_vaccination_effective_coverage(const VaccinationCampaign* vc) {
    if (!vc) return 0.0;
    return vc->coverage * vc->efficacy;
}

/* Quarantine Policy */

QuarantinePolicy* seir_quarantine_create(double qr, double comp, double sens) {
    QuarantinePolicy* qp = (QuarantinePolicy*)malloc(sizeof(QuarantinePolicy));
    if (!qp) return NULL;
    memset(qp, 0, sizeof(QuarantinePolicy));
    qp->quarantine_rate = qr; qp->isolation_compliance = comp;
    qp->test_sensitivity = sens; qp->test_specificity = 0.99;
    qp->tracing_delay = 2.0; qp->quarantine_duration = 14;
    return qp;
}

void seir_quarantine_free(QuarantinePolicy* qp) { if(qp)free(qp); }

double seir_quarantine_effective_reduction(const QuarantinePolicy* qp) {
    if (!qp) return 0.0;
    return qp->quarantine_rate * qp->isolation_compliance * qp->test_sensitivity;
}

/* Social Distancing */

SocialDistancing* seir_distancing_create(double reduction) {
    SocialDistancing* sd = (SocialDistancing*)malloc(sizeof(SocialDistancing));
    if (!sd) return NULL;
    memset(sd, 0, sizeof(SocialDistancing));
    sd->contact_reduction = reduction;
    sd->mask_efficacy = 0.5;
    sd->gathering_limit = 10;
    sd->school_closure_effect = 0.3;
    sd->workplace_reduction = 0.5;
    sd->lockdown_threshold = 0.01;
    sd->lockdown_release = 0.001;
    sd->lockdown_active = false;
    return sd;
}

void seir_distancing_free(SocialDistancing* sd) { if(sd)free(sd); }

double seir_distancing_effective_beta(const SocialDistancing* sd, double beta0) {
    if (!sd) return beta0;
    double reduction = sd->contact_reduction;
    if (sd->lockdown_active) {
        reduction += sd->school_closure_effect + sd->workplace_reduction;
        if (reduction > 0.95) reduction = 0.95;
    }
    return beta0 * (1.0 - reduction) * (1.0 - sd->mask_efficacy * 0.3);
}

void seir_distancing_update_lockdown(SocialDistancing* sd, double prevalence) {
    if (!sd) return;
    if (!sd->lockdown_active && prevalence > sd->lockdown_threshold) {
        sd->lockdown_active = true;
    } else if (sd->lockdown_active && prevalence < sd->lockdown_release) {
        sd->lockdown_active = false;
    }
}

/* Optimal Control */

OptimalControl* seir_optimal_control_create(int n, double dt, double cI, double cu) {
    OptimalControl* oc = (OptimalControl*)malloc(sizeof(OptimalControl));
    if (!oc) return NULL;
    memset(oc, 0, sizeof(OptimalControl));
    oc->n_steps = n; oc->dt = dt;
    oc->cost_infection = cI; oc->cost_control = cu;
    oc->state_trajectory = (double*)malloc(3 * n * sizeof(double));
    oc->adjoint_trajectory = (double*)malloc(3 * n * sizeof(double));
    oc->control_trajectory = (double*)malloc(n * sizeof(double));
    if (!oc->state_trajectory || !oc->adjoint_trajectory || !oc->control_trajectory) {
        seir_optimal_control_free(oc); return NULL;
    }
    return oc;
}

void seir_optimal_control_free(OptimalControl* oc) {
    if (!oc) return;
    free(oc->state_trajectory); free(oc->adjoint_trajectory);
    free(oc->control_trajectory); free(oc);
}

void seir_optimal_control_solve_sir(OptimalControl* oc, const EpidemicParams* p, double S0, double I0) {
    if (!oc || !p) return;
    double N = S0 + I0;
    double S = S0, I = I0, R = N - S - I;
    int n = oc->n_steps; double dt = oc->dt;
    
    /* Forward sweep: integrate SIR with initial control guess u=0 */
    for (int i = 0; i < n; i++) {
        oc->state_trajectory[3*i] = S;
        oc->state_trajectory[3*i+1] = I;
        oc->state_trajectory[3*i+2] = R;
        oc->control_trajectory[i] = 0.0;
        /* Optimal control: u* = max(0, min(1, (lambda_S - lambda_I)*S*I/(2*cost_control*N))) */
        double foi = p->beta * S * I / N;
        S += (-foi) * dt; I += (foi - p->gamma * I) * dt;
        R += p->gamma * I * dt;
        if (S < 0) S = 0; if (I < 0) I = 0;
    }
    
    /* Backward sweep: adjoint equations
     * dlambda_S/dt = lambda_S*beta*I/N - lambda_I*beta*I/N
     * dlambda_I/dt = -cost_I + lambda_S*beta*S/N - lambda_I*(beta*S/N - gamma) - lambda_R*gamma */
    double lambda_S = 0.0, lambda_I = -oc->cost_infection, lambda_R = 0.0;
    for (int i = n - 1; i >= 0; i--) {
        oc->adjoint_trajectory[3*i] = lambda_S;
        oc->adjoint_trajectory[3*i+1] = lambda_I;
        oc->adjoint_trajectory[3*i+2] = lambda_R;
        S = oc->state_trajectory[3*i];
        I = oc->state_trajectory[3*i+1];
        double u_opt = (lambda_S - lambda_I) * S * I / (2.0 * oc->cost_control * N);
        if (u_opt < 0) u_opt = 0; if (u_opt > 1) u_opt = 1;
        oc->control_trajectory[i] = u_opt;
        lambda_S += (lambda_S - lambda_I) * p->beta * I / N * dt;
        lambda_I += (-oc->cost_infection + (lambda_S - lambda_I) * p->beta * S / N
                       - lambda_I * (-p->gamma) - lambda_R * p->gamma) * dt;
    }
    oc->converged = true;
}

double seir_optimal_control_total_cost(const OptimalControl* oc) {
    if (!oc) return 0.0;
    double total = 0.0;
    for (int i = 0; i < oc->n_steps; i++) {
        double I = oc->state_trajectory[3*i+1];
        double u = oc->control_trajectory[i];
        total += oc->cost_infection * I + oc->cost_control * u * u;
    }
    return total;
}

/* Resource Allocation */

ResourceAllocation* seir_resource_alloc_create(int n, double total) {
    ResourceAllocation* ra = (ResourceAllocation*)malloc(sizeof(ResourceAllocation));
    if (!ra) return NULL;
    memset(ra, 0, sizeof(ResourceAllocation));
    ra->n_regions = n; ra->total_resources = total;
    ra->population = (int*)calloc(n, sizeof(int));
    ra->cases = (int*)calloc(n, sizeof(int));
    ra->resources_allocated = (int*)calloc(n, sizeof(int));
    ra->priority_weights = (int*)calloc(n, sizeof(int));
    if (!ra->population || !ra->cases || !ra->resources_allocated) {
        seir_resource_alloc_free(ra); return NULL;
    }
    for (int i = 0; i < n; i++) ra->priority_weights[i] = 1;
    return ra;
}

void seir_resource_alloc_free(ResourceAllocation* ra) {
    if (!ra) return;
    free(ra->population); free(ra->cases);
    free(ra->resources_allocated); free(ra->priority_weights); free(ra);
}

void seir_resource_alloc_proportional(ResourceAllocation* ra) {
    if (!ra) return;
    int total_pop = 0;
    for (int i = 0; i < ra->n_regions; i++) total_pop += ra->population[i];
    if (total_pop == 0) return;
    for (int i = 0; i < ra->n_regions; i++) {
        ra->resources_allocated[i] = (int)(ra->total_resources * ra->population[i] / total_pop);
    }
}

/* Contact Tracing */

ContactTracing* seir_contact_tracing_create(int n) {
    ContactTracing* ct = (ContactTracing*)malloc(sizeof(ContactTracing));
    if (!ct) return NULL;
    memset(ct, 0, sizeof(ContactTracing));
    ct->traced_from = (int*)malloc(n * sizeof(int));
    ct->trace_depth = (int*)malloc(n * sizeof(int));
    ct->cluster_id = (int*)malloc(n * sizeof(int));
    ct->cluster_sizes = (double*)malloc(n * sizeof(double));
    if (!ct->traced_from || !ct->trace_depth || !ct->cluster_id || !ct->cluster_sizes) {
        seir_contact_tracing_free(ct); return NULL;
    }
    for (int i = 0; i < n; i++) {
        ct->traced_from[i] = -1; ct->trace_depth[i] = -1; ct->cluster_id[i] = -1;
    }
    return ct;
}

void seir_contact_tracing_free(ContactTracing* ct) {
    if (!ct) return;
    free(ct->traced_from); free(ct->trace_depth);
    free(ct->cluster_id); free(ct->cluster_sizes); free(ct);
}

void seir_contact_tracing_add_link(ContactTracing* ct, int infected, int infector) {
    if (!ct || infected < 0 || infector < 0) return;
    ct->traced_from[infected] = infector;
    ct->trace_depth[infected] = (infector >= 0 && ct->trace_depth[infector] >= 0)
        ? ct->trace_depth[infector] + 1 : 0;
}

void seir_contact_tracing_build_clusters(ContactTracing* ct) {
    if (!ct) return;
    /* Union-find to identify transmission clusters */
    int* parent = (int*)malloc(ct->n_clusters * sizeof(int));
    (void)parent;
    /* Simple BFS from each unvisited node */
    int cluster_id = 0;
    int n = 0;
    /* Count nodes from traced_from array length */
    for (int i = 0; ct->traced_from && i < 1000; i++) {
        if (ct->traced_from[i] >= 0 && ct->cluster_id[i] < 0) {
            ct->cluster_id[i] = cluster_id;
            ct->cluster_sizes[cluster_id] = 1.0;
            int current = i;
            /* Trace backward to source */
            while (ct->traced_from[current] >= 0) {
                current = ct->traced_from[current];
                if (ct->cluster_id[current] < 0) {
                    ct->cluster_id[current] = cluster_id;
                    ct->cluster_sizes[cluster_id] += 1.0;
                }
                if (current == ct->traced_from[current]) break; /* self-loop guard */
            }
            cluster_id++;
        }
        n++;
        if (n > 10000) break;
    }
    ct->n_clusters = cluster_id;
}

/* Combined Intervention Simulation */

void seir_intervention_simulate(const EpidemicParams* base_p, const VaccinationCampaign* vc,
    const QuarantinePolicy* qp, const SocialDistancing* sd, EpidemicState* st,
    double tmax, double dt, EpidemicTrajectory* traj) {
    (void)vc;
    if (!base_p || !st) return;
    EpidemicParams effective_p = *base_p;
    
    /* Apply social distancing to transmission rate */
    if (sd) effective_p.beta = seir_distancing_effective_beta(sd, base_p->beta);
    
    /* Apply quarantine effect */
    if (qp) {
        double q_reduction = seir_quarantine_effective_reduction(qp);
        effective_p.beta *= (1.0 - q_reduction);
    }
    
    /* Run simulation */
    double t = st->t;
    int steps = (int)((tmax - t) / dt);
    if (steps <= 0) return;
    
    for (int s = 0; s < steps; s++) {
        if (traj) seir_trajectory_record(traj, t, st);
        
        /* Update lockdown status based on prevalence */
        if (sd) {
            double prevalence = st->I / st->N;
            seir_distancing_update_lockdown((SocialDistancing*)sd, prevalence);
            effective_p.beta = seir_distancing_effective_beta(sd, base_p->beta);
        }
        
        /* Simple Euler step for SIR */
        double foi = effective_p.beta * st->I / st->N;
        double dS = -foi * st->S;
        double dI = foi * st->S - effective_p.gamma * st->I;
        double dR = effective_p.gamma * st->I;
        
        st->S += dS * dt; st->I += dI * dt; st->R += dR * dt;
        if (st->S < 0) st->S = 0; if (st->I < 0) st->I = 0;
        t += dt; st->t = t;
    }
    if (traj) seir_trajectory_record(traj, t, st);
}
