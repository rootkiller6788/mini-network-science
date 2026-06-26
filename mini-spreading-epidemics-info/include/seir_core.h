#ifndef SEIR_CORE_H
#define SEIR_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

typedef enum { COMPARTMENT_SUSCEPTIBLE=0, COMPARTMENT_EXPOSED=1, COMPARTMENT_INFECTED=2, COMPARTMENT_RECOVERED=3, COMPARTMENT_VACCINATED=4, COMPARTMENT_QUARANTINED=5, COMPARTMENT_HOSPITALIZED=6, COMPARTMENT_DEAD=7 } Compartment;
typedef enum { MODEL_SIR=0, MODEL_SIS=1, MODEL_SIRS=2, MODEL_SEIR=3, MODEL_SEIRS=4, MODEL_SIVR=5, MODEL_MSEIR=6 } EpidemicModel;
typedef enum { SPREAD_CONTACT=0, SPREAD_AIRBORNE=1, SPREAD_VECTOR=2, SPREAD_FOMITE=3, SPREAD_VERTICAL=4, SPREAD_WATERBORNE=5, SPREAD_INFORMATION=6 } SpreadingMode;
typedef enum { NODE_SUSCEPTIBLE=0, NODE_EXPOSED=1, NODE_INFECTED=2, NODE_RECOVERED=3, NODE_VACCINATED=4, NODE_QUARANTINED=5, NODE_DEAD=6, NODE_AWARE=7, NODE_ALARMED=8 } NodeEpidemicState;

typedef struct { double beta,sigma,gamma,alpha,omega,nu,mu_birth,mu_death,rho,eta,kappa,xi,epsilon,delta; } EpidemicParams;
typedef struct { double r0_value,r_effective,herd_immunity_threshold,vaccination_coverage_needed,contact_rate,duration_infectious,generation_time; } ReproductionNumber;
typedef struct { double S,E,I,R,V,Q,H,D,N,t; } EpidemicState;
typedef struct { double time; int from_node,to_node,event_type; double value; } EpidemicEvent;
typedef struct { double* time_points,*S_traj,*E_traj,*I_traj,*R_traj,*V_traj,*Q_traj,*H_traj,*D_traj; int n_points,capacity; } EpidemicTrajectory;
typedef struct { int id; NodeEpidemicState state; double time_of_infection,time_of_exposure,time_of_recovery,infectiousness,susceptibility,viral_load; int infector_id,infection_generation,*contacts,n_contacts; double awareness_level,vaccination_willingness; } EpidemicNode;
typedef struct { EpidemicNode* nodes; int n_nodes,node_capacity; double** adjacency,**distance_matrix; bool weighted,directed; EpidemicModel model_type; SpreadingMode spreading_mode; } EpidemicNetwork;
typedef struct { EpidemicModel model; EpidemicParams params; EpidemicState state; EpidemicTrajectory* trajectory; void* model_data; } CompartmentalModel;
typedef struct { double lambda_c,lambda,endemic_prevalence,attack_rate,*degree_distribution,avg_degree,second_moment; int max_degree; bool above_threshold; } EpidemicThreshold;
typedef struct { double r_infinity,transcendental_residual; int iterations; bool converged; } FinalEpidemicSize;
typedef struct { double extinction_probability,outbreak_size_mean,outbreak_size_variance,critical_threshold,*offspring_distribution,pgf_at_one; int max_offspring; } BranchingProcess;

/* API */
EpidemicParams seir_params_default(void);
EpidemicParams seir_params_covid_like(void);
EpidemicParams seir_params_influenza_like(void);
EpidemicParams seir_params_measles_like(void);
EpidemicParams seir_params_ebola_like(void);
EpidemicState seir_state_create(double N,double S0,double E0,double I0,double R0,double V0);
EpidemicState seir_state_create_pct(double N,double sp,double ep,double ip,double rp,double vp);
void seir_state_free(EpidemicState* st);
void seir_state_normalize(EpidemicState* st);
void seir_state_print(const EpidemicState* st);
const char* seir_compartment_name(Compartment c);
const char* seir_model_name(EpidemicModel m);
ReproductionNumber seir_compute_r0(const EpidemicParams* p);
ReproductionNumber seir_compute_r0_network(const EpidemicParams* p,const double* dd,int mk);
double seir_effective_r(const ReproductionNumber* r0,double fs,double ie);
double seir_herd_immunity_threshold(double r0);
EpidemicThreshold seir_threshold_network(const EpidemicParams* p,const double* dd,int mk);
EpidemicThreshold seir_threshold_scale_free(const EpidemicParams* p,double ge,double kmi,double kma);
EpidemicThreshold seir_threshold_erdos_renyi(const EpidemicParams* p,double ak);
double seir_threshold_configuration_model(const EpidemicParams* p,double ak,double ak2);
FinalEpidemicSize seir_final_size_sir(double r0,double tol,int mi);
FinalEpidemicSize seir_final_size_seir(const EpidemicParams* p,double tol);
double seir_final_size_implicit(double r0,double g,double tol);
EpidemicTrajectory* seir_trajectory_create(int cap);
void seir_trajectory_free(EpidemicTrajectory* traj);
void seir_trajectory_record(EpidemicTrajectory* traj,double t,const EpidemicState* st);
void seir_trajectory_print(const EpidemicTrajectory* traj,int mr);
double seir_trajectory_peak_infected(const EpidemicTrajectory* traj);
double seir_trajectory_peak_time(const EpidemicTrajectory* traj);
double seir_trajectory_final_size(const EpidemicTrajectory* traj);
double seir_trajectory_epidemic_duration(const EpidemicTrajectory* traj,double th);
double seir_trajectory_attack_rate(const EpidemicTrajectory* traj);
int seir_trajectory_days_above_threshold(const EpidemicTrajectory* traj,double ith);
void seir_ode_rk4_sir(EpidemicState* st,const EpidemicParams* p,double dt,int ns,EpidemicTrajectory* traj);
void seir_ode_rk4_sis(EpidemicState* st,const EpidemicParams* p,double dt,int ns,EpidemicTrajectory* traj);
void seir_ode_rk4_seir(EpidemicState* st,const EpidemicParams* p,double dt,int ns,EpidemicTrajectory* traj);
void seir_ode_rk4_sirs(EpidemicState* st,const EpidemicParams* p,double dt,int ns,EpidemicTrajectory* traj);
void seir_ode_rk4_seirs(EpidemicState* st,const EpidemicParams* p,double dt,int ns,EpidemicTrajectory* traj);
void seir_ode_rk4_sivr(EpidemicState* st,const EpidemicParams* p,double dt,int ns,EpidemicTrajectory* traj);
void seir_ode_rk4_generic(EpidemicState* st,const EpidemicParams* p,EpidemicModel m,double dt,int ns,EpidemicTrajectory* traj);
void seir_rhs_sir(const double* y,double t,const EpidemicParams* p,double* dydt);
void seir_rhs_seir(const double* y,double t,const EpidemicParams* p,double* dydt);
void seir_rhs_sis(const double* y,double t,const EpidemicParams* p,double* dydt);
void seir_rhs_sirs(const double* y,double t,const EpidemicParams* p,double* dydt);
void seir_rhs_seirs(const double* y,double t,const EpidemicParams* p,double* dydt);
double seir_force_of_infection(double beta,double I,double N);
double seir_force_of_infection_freq(double beta,double I,double N);
double seir_force_of_infection_network(double beta,const double* states,const double* const* adj,int n,int ni);
double seir_generation_time(const EpidemicParams* p);
double seir_serial_interval(const EpidemicParams* p);
double seir_likelihood_infection(double beta,double I,double S,double dt);
double seir_growth_rate_early(const EpidemicParams* p);
BranchingProcess seir_branching_process(double r0,double dk);
double seir_extinction_prob(double r0,double dk,int ic);
double seir_outbreak_size_cdf(double r0,double k,int size);
double seir_supercritical_outbreak_prob(double r0,double dk);
#endif
