#include "seir_core.h"
#include "seir_network_models.h"
#include "seir_stochastic.h"
#include "seir_information.h"
#include "seir_control.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int passed = 0, failed = 0;
#define T(n) do{printf("  TEST: %s ... ",n);}while(0)
#define P() do{printf("PASS\n");passed++;}while(0)
#define F(m) do{printf("FAIL: %s\n",m);failed++;}while(0)
#define C(c,m) do{if(c)P();else F(m);}while(0)
#define EQ(a,b,t,m) C(fabs((a)-(b))<(t),m)

int main(void) {
    printf("=== mini-spreading-epidemics-info Test Suite ===\n\n");

    printf("L1: Core Definitions\n");
    T("Compartment values"); C(COMPARTMENT_SUSCEPTIBLE==0,"S!=0");
    T("Model enum"); C(MODEL_SIR==0&&MODEL_SEIR==3,"model enum");
    T("Spread enum"); C(SPREAD_INFORMATION==6,"spread enum");

    printf("\nL2: Parameter Sets\n");
    T("Default params"); EpidemicParams pd=seir_params_default(); C(pd.beta>0,"beta");
    T("COVID params"); EpidemicParams pc=seir_params_covid_like(); C(pc.sigma>0.1,"sigma");
    T("Flu params"); EpidemicParams pf=seir_params_influenza_like(); C(pf.omega>0,"waning");
    T("Measles params"); EpidemicParams pm=seir_params_measles_like(); C(pm.beta>1,"R0");
    T("Ebola params"); EpidemicParams pe=seir_params_ebola_like(); C(pe.alpha>0,"mortality");

    printf("\nL2: State Management\n");
    T("State create"); EpidemicState st=seir_state_create(1000,-1,-1,1,-1,-1); C(st.N>0&&st.I>0,"init");
    T("State pct"); EpidemicState sp=seir_state_create_pct(1000,95,0,5,0,0); EQ(sp.S,950,1,"pct");
    T("Compartment names"); C(seir_compartment_name(COMPARTMENT_SUSCEPTIBLE)[0]=='S',"name");
    T("Model names"); C(seir_model_name(MODEL_SEIR)[0]=='S',"model name");

    printf("\nL4: Reproduction Number\n");
    T("R0 compute"); ReproductionNumber r0=seir_compute_r0(&pd); C(r0.r0_value>0,"R0 pos");
    T("Herd immunity R0=3"); EQ(seir_herd_immunity_threshold(3.0),2.0/3.0,1e-9,"herd");
    T("Herd immunity R0<1"); EQ(seir_herd_immunity_threshold(0.5),0.0,1e-9,"herd<1");
    T("Effective R"); double re=seir_effective_r(&r0,0.5,0); C(re>0&&re<r0.r0_value,"reff");

    printf("\nL4: Epidemic Threshold\n");
    T("ER threshold"); EpidemicThreshold th=seir_threshold_erdos_renyi(&pd,5.0); C(th.avg_degree>0,"ER");
    T("SF threshold"); EpidemicThreshold ts=seir_threshold_scale_free(&pd,2.5,2.0,100.0); C(ts.second_moment>0,"SF");

    printf("\nL4: Final Epidemic Size\n");
    T("Final size Newton"); FinalEpidemicSize fs=seir_final_size_sir(2.5,1e-10,200); C(fs.converged&&fs.r_infinity>0,"fs");
    T("SEIR final size"); FinalEpidemicSize fse=seir_final_size_seir(&pc,1e-10); C(fse.converged,"SEIRfs");
    T("Implicit final size"); double ri=seir_final_size_implicit(2.0,0.5,1e-10); C(ri>0&&ri<1,"implicit");

    printf("\nL5: ODE Solvers & Trajectory\n");
    T("SIR RK4"); EpidemicState ss=seir_state_create(1000,990,0,10,0,0);
    EpidemicTrajectory* tr=seir_trajectory_create(1000);
    seir_ode_rk4_sir(&ss,&pf,0.1,500,tr); C(tr->n_points>0,"traj");
    T("Peak infected"); double pk=seir_trajectory_peak_infected(tr); C(pk>10,"peak");
    T("Peak time"); C(seir_trajectory_peak_time(tr)>0,"pktime");
    T("Attack rate"); double ar=seir_trajectory_attack_rate(tr); C(ar>0&&ar<1,"attack");

    printf("\nL5: Force of Infection\n");
    T("Mass action"); EQ(seir_force_of_infection(0.3,50,1000),15.0,1e-9,"foi");
    T("Freq dependent"); EQ(seir_force_of_infection_freq(0.3,50,1000),0.015,1e-9,"foif");
    T("Generation time"); C(seir_generation_time(&pc)>0,"Tg");

    printf("\nL5: Branching Process\n");
    T("BP R0=3"); BranchingProcess bp=seir_branching_process(3.0,1.0); C(bp.extinction_probability<1,"bp");
    free(bp.offspring_distribution);
    T("Extinction prob"); double q=seir_extinction_prob(2.0,1.0,1); C(q>0&&q<1,"q");

    printf("\nL6: Network Models\n");
    T("DBMF"); double dd[6]={0,0.3,0.3,0.2,0.15,0.05}; DBMFModel* dm=seir_dbmf_create(dd,5,0.3,0.2); C(dm!=NULL,"dbmf"); seir_dbmf_free(dm);
    T("HMF"); double** a=(double**)malloc(3*sizeof(double*)); for(int i=0;i<3;i++)a[i]=(double*)calloc(3,sizeof(double)); a[0][1]=a[1][0]=a[1][2]=a[2][1]=1.0;
    HMFModel* hm=seir_hmf_create(3,a,0.3,0.2); C(hm!=NULL,"hmf"); seir_hmf_free(hm); for(int i=0;i<3;i++)free(a[i]);free(a);
    T("Percolation"); PercolationEpidemic* pe2=seir_percolation_create(0.5,dd,5); C(pe2!=NULL,"perc"); seir_percolation_free(pe2);

    printf("\nL7: Stochastic\n");
    T("Gillespie"); GillespieState* gs=seir_gillespie_create(2,42); EpidemicState sg=seir_state_create(100,95,0,5,0,0);
    EpidemicTrajectory* tg=seir_trajectory_create(1000); seir_gillespie_simulate_sir(gs,&sg,&pd,10.0,tg);
    C(seir_trajectory_peak_infected(tg)>=0,"gillespie"); seir_trajectory_free(tg); seir_gillespie_free(gs);
    T("Agent based"); AgentBasedModel* ab=seir_agent_model_create(100,12345); seir_agent_model_init_sir(ab,5);
    seir_agent_model_simulate(ab,5.0,0.1,NULL); C(seir_agent_model_count_state(ab,NODE_INFECTED)>=0,"abm"); seir_agent_model_free(ab);

    printf("\nL8: Information\n");
    T("IC model"); double** ip=(double**)malloc(3*sizeof(double*)); for(int i=0;i<3;i++)ip[i]=(double*)calloc(3,sizeof(double)); ip[0][1]=ip[1][2]=0.5;
    IndependentCascade* ic=seir_ic_create(3,ip); int sd2[1]={0}; seir_ic_set_seeds(ic,sd2,1); C(seir_ic_simulate(ic)>=1,"ic"); seir_ic_free(ic);
    for(int i=0;i<3;i++)free(ip[i]);free(ip);
    T("LT model"); LinearThreshold* lt=seir_lt_create(3); double** w2=(double**)malloc(3*sizeof(double*));
    for(int i=0;i<3;i++)w2[i]=(double*)calloc(3,sizeof(double)); w2[0][1]=w2[1][2]=1.0; seir_lt_set_weights(lt,w2);
    double th2[3]={0.3,0.3,0.3}; seir_lt_set_thresholds(lt,th2); int ls[1]={0}; seir_lt_set_seeds(lt,ls,1); C(seir_lt_simulate(lt)>=1,"lt");
    seir_lt_free(lt); for(int i=0;i<3;i++)free(w2[i]);free(w2);

    printf("\nL8: Control\n");
    T("Vaccination"); VaccinationCampaign* vc=seir_vaccination_create(VACC_RANDOM,0.7,0.95); EQ(seir_vaccination_effective_coverage(vc),0.665,1e-9,"vacc"); seir_vaccination_free(vc);
    T("Optimal control"); OptimalControl* oc=seir_optimal_control_create(100,0.1,1.0,0.1); EpidemicParams po=seir_params_default();
    seir_optimal_control_solve_sir(oc,&po,990.0,10.0); C(seir_optimal_control_total_cost(oc)>=0,"oc"); seir_optimal_control_free(oc);

    printf("\n========================================\n");
    printf("Results: %d passed, %d failed\n", passed, failed);
    printf("========================================\n");
    seir_trajectory_free(tr);
    return failed > 0 ? 1 : 0;
}
