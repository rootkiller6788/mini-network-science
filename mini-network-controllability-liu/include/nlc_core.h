#ifndef NLC_CORE_H
#define NLC_CORE_H
#include <stdbool.h>
#include <stddef.h>

/* ==============================================================
 * Network Controllability -- Core Data Structures
 * Based on: Liu, Slotine, Barabasi (Nature, 2011)
 *           Lin, C.T. (IEEE TAC, 1974)
 * Companion source: nlc_core.c
 * ============================================================== */

#define NLC_EPSILON      1e-12
#define NLC_MAX_NODES    4096
#define NLC_PI           3.14159265358979323846

/* Adjacency list node for sparse graph representation */
typedef struct NLCAdjNode {
    int              target;
    double           weight;
    struct NLCAdjNode* next;
} NLCAdjNode;

/* Directed graph G = (V, E), |V| = n, E subset V x V */
typedef struct {
    int         n, m;
    NLCAdjNode** out_edges;
    NLCAdjNode** in_edges;
    int*        out_degree;
    int*        in_degree;
    double*     node_weight;
    char**      node_labels;
} NLCDigraph;

/* Dense n x n adjacency matrix, row-major */
typedef struct {
    double* data;
    int     n, capacity;
} NLCAdjMatrix;

/* Bipartite graph G_bip = (V+ U V-, E_bip) */
typedef struct {
    int    n_left, n_right, m_edges;
    int**  adj;
    int*   adj_len;
    int*   adj_cap;
    bool*  left_deleted;
    bool*  right_deleted;
} NLCBipartite;

/* Matching M subset E_bip */
typedef struct {
    int* match_left;
    int* match_right;
    int  n_left, n_right, size;
} NLCMatching;

/* LTI system: x_dot = A x + B u */
typedef struct {
    NLCAdjMatrix* A;
    NLCAdjMatrix* B;
    int n, m;
} NLCLTISystem;

/* Driver node set: N_D = max{1, N - |M*|} */
typedef struct {
    int* driver_nodes;
    int  n_drivers, n_total, matching_size;
    int* matched_nodes;
    int* unmatched_nodes;
    int  n_unmatched;
} NLCDriverSet;

/* Control centrality of node i */
typedef struct {
    int    node_id;
    double control_centrality;
    int    controllable_dim;
    double average_energy;
} NLCControlCentrality;

/* Full controllability analysis result */
typedef struct {
    bool   is_structurally_controllable;
    bool   is_state_controllable;
    int    n_driver_nodes;
    int    controllability_rank;
    int    max_matching_size;
    double controllability_index;
    int*   driver_candidates;
    bool   has_dilation;
    bool   has_inaccessible;
    int    n_strongly_connected;
    int*   scc_sizes;
    int    n_scc;
    double condition_number;
} NLCControllabilityResult;

/* Control energy metrics */
typedef struct {
    double total_energy;
    double gramian_condition;
    double gramian_trace;
    double gramian_det;
    double min_eigenvalue;
    double max_eigenvalue;
} NLCControlEnergy;

/* ---- Graph API ---- */
NLCDigraph*  nlc_digraph_create(int n);
void         nlc_digraph_free(NLCDigraph* g);
int          nlc_digraph_add_edge(NLCDigraph* g, int from, int to, double weight);
int          nlc_digraph_remove_edge(NLCDigraph* g, int from, int to);
bool         nlc_digraph_has_edge(const NLCDigraph* g, int from, int to);
int          nlc_digraph_add_node(NLCDigraph* g);
void         nlc_digraph_set_label(NLCDigraph* g, int node, const char* label);
void         nlc_digraph_print(const NLCDigraph* g);
int          nlc_digraph_edge_count(const NLCDigraph* g);
NLCDigraph*  nlc_digraph_clone(const NLCDigraph* g);
NLCDigraph*  nlc_digraph_transpose(const NLCDigraph* g);
void         nlc_digraph_degree_sequence(const NLCDigraph* g, int* out_seq, int* in_seq);
double       nlc_digraph_average_degree(const NLCDigraph* g);
int          nlc_digraph_max_out_degree(const NLCDigraph* g);
int          nlc_digraph_max_in_degree(const NLCDigraph* g);
bool         nlc_digraph_is_strongly_connected(const NLCDigraph* g);
NLCDigraph*  nlc_digraph_erdos_renyi(int n, double p);
NLCDigraph*  nlc_digraph_scale_free(int n, int m0, int m);
void         nlc_digraph_bfs(const NLCDigraph* g, int start, int* visited, int* order);
void         nlc_digraph_dfs(const NLCDigraph* g, int start, int* visited, int* order);
int          nlc_digraph_connected_components(const NLCDigraph* g, int* comp_id);
int*         nlc_digraph_in_degree_sequence(const NLCDigraph* g);
int*         nlc_digraph_out_degree_sequence(const NLCDigraph* g);

/* ---- Adjacency Matrix API ---- */
NLCAdjMatrix* nlc_adjmat_create(int n);
void          nlc_adjmat_free(NLCAdjMatrix* m);
NLCAdjMatrix* nlc_adjmat_from_digraph(const NLCDigraph* g);
void          nlc_adjmat_set(NLCAdjMatrix* m, int i, int j, double val);
double        nlc_adjmat_get(const NLCAdjMatrix* m, int i, int j);
void          nlc_adjmat_identity(NLCAdjMatrix* m);
void          nlc_adjmat_zero(NLCAdjMatrix* m);
void          nlc_adjmat_print(const NLCAdjMatrix* m, const char* name);
NLCAdjMatrix* nlc_adjmat_add(const NLCAdjMatrix* a, const NLCAdjMatrix* b);
NLCAdjMatrix* nlc_adjmat_sub(const NLCAdjMatrix* a, const NLCAdjMatrix* b);
NLCAdjMatrix* nlc_adjmat_mul(const NLCAdjMatrix* a, const NLCAdjMatrix* b);
NLCAdjMatrix* nlc_adjmat_scalar_mul(const NLCAdjMatrix* a, double s);
NLCAdjMatrix* nlc_adjmat_transpose(const NLCAdjMatrix* a);
NLCAdjMatrix* nlc_adjmat_hcat(const NLCAdjMatrix* a, const NLCAdjMatrix* b);
NLCAdjMatrix* nlc_adjmat_vcat(const NLCAdjMatrix* a, const NLCAdjMatrix* b);
double        nlc_adjmat_trace(const NLCAdjMatrix* a);
double        nlc_adjmat_determinant(const NLCAdjMatrix* a);
NLCAdjMatrix* nlc_adjmat_inverse(const NLCAdjMatrix* a);
NLCAdjMatrix* nlc_adjmat_power(const NLCAdjMatrix* a, int k);
int           nlc_adjmat_rank(const NLCAdjMatrix* a);
double        nlc_adjmat_norm_frobenius(const NLCAdjMatrix* a);
double        nlc_adjmat_spectral_radius(const NLCAdjMatrix* a);
void          nlc_adjmat_eigenvalues(const NLCAdjMatrix* a, double* real, double* imag);
int           nlc_adjmat_nullity(const NLCAdjMatrix* a);

/* ---- Bipartite Graph API ---- */
NLCBipartite* nlc_bipartite_create(int n_left, int n_right);
void          nlc_bipartite_free(NLCBipartite* bg);
int           nlc_bipartite_add_edge(NLCBipartite* bg, int left, int right);
bool          nlc_bipartite_has_edge(const NLCBipartite* bg, int left, int right);
NLCBipartite* nlc_bipartite_from_digraph(const NLCDigraph* g);
void          nlc_bipartite_print(const NLCBipartite* bg);
int           nlc_bipartite_left_degree(const NLCBipartite* bg, int left);
int           nlc_bipartite_right_degree(const NLCBipartite* bg, int right);
NLCBipartite* nlc_bipartite_clone(const NLCBipartite* bg);

/* ---- Matching API ---- */
NLCMatching*  nlc_matching_create(int n_left, int n_right);
void          nlc_matching_free(NLCMatching* m);
bool          nlc_matching_is_perfect(const NLCMatching* m);
bool          nlc_matching_is_valid(const NLCMatching* m, const NLCBipartite* bg);
void          nlc_matching_print(const NLCMatching* m);
int           nlc_matching_maximum_hopcroft_karp(const NLCBipartite* bg, NLCMatching* m);
int           nlc_matching_maximum_greedy(const NLCBipartite* bg, NLCMatching* m);
int           nlc_matching_maximum_dfs(const NLCBipartite* bg, NLCMatching* m);
bool          nlc_matching_is_maximum(const NLCMatching* m, const NLCBipartite* bg);
int*          nlc_matching_vertex_cover_min(const NLCBipartite* bg, const NLCMatching* m);

/* ---- LTI System API ---- */
NLCLTISystem* nlc_lti_create(int n, int m);
void          nlc_lti_free(NLCLTISystem* sys);
NLCLTISystem* nlc_lti_from_digraph(const NLCDigraph* g, const int* drivers, int n_drivers);
void          nlc_lti_print(const NLCLTISystem* sys);

/* ---- Driver Set API ---- */
NLCDriverSet* nlc_driverset_create(int n_total);
void          nlc_driverset_free(NLCDriverSet* ds);
void          nlc_driverset_print(const NLCDriverSet* ds);
NLCDriverSet* nlc_driverset_from_matching(const NLCMatching* match, const NLCDigraph* g);
int           nlc_driverset_count_minimum(const NLCDigraph* g);

/* ---- Controllability Result API ---- */
NLCControllabilityResult* nlc_ctrl_result_create(void);
void                      nlc_ctrl_result_free(NLCControllabilityResult* cr);
void                      nlc_ctrl_result_print(const NLCControllabilityResult* cr);

/* ---- Control Energy API ---- */
NLCControlEnergy* nlc_energy_create(void);
void              nlc_energy_free(NLCControlEnergy* e);
void              nlc_energy_print(const NLCControlEnergy* e);

/* ---- Control Centrality API ---- */
NLCControlCentrality* nlc_centrality_create(int n);
void                  nlc_centrality_free(NLCControlCentrality* cc);
void                  nlc_centrality_print(const NLCControlCentrality* cc, int n);
void                  nlc_centrality_compute(NLCControlCentrality* results, const NLCDigraph* g);
int                   nlc_centrality_rank(NLCControlCentrality* results, int n, int* ranking);

/* ---- Controllability Analysis (nlc_controllability.c) ---- */
NLCAdjMatrix* nlc_ctrb_matrix(const NLCLTISystem* sys);
bool          nlc_ctrb_kalman_check(const NLCLTISystem* sys);
bool          nlc_ctrb_pbh_test(const NLCLTISystem* sys);
NLCAdjMatrix* nlc_ctrb_gramian(const NLCLTISystem* sys);
double        nlc_ctrb_degree(const NLCLTISystem* sys);

/* ---- Structural Controllability (nlc_structural.c) ---- */
NLCControllabilityResult* nlc_structural_analyze(const NLCDigraph* g);
bool                      nlc_structural_has_dilation(const NLCDigraph* g);
bool                      nlc_structural_has_inaccessible(const NLCDigraph* g);
int                       nlc_structural_min_drivers(const NLCDigraph* g);
NLCDriverSet*             nlc_structural_driver_set(const NLCDigraph* g);

/* ---- Control Energy (nlc_energy.c) ---- */
NLCControlEnergy* nlc_energy_compute(const NLCLTISystem* sys,
                                      const double* x0, const double* xT, double T);
double            nlc_energy_gramian_condition(const NLCLTISystem* sys);

/* ---- Driver Node Helpers (nlc_driver.c) ---- */
double nlc_driverset_fraction(const NLCDriverSet* ds);
int    nlc_driverset_is_node_driver(const NLCDriverSet* ds, int node);
int    nlc_driverset_alternative_count(const NLCDigraph* g, int max_sets);

/* ---- Control Centrality Extras (nlc_centrality.c) ---- */
double nlc_centrality_matching_contribution(const NLCDigraph* g, int node);

/* ---- Application Networks (nlc_applications.c) ---- */
NLCDigraph* nlc_app_gene_regulatory_network(void);
NLCDigraph* nlc_app_neural_network(void);
NLCDigraph* nlc_app_power_grid_network(void);
NLCDigraph* nlc_app_social_network(void);
NLCDigraph* nlc_app_food_web_network(void);
void        nlc_app_analyze_network(const NLCDigraph* g, const char* name);

/* ---- Utility ---- */
double nlc_drand(void);
void   nlc_seed_rand(unsigned int seed);

#endif
