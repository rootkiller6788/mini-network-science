#ifndef NETWORK_GRAPH_H
#define NETWORK_GRAPH_H

/**
 * @file network_graph.h
 * @brief Core network graph data structures for community detection.
 *
 * Implements L1 (Definitions) and L3 (Mathematical Structures) for
 * complex networks: adjacency representations, degree distributions,
 * clustering coefficients, and connected components.
 *
 * Reference: Newman, M.E.J. (2010). Networks: An Introduction. Oxford.
 *
 * Knowledge coverage:
 *   L1: Graph, adjacency list, adjacency matrix, degree, edge weight
 *   L2: Sparse vs dense representation, modularity basis
 *   L3: Adjacency matrix A_ij, Laplacian L = D - A, normalization
 */

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#define NET_MAX_NODES      2048
#define NET_MAX_EDGES      65536
#define NET_MAX_DEGREE     512
#define NET_MAX_COMMUNITIES 256
#define NET_NAME_LEN       128

/* Adjacency list entry */
typedef struct {
    int32_t target;
    double  weight;
    int32_t next;
} EdgeEntry;

/* Sparse adjacency list */
typedef struct {
    int32_t   head[NET_MAX_NODES];
    EdgeEntry edges[NET_MAX_EDGES];
    int32_t   edge_count;
} AdjList;

/* Dense adjacency matrix */
typedef struct {
    double data[NET_MAX_NODES][NET_MAX_NODES];
} AdjMatrix;

/* Graph: the fundamental object */
typedef struct {
    char     name[NET_NAME_LEN];
    int32_t  node_count;
    int32_t  edge_count;
    int32_t  degree[NET_MAX_NODES];
    double   weighted_degree[NET_MAX_NODES];
    double   total_weight;
    AdjList  adj;
    AdjMatrix *adjmat;
    bool     is_directed;
    bool     is_weighted;
} NetworkGraph;

/* Partition of nodes into communities */
typedef struct {
    int32_t assignment[NET_MAX_NODES];
    int32_t community_count;
    int32_t community_size[NET_MAX_COMMUNITIES];
    double  modularity;
} Partition;

/* Single community */
typedef struct {
    int32_t members[NET_MAX_NODES];
    int32_t size;
    int32_t id;
} Community;

/* Dendrogram node */
typedef struct {
    int32_t  left;
    int32_t  right;
    int32_t  parent;
    double   height;
    int32_t  leaf_count;
    Community comm;
} DendroNode;

/* Hierarchical dendrogram */
typedef struct {
    DendroNode nodes[2 * NET_MAX_NODES];
    int32_t    node_count;
    int32_t    leaf_count;
} Dendrogram;

/* Dense matrix for spectral methods */
typedef struct {
    double  *data;
    int32_t  rows;
    int32_t  cols;
    bool     owner;
} DenseMatrix;

/* Eigenpair result */
typedef struct {
    double   eigenvalue;
    double  *eigenvector;
    int32_t  size;
} EigenPair;

/* ---- Graph lifecycle ---- */
NetworkGraph *net_create(const char *name, int32_t max_nodes);
void          net_free(NetworkGraph *g);
NetworkGraph *net_copy(const NetworkGraph *g);

/* ---- Graph building ---- */
bool net_add_edge(NetworkGraph *g, int32_t u, int32_t v, double weight);
bool net_remove_edge(NetworkGraph *g, int32_t u, int32_t v);
void net_build_adjmat(NetworkGraph *g);
void net_compute_degrees(NetworkGraph *g);

/* ---- Graph queries ---- */
bool   net_has_edge(const NetworkGraph *g, int32_t u, int32_t v);
double net_edge_weight(const NetworkGraph *g, int32_t u, int32_t v);
int32_t net_degree(const NetworkGraph *g, int32_t u);
double net_weighted_degree(const NetworkGraph *g, int32_t u);

/* ---- Graph metrics ---- */
double net_global_clustering(const NetworkGraph *g);
double net_local_clustering(const NetworkGraph *g, int32_t u);
double net_avg_degree(const NetworkGraph *g);
double net_density(const NetworkGraph *g);
double net_assortativity(const NetworkGraph *g);

/* ---- Connected components ---- */
int32_t net_connected_components(const NetworkGraph *g, Partition *comp);
bool    net_is_connected(const NetworkGraph *g);
void    net_shortest_paths(const NetworkGraph *g, int32_t source, int32_t *dist);

/* ---- Graph I/O ---- */
NetworkGraph *net_load_pajek(const char *filename);
NetworkGraph *net_load_edgelist(const char *filename);
int           net_save_pajek(const NetworkGraph *g, const char *filename);

/* ---- Built-in canonical graphs ---- */
NetworkGraph *net_karate_club(void);
NetworkGraph *net_dolphin_network(void);
NetworkGraph *net_football_network(void);
NetworkGraph *net_planted_partition(int32_t communities, int32_t size_per_comm,
                                     double p_in, double p_out);
NetworkGraph *net_lfr_benchmark(int32_t n, double tau1, double tau2,
                                 double mu, double avg_degree, int32_t max_degree,
                                 int32_t min_comm, int32_t max_comm);

/* ---- DenseMatrix operations ---- */
DenseMatrix *dm_create(int32_t rows, int32_t cols);
void         dm_free(DenseMatrix *m);
void         dm_set(DenseMatrix *m, int32_t i, int32_t j, double val);
double       dm_get(const DenseMatrix *m, int32_t i, int32_t j);
void         dm_fill(DenseMatrix *m, double val);
void         dm_scale(DenseMatrix *m, double alpha);
void         dm_axpy(DenseMatrix *y, double alpha, const DenseMatrix *x);
double       dm_dot(const double *v1, const double *v2, int32_t n);
void         dm_matvec(const DenseMatrix *A, const double *x, double *y);
double       dm_norm(const double *v, int32_t n);
void         dm_normalize(double *v, int32_t n);
void         dm_subtract_rank1(DenseMatrix *A, const double *u, const double *v);

/* ---- EigenPair ---- */
EigenPair *ep_create(int32_t size);
void       ep_free(EigenPair *ep);

#endif
