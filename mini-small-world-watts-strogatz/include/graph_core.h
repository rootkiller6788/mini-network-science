/**
 * graph_core.h - Core graph data structures for small-world network analysis
 *
 * Defines fundamental graph representations used throughout the
 * Watts-Strogatz small-world model library.
 * Knowledge coverage: L1 Definitions, L3 Mathematical Structures
 * Reference: Watts & Strogatz, Nature 393, pp. 440-442 (1998)
 */

#ifndef GRAPH_CORE_H
#define GRAPH_CORE_H

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define GRAPH_MAX_NODES 4096

typedef enum {
    GRAPH_UNDIRECTED = 0,
    GRAPH_DIRECTED   = 1
} graph_direction_t;

typedef struct {
    int    n;
    int    m;
    graph_direction_t directed;
    int   *data;
} adj_matrix_t;

typedef struct _adj_node_t {
    int              vertex;
    double           weight;
    struct _adj_node_t *next;
} adj_node_t;

typedef struct {
    int              n;
    int              m;
    graph_direction_t directed;
    adj_node_t     **heads;
} adj_list_t;

typedef struct {
    int    u;
    int    v;
    double w;
} edge_t;

typedef struct {
    int              n;
    int              m;
    int              capacity;
    graph_direction_t directed;
    edge_t          *edges;
} edge_list_t;

typedef struct {
    int    n;
    int    max_degree;
    int   *bin;
} degree_dist_t;

typedef struct {
    int    n;
    int   *deg;
    int    min_deg;
    int    max_deg;
    double mean_deg;
} degree_seq_t;

adj_matrix_t *adj_matrix_create(int n, graph_direction_t directed);
void adj_matrix_free(adj_matrix_t *mat);
void adj_matrix_set(adj_matrix_t *mat, int u, int v, int val);
int adj_matrix_get(const adj_matrix_t *mat, int u, int v);
int adj_matrix_count_edges(const adj_matrix_t *mat);
int adj_matrix_are_adjacent(const adj_matrix_t *mat, int u, int v);
int adj_matrix_degree(const adj_matrix_t *mat, int v);
int adj_matrix_neighbors(const adj_matrix_t *mat, int v, int *buf);
adj_matrix_t *adj_matrix_clone(const adj_matrix_t *mat);
void adj_matrix_print(const adj_matrix_t *mat);

adj_list_t *adj_list_create(int n, graph_direction_t directed);
void adj_list_free(adj_list_t *list);
int adj_list_add_edge(adj_list_t *list, int u, int v, double weight);
int adj_list_remove_edge(adj_list_t *list, int u, int v);
int adj_list_has_edge(const adj_list_t *list, int u, int v);
int adj_list_degree(const adj_list_t *list, int v);
int adj_list_neighbors(const adj_list_t *list, int v, int *buf);
int adj_list_count_edges(const adj_list_t *list);
adj_list_t *adj_list_clone(const adj_list_t *list);
adj_matrix_t *adj_list_to_matrix(const adj_list_t *list);
adj_list_t *adj_matrix_to_list(const adj_matrix_t *mat);

edge_list_t *edge_list_create(int n, int capacity, graph_direction_t directed);
void edge_list_free(edge_list_t *elist);
int edge_list_add(edge_list_t *elist, int u, int v, double w);
void edge_list_sort(edge_list_t *elist);
int edge_list_dedup(edge_list_t *elist);
adj_matrix_t *edge_list_to_matrix(const edge_list_t *elist);
adj_list_t *edge_list_to_adjlist(const edge_list_t *elist);
edge_list_t *adj_list_to_edgelist(const adj_list_t *list);

degree_seq_t *degree_seq_from_matrix(const adj_matrix_t *mat);
degree_seq_t *degree_seq_from_adjlist(const adj_list_t *list);
void degree_seq_free(degree_seq_t *seq);
degree_dist_t *degree_dist_from_seq(const degree_seq_t *seq);
void degree_dist_free(degree_dist_t *dist);
void degree_dist_print(const degree_dist_t *dist);
double degree_dist_moment(const degree_dist_t *dist, int q);
double degree_gini_coefficient(const degree_seq_t *seq);

typedef struct {
    int    n;
    int    source;
    int   *dist;
    int   *pred;
    int    visited;
} bfs_result_t;

bfs_result_t *bfs_run_adjlist(const adj_list_t *list, int source);
bfs_result_t *bfs_run_matrix(const adj_matrix_t *mat, int source);
void bfs_result_free(bfs_result_t *bfs);
int *bfs_get_path(const bfs_result_t *bfs, int target, int *len);

typedef struct {
    int    n;
    int   *discovery;
    int   *finish;
    int   *parent;
    int    time;
} dfs_result_t;

dfs_result_t *dfs_run_adjlist(const adj_list_t *list);
dfs_result_t *dfs_run_matrix(const adj_matrix_t *mat);
void dfs_result_free(dfs_result_t *dfs);

#endif /* GRAPH_CORE_H */
