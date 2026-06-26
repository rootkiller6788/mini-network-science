/**
 * graph_core.c ? Implementation of core graph data structures
 *
 * Implements adjacency matrix, adjacency list, edge list, degree
 * distributions, and graph traversal (BFS/DFS) operations.
 *
 * Knowledge coverage: L1 Definitions, L3 Mathematical Structures, L5 Algorithms
 *
 * Reference: Cormen, Leiserson, Rivest, Stein "Introduction to Algorithms" (2009)
 * Reference: Tarjan, R.E. "Depth-first search and linear graph algorithms",
 *            SIAM J. Computing 1(2), pp. 146-160 (1972)
 */

#include "graph_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * Adjacency Matrix Implementation
 * ========================================================================= */

adj_matrix_t *adj_matrix_create(int n, graph_direction_t directed) {
    if (n <= 0 || n > GRAPH_MAX_NODES) return NULL;

    adj_matrix_t *mat = (adj_matrix_t *)malloc(sizeof(adj_matrix_t));
    if (!mat) return NULL;

    mat->n = n;
    mat->m = 0;
    mat->directed = directed;
    mat->data = (int *)calloc((size_t)n * n, sizeof(int));
    if (!mat->data) {
        free(mat);
        return NULL;
    }

    return mat;
}

void adj_matrix_free(adj_matrix_t *mat) {
    if (!mat) return;
    free(mat->data);
    free(mat);
}

void adj_matrix_set(adj_matrix_t *mat, int u, int v, int val) {
    if (!mat || u < 0 || u >= mat->n || v < 0 || v >= mat->n) return;
    int old = mat->data[u * mat->n + v];
    mat->data[u * mat->n + v] = (val != 0) ? 1 : 0;
    if (!mat->directed && u != v) {
        mat->data[v * mat->n + u] = (val != 0) ? 1 : 0;
    }
    if (old == 0 && val != 0) mat->m++;
    if (old != 0 && val == 0) mat->m--;
}

int adj_matrix_get(const adj_matrix_t *mat, int u, int v) {
    if (!mat || u < 0 || u >= mat->n || v < 0 || v >= mat->n) return 0;
    return mat->data[u * mat->n + v];
}

int adj_matrix_count_edges(const adj_matrix_t *mat) {
    if (!mat) return 0;
    int count = 0;
    int n = mat->n;
    /* For undirected, count upper triangle; for directed, count all */
    if (!mat->directed) {
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (mat->data[i * n + j]) count++;
            }
            /* Self-loops counted once */
            if (mat->data[i * n + i]) count++;
        }
    } else {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (mat->data[i * n + j]) count++;
            }
        }
    }
    return count;
}

int adj_matrix_are_adjacent(const adj_matrix_t *mat, int u, int v) {
    return adj_matrix_get(mat, u, v);
}

int adj_matrix_degree(const adj_matrix_t *mat, int v) {
    if (!mat || v < 0 || v >= mat->n) return 0;
    int deg = 0;
    int n = mat->n;
    for (int i = 0; i < n; i++) {
        if (mat->data[v * n + i]) deg++;
    }
    return deg;
}

int adj_matrix_neighbors(const adj_matrix_t *mat, int v, int *buf) {
    if (!mat || v < 0 || v >= mat->n || !buf) return 0;
    int count = 0;
    int n = mat->n;
    for (int i = 0; i < n; i++) {
        if (mat->data[v * n + i]) {
            buf[count++] = i;
        }
    }
    return count;
}

adj_matrix_t *adj_matrix_clone(const adj_matrix_t *mat) {
    if (!mat) return NULL;
    adj_matrix_t *clone = adj_matrix_create(mat->n, mat->directed);
    if (!clone) return NULL;
    size_t bytes = (size_t)mat->n * mat->n * sizeof(int);
    memcpy(clone->data, mat->data, bytes);
    clone->m = mat->m;
    return clone;
}

void adj_matrix_print(const adj_matrix_t *mat) {
    if (!mat) { printf("(null matrix)\n"); return; }
    printf("Adjacency Matrix (%d x %d, %s, %d edges):\n",
           mat->n, mat->n,
           mat->directed ? "directed" : "undirected",
           mat->m);
    for (int i = 0; i < mat->n; i++) {
        printf("  %2d: ", i);
        for (int j = 0; j < mat->n; j++) {
            printf("%d ", mat->data[i * mat->n + j]);
        }
        printf("\n");
    }
}

/* =========================================================================
 * Adjacency List Implementation
 * ========================================================================= */

adj_list_t *adj_list_create(int n, graph_direction_t directed) {
    if (n <= 0) return NULL;

    adj_list_t *list = (adj_list_t *)malloc(sizeof(adj_list_t));
    if (!list) return NULL;

    list->n = n;
    list->m = 0;
    list->directed = directed;
    list->heads = (adj_node_t **)calloc((size_t)n, sizeof(adj_node_t *));
    if (!list->heads) {
        free(list);
        return NULL;
    }

    return list;
}

void adj_list_free(adj_list_t *list) {
    if (!list) return;
    for (int i = 0; i < list->n; i++) {
        adj_node_t *curr = list->heads[i];
        while (curr) {
            adj_node_t *next = curr->next;
            free(curr);
            curr = next;
        }
    }
    free(list->heads);
    free(list);
}

int adj_list_add_edge(adj_list_t *list, int u, int v, double weight) {
    if (!list || u < 0 || u >= list->n || v < 0 || v >= list->n) return -1;
    if (u == v && !list->directed) return -1; /* no self-loops in undirected */

    /* Check for duplicate (linear scan, OK for sparse graphs) */
    adj_node_t *curr = list->heads[u];
    while (curr) {
        if (curr->vertex == v) return -1; /* duplicate */
        curr = curr->next;
    }

    /* Add v to u's list */
    adj_node_t *node = (adj_node_t *)malloc(sizeof(adj_node_t));
    if (!node) return -1;
    node->vertex = v;
    node->weight = weight;
    node->next = list->heads[u];
    list->heads[u] = node;

    /* For undirected, add u to v's list */
    if (!list->directed && u != v) {
        adj_node_t *node2 = (adj_node_t *)malloc(sizeof(adj_node_t));
        if (!node2) return -1;
        node2->vertex = u;
        node2->weight = weight;
        node2->next = list->heads[v];
        list->heads[v] = node2;
        list->m++;
    } else {
        list->m++;
    }

    return 0;
}

int adj_list_remove_edge(adj_list_t *list, int u, int v) {
    if (!list || u < 0 || u >= list->n || v < 0 || v >= list->n) return -1;

    /* Remove v from u's list */
    adj_node_t *curr = list->heads[u];
    adj_node_t *prev = NULL;
    int found = 0;
    while (curr) {
        if (curr->vertex == v) {
            if (prev) prev->next = curr->next;
            else list->heads[u] = curr->next;
            free(curr);
            found = 1;
            break;
        }
        prev = curr;
        curr = curr->next;
    }
    if (!found) return -1;

    /* For undirected, remove u from v's list */
    if (!list->directed && u != v) {
        curr = list->heads[v];
        prev = NULL;
        while (curr) {
            if (curr->vertex == u) {
                if (prev) prev->next = curr->next;
                else list->heads[v] = curr->next;
                free(curr);
                break;
            }
            prev = curr;
            curr = curr->next;
        }
    }
    list->m--;
    return 0;
}

int adj_list_has_edge(const adj_list_t *list, int u, int v) {
    if (!list || u < 0 || u >= list->n || v < 0 || v >= list->n) return 0;
    adj_node_t *curr = list->heads[u];
    while (curr) {
        if (curr->vertex == v) return 1;
        curr = curr->next;
    }
    return 0;
}

int adj_list_degree(const adj_list_t *list, int v) {
    if (!list || v < 0 || v >= list->n) return 0;
    int deg = 0;
    adj_node_t *curr = list->heads[v];
    while (curr) {
        deg++;
        curr = curr->next;
    }
    return deg;
}

int adj_list_neighbors(const adj_list_t *list, int v, int *buf) {
    if (!list || v < 0 || v >= list->n || !buf) return 0;
    int count = 0;
    adj_node_t *curr = list->heads[v];
    while (curr) {
        buf[count++] = curr->vertex;
        curr = curr->next;
    }
    return count;
}

int adj_list_count_edges(const adj_list_t *list) {
    if (!list) return 0;
    return list->m;
}

adj_list_t *adj_list_clone(const adj_list_t *list) {
    if (!list) return NULL;
    adj_list_t *clone = adj_list_create(list->n, list->directed);
    if (!clone) return NULL;
    for (int i = 0; i < list->n; i++) {
        adj_node_t *curr = list->heads[i];
        /* Add in reverse to maintain original order after prepend reversal */
        /* First collect all neighbors */
        int deg = adj_list_degree(list, i);
        if (deg == 0) continue;
        int *neighbors = (int *)malloc((size_t)deg * sizeof(int));
        double *weights = (double *)malloc((size_t)deg * sizeof(double));
        if (!neighbors || !weights) {
            free(neighbors);
            free(weights);
            adj_list_free(clone);
            return NULL;
        }
        int idx = 0;
        curr = list->heads[i];
        while (curr) {
            neighbors[idx] = curr->vertex;
            weights[idx] = curr->weight;
            idx++;
            curr = curr->next;
        }
        /* Add in reverse for correct order */
        for (int j = deg - 1; j >= 0; j--) {
            adj_list_add_edge(clone, i, neighbors[j], weights[j]);
        }
        free(neighbors);
        free(weights);
    }
    return clone;
}

adj_matrix_t *adj_list_to_matrix(const adj_list_t *list) {
    if (!list) return NULL;
    adj_matrix_t *mat = adj_matrix_create(list->n, list->directed);
    if (!mat) return NULL;
    for (int i = 0; i < list->n; i++) {
        adj_node_t *curr = list->heads[i];
        while (curr) {
            mat->data[i * list->n + curr->vertex] = 1;
            curr = curr->next;
        }
    }
    mat->m = adj_matrix_count_edges(mat);
    return mat;
}

adj_list_t *adj_matrix_to_list(const adj_matrix_t *mat) {
    if (!mat) return NULL;
    adj_list_t *list = adj_list_create(mat->n, mat->directed);
    if (!list) return NULL;
    int n = mat->n;
    if (!mat->directed) {
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (mat->data[i * n + j]) {
                    adj_list_add_edge(list, i, j, 1.0);
                }
            }
        }
    } else {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (mat->data[i * n + j]) {
                    adj_list_add_edge(list, i, j, 1.0);
                }
            }
        }
    }
    return list;
}

/* =========================================================================
 * Edge List Implementation
 * ========================================================================= */

edge_list_t *edge_list_create(int n, int capacity, graph_direction_t directed) {
    if (n <= 0 || capacity < 0) return NULL;
    if (capacity == 0) capacity = 16;

    edge_list_t *elist = (edge_list_t *)malloc(sizeof(edge_list_t));
    if (!elist) return NULL;

    elist->n = n;
    elist->m = 0;
    elist->capacity = capacity;
    elist->directed = directed;
    elist->edges = (edge_t *)malloc((size_t)capacity * sizeof(edge_t));
    if (!elist->edges) {
        free(elist);
        return NULL;
    }

    return elist;
}

void edge_list_free(edge_list_t *elist) {
    if (!elist) return;
    free(elist->edges);
    free(elist);
}

int edge_list_add(edge_list_t *elist, int u, int v, double w) {
    if (!elist || u < 0 || u >= elist->n || v < 0 || v >= elist->n) return -1;

    /* Grow capacity if needed */
    if (elist->m >= elist->capacity) {
        int new_cap = elist->capacity * 2;
        edge_t *new_edges = (edge_t *)realloc(elist->edges,
                                               (size_t)new_cap * sizeof(edge_t));
        if (!new_edges) return -1;
        elist->edges = new_edges;
        elist->capacity = new_cap;
    }

    elist->edges[elist->m].u = u;
    elist->edges[elist->m].v = v;
    elist->edges[elist->m].w = w;
    elist->m++;
    return 0;
}

/* Comparison function for edge sorting */
static int edge_compare(const void *a, const void *b) {
    const edge_t *ea = (const edge_t *)a;
    const edge_t *eb = (const edge_t *)b;
    if (ea->u != eb->u) return ea->u - eb->u;
    return ea->v - eb->v;
}

void edge_list_sort(edge_list_t *elist) {
    if (!elist || elist->m <= 1) return;
    qsort(elist->edges, (size_t)elist->m, sizeof(edge_t), edge_compare);
}

int edge_list_dedup(edge_list_t *elist) {
    if (!elist || elist->m <= 1) return 0;
    edge_list_sort(elist);
    int removed = 0;
    int write = 1;
    for (int read = 1; read < elist->m; read++) {
        if (elist->edges[read].u == elist->edges[write-1].u &&
            elist->edges[read].v == elist->edges[write-1].v) {
            removed++;
        } else {
            if (write != read) {
                elist->edges[write] = elist->edges[read];
            }
            write++;
        }
    }
    elist->m = write;
    return removed;
}

adj_matrix_t *edge_list_to_matrix(const edge_list_t *elist) {
    if (!elist) return NULL;
    adj_matrix_t *mat = adj_matrix_create(elist->n, elist->directed);
    if (!mat) return NULL;
    for (int i = 0; i < elist->m; i++) {
        adj_matrix_set(mat, elist->edges[i].u, elist->edges[i].v, 1);
    }
    return mat;
}

adj_list_t *edge_list_to_adjlist(const edge_list_t *elist) {
    if (!elist) return NULL;
    adj_list_t *list = adj_list_create(elist->n, elist->directed);
    if (!list) return NULL;
    for (int i = 0; i < elist->m; i++) {
        adj_list_add_edge(list, elist->edges[i].u, elist->edges[i].v,
                          elist->edges[i].w);
    }
    return list;
}

edge_list_t *adj_list_to_edgelist(const adj_list_t *list) {
    if (!list) return NULL;
    edge_list_t *elist = edge_list_create(list->n, list->m * 2 + 16, list->directed);
    if (!elist) return NULL;
    if (!list->directed) {
        for (int i = 0; i < list->n; i++) {
            adj_node_t *curr = list->heads[i];
            while (curr) {
                if (i < curr->vertex) { /* avoid double-counting */
                    edge_list_add(elist, i, curr->vertex, curr->weight);
                }
                curr = curr->next;
            }
        }
    } else {
        for (int i = 0; i < list->n; i++) {
            adj_node_t *curr = list->heads[i];
            while (curr) {
                edge_list_add(elist, i, curr->vertex, curr->weight);
                curr = curr->next;
            }
        }
    }
    return elist;
}

/* =========================================================================
 * Degree Sequence and Distribution
 * ========================================================================= */

degree_seq_t *degree_seq_from_matrix(const adj_matrix_t *mat) {
    if (!mat) return NULL;
    degree_seq_t *seq = (degree_seq_t *)malloc(sizeof(degree_seq_t));
    if (!seq) return NULL;
    seq->n = mat->n;
    seq->deg = (int *)malloc((size_t)mat->n * sizeof(int));
    if (!seq->deg) { free(seq); return NULL; }

    seq->min_deg = mat->n;
    seq->max_deg = 0;
    double sum = 0.0;
    for (int i = 0; i < mat->n; i++) {
        int d = adj_matrix_degree(mat, i);
        seq->deg[i] = d;
        if (d < seq->min_deg) seq->min_deg = d;
        if (d > seq->max_deg) seq->max_deg = d;
        sum += d;
    }
    seq->mean_deg = sum / mat->n;
    return seq;
}

degree_seq_t *degree_seq_from_adjlist(const adj_list_t *list) {
    if (!list) return NULL;
    degree_seq_t *seq = (degree_seq_t *)malloc(sizeof(degree_seq_t));
    if (!seq) return NULL;
    seq->n = list->n;
    seq->deg = (int *)malloc((size_t)list->n * sizeof(int));
    if (!seq->deg) { free(seq); return NULL; }

    seq->min_deg = list->n;
    seq->max_deg = 0;
    double sum = 0.0;
    for (int i = 0; i < list->n; i++) {
        int d = adj_list_degree(list, i);
        seq->deg[i] = d;
        if (d < seq->min_deg) seq->min_deg = d;
        if (d > seq->max_deg) seq->max_deg = d;
        sum += d;
    }
    seq->mean_deg = sum / list->n;
    return seq;
}

void degree_seq_free(degree_seq_t *seq) {
    if (!seq) return;
    free(seq->deg);
    free(seq);
}

degree_dist_t *degree_dist_from_seq(const degree_seq_t *seq) {
    if (!seq) return NULL;
    degree_dist_t *dist = (degree_dist_t *)malloc(sizeof(degree_dist_t));
    if (!dist) return NULL;
    dist->n = seq->n;
    dist->max_degree = seq->max_deg;
    dist->bin = (int *)calloc((size_t)(seq->max_deg + 1), sizeof(int));
    if (!dist->bin) { free(dist); return NULL; }

    for (int i = 0; i < seq->n; i++) {
        dist->bin[seq->deg[i]]++;
    }
    return dist;
}

void degree_dist_free(degree_dist_t *dist) {
    if (!dist) return;
    free(dist->bin);
    free(dist);
}

void degree_dist_print(const degree_dist_t *dist) {
    if (!dist) { printf("(null distribution)\n"); return; }
    printf("Degree Distribution (n=%d, max_k=%d):\n", dist->n, dist->max_degree);
    printf("  k  : count  (fraction)\n");
    for (int k = 0; k <= dist->max_degree; k++) {
        if (dist->bin[k] > 0) {
            printf("  %2d : %5d  (%.4f)\n", k, dist->bin[k],
                   (double)dist->bin[k] / dist->n);
        }
    }
}

double degree_dist_moment(const degree_dist_t *dist, int q) {
    if (!dist || q < 0) return 0.0;
    double moment = 0.0;
    for (int k = 0; k <= dist->max_degree; k++) {
        if (dist->bin[k] > 0) {
            moment += dist->bin[k] * pow((double)k, q);
        }
    }
    return moment / dist->n;
}

/* Comparison for qsort in Gini computation */
static int int_compare_asc(const void *a, const void *b) {
    return (*(int *)a) - (*(int *)b);
}

double degree_gini_coefficient(const degree_seq_t *seq) {
    if (!seq || seq->n == 0) return 0.0;
    /* Sort degrees */
    int *sorted = (int *)malloc((size_t)seq->n * sizeof(int));
    if (!sorted) return 0.0;
    memcpy(sorted, seq->deg, (size_t)seq->n * sizeof(int));
    qsort(sorted, (size_t)seq->n, sizeof(int), int_compare_asc);

    double sum_ranks = 0.0;
    double sum_total = 0.0;
    for (int i = 0; i < seq->n; i++) {
        sum_total += sorted[i];
        sum_ranks += (i + 1) * sorted[i];
    }
    free(sorted);

    if (sum_total == 0.0) return 0.0;
    double gini = (2.0 * sum_ranks) / (seq->n * sum_total) - (seq->n + 1.0) / seq->n;
    return gini;
}

/* =========================================================================
 * BFS Implementation (Queue-based, O(n + m))
 * ========================================================================= */

/* Simple integer queue for BFS */
typedef struct {
    int *data;
    int  front;
    int  rear;
    int  capacity;
} int_queue_t;

static int_queue_t *queue_create(int capacity) {
    int_queue_t *q = (int_queue_t *)malloc(sizeof(int_queue_t));
    if (!q) return NULL;
    q->data = (int *)malloc((size_t)capacity * sizeof(int));
    if (!q->data) { free(q); return NULL; }
    q->front = 0;
    q->rear = 0;
    q->capacity = capacity;
    return q;
}

static int queue_empty(const int_queue_t *q) {
    return q->front == q->rear;
}

static void queue_push(int_queue_t *q, int val) {
    q->data[q->rear++] = val;
}

static int queue_pop(int_queue_t *q) {
    return q->data[q->front++];
}

static void queue_free(int_queue_t *q) {
    if (!q) return;
    free(q->data);
    free(q);
}

bfs_result_t *bfs_run_adjlist(const adj_list_t *list, int source) {
    if (!list || source < 0 || source >= list->n) return NULL;

    bfs_result_t *bfs = (bfs_result_t *)malloc(sizeof(bfs_result_t));
    if (!bfs) return NULL;
    bfs->n = list->n;
    bfs->source = source;
    bfs->dist = (int *)malloc((size_t)list->n * sizeof(int));
    bfs->pred = (int *)malloc((size_t)list->n * sizeof(int));
    if (!bfs->dist || !bfs->pred) {
        bfs_result_free(bfs);
        return NULL;
    }

    for (int i = 0; i < list->n; i++) {
        bfs->dist[i] = -1;
        bfs->pred[i] = -1;
    }

    int_queue_t *q = queue_create(list->n);
    if (!q) { bfs_result_free(bfs); return NULL; }

    bfs->dist[source] = 0;
    bfs->visited = 1;
    queue_push(q, source);

    while (!queue_empty(q)) {
        int u = queue_pop(q);
        adj_node_t *curr = list->heads[u];
        while (curr) {
            int v = curr->vertex;
            if (bfs->dist[v] == -1) {
                bfs->dist[v] = bfs->dist[u] + 1;
                bfs->pred[v] = u;
                bfs->visited++;
                queue_push(q, v);
            }
            curr = curr->next;
        }
    }

    queue_free(q);
    return bfs;
}

bfs_result_t *bfs_run_matrix(const adj_matrix_t *mat, int source) {
    if (!mat || source < 0 || source >= mat->n) return NULL;

    bfs_result_t *bfs = (bfs_result_t *)malloc(sizeof(bfs_result_t));
    if (!bfs) return NULL;
    bfs->n = mat->n;
    bfs->source = source;
    bfs->dist = (int *)malloc((size_t)mat->n * sizeof(int));
    bfs->pred = (int *)malloc((size_t)mat->n * sizeof(int));
    if (!bfs->dist || !bfs->pred) {
        bfs_result_free(bfs);
        return NULL;
    }

    for (int i = 0; i < mat->n; i++) {
        bfs->dist[i] = -1;
        bfs->pred[i] = -1;
    }

    int_queue_t *q = queue_create(mat->n);
    if (!q) { bfs_result_free(bfs); return NULL; }

    bfs->dist[source] = 0;
    bfs->visited = 1;
    queue_push(q, source);

    while (!queue_empty(q)) {
        int u = queue_pop(q);
        for (int v = 0; v < mat->n; v++) {
            if (adj_matrix_get(mat, u, v) && bfs->dist[v] == -1) {
                bfs->dist[v] = bfs->dist[u] + 1;
                bfs->pred[v] = u;
                bfs->visited++;
                queue_push(q, v);
            }
        }
    }

    queue_free(q);
    return bfs;
}

void bfs_result_free(bfs_result_t *bfs) {
    if (!bfs) return;
    free(bfs->dist);
    free(bfs->pred);
    free(bfs);
}

int *bfs_get_path(const bfs_result_t *bfs, int target, int *len) {
    if (!bfs || target < 0 || target >= bfs->n || bfs->dist[target] < 0) {
        if (len) *len = 0;
        return NULL;
    }
    int path_len = bfs->dist[target] + 1;
    int *path = (int *)malloc((size_t)path_len * sizeof(int));
    if (!path) { if (len) *len = 0; return NULL; }

    /* Trace back from target to source */
    int idx = path_len - 1;
    int curr = target;
    while (curr != -1) {
        path[idx--] = curr;
        curr = bfs->pred[curr];
    }
    if (len) *len = path_len;
    return path;
}

/* =========================================================================
 * DFS Implementation (Recursive + Iterative, O(n + m))
 * ========================================================================= */

/* Recursive DFS helper for adjacency list */
static void dfs_visit_adjlist(const adj_list_t *list, int u,
                               dfs_result_t *dfs, int *color) {
    color[u] = 1; /* gray: discovered */
    dfs->discovery[u] = ++dfs->time;
    adj_node_t *curr = list->heads[u];
    while (curr) {
        int v = curr->vertex;
        if (color[v] == 0) { /* white: undiscovered */
            dfs->parent[v] = u;
            dfs_visit_adjlist(list, v, dfs, color);
        }
        curr = curr->next;
    }
    color[u] = 2; /* black: finished */
    dfs->finish[u] = ++dfs->time;
}

dfs_result_t *dfs_run_adjlist(const adj_list_t *list) {
    if (!list) return NULL;
    dfs_result_t *dfs = (dfs_result_t *)malloc(sizeof(dfs_result_t));
    if (!dfs) return NULL;
    dfs->n = list->n;
    dfs->discovery = (int *)malloc((size_t)list->n * sizeof(int));
    dfs->finish   = (int *)malloc((size_t)list->n * sizeof(int));
    dfs->parent   = (int *)malloc((size_t)list->n * sizeof(int));
    if (!dfs->discovery || !dfs->finish || !dfs->parent) {
        dfs_result_free(dfs);
        return NULL;
    }

    int *color = (int *)calloc((size_t)list->n, sizeof(int));
    if (!color) { dfs_result_free(dfs); return NULL; }
    for (int i = 0; i < list->n; i++) {
        dfs->discovery[i] = 0;
        dfs->finish[i] = 0;
        dfs->parent[i] = -1;
    }
    dfs->time = 0;

    for (int i = 0; i < list->n; i++) {
        if (color[i] == 0) {
            dfs_visit_adjlist(list, i, dfs, color);
        }
    }

    free(color);
    return dfs;
}

dfs_result_t *dfs_run_matrix(const adj_matrix_t *mat) {
    if (!mat) return NULL;
    /* Convert to list and run list-based DFS */
    adj_list_t *list = adj_matrix_to_list(mat);
    if (!list) return NULL;
    dfs_result_t *result = dfs_run_adjlist(list);
    adj_list_free(list);
    return result;
}

void dfs_result_free(dfs_result_t *dfs) {
    if (!dfs) return;
    free(dfs->discovery);
    free(dfs->finish);
    free(dfs->parent);
    free(dfs);
}
