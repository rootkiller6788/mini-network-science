/**
 * @file random_graph_properties.h
 * @brief Random Graph Property Computation ? Connectivity, Components, Degrees
 *
 * This header defines the API for computing structural properties of
 * Erd?s?R?nyi random graphs, including component decomposition via
 * BFS/DFS, connectivity testing, degree distribution analysis, and
 * the emergence of the giant component.
 *
 * Reference: Bollob?s, "Random Graphs" (2001), Chapters 2?3
 * Reference: Janson, ?uczak, Ruci?ski, "Random Graphs" (2000)
 * Reference: Newman, "Networks" (2nd ed, 2018), Chapter 12
 *
 * Knowledge Coverage:
 *  L2 Core Concepts: connectivity threshold, giant component, isolated vertices
 *  L3 Mathematical Structures: component forest, degree sequence, Laplacian
 *  L5 Algorithms: BFS component labeling, Union-Find, degree computation
 */

#ifndef RANDOM_GRAPH_PROPERTIES_H
#define RANDOM_GRAPH_PROPERTIES_H

#include "erdos_renyi.h"

/*
 * ==========================================================================
 * Connected Components
 * ==========================================================================
 */

/**
 * Find connected components using Breadth-First Search (BFS).
 *
 * Starting from each unvisited vertex, run BFS to label its component.
 * This is the foundation for all component-based analysis including
 * giant component detection and connectivity testing.
 *
 * Theorem: A graph G on n vertices is connected iff BFS from any vertex
 * visits all n vertices.
 *
 * @param g        Graph to analyze.
 * @param info     Pre-allocated component_info_t (or NULL to allocate).
 * @return         Component information (caller must free via comp_info_free).
 *
 * Complexity: O(n + m) with adjacency list, O(n^2) with adjacency matrix.
 */
component_info_t *er_component_info(const erdos_renyi_graph_t *g, component_info_t *info);

/**
 * Free a component_info_t structure.
 */
void comp_info_free(component_info_t *info);

/**
 * Check if the graph is connected.
 *
 * In G(n,p), connectivity is one of the most studied properties.
 * A sharp threshold exists at p = (log n)/n.
 *
 * @return true iff the graph has exactly one connected component.
 * Complexity: O(n^2) ? delegates to er_component_info.
 */
bool er_is_connected(const erdos_renyi_graph_t *g);

/**
 * Identify the giant component ? the component containing the
 * largest fraction of vertices.
 *
 * In the supercritical regime (p = c/n, c > 1), the giant component
 * contains a positive fraction y(c) of all vertices, where y(c) is
 * the unique positive solution of 1 - y = e^{-c?y}.
 *
 * @param comp             Component information.
 * @param giant_id         Output: component ID of the giant component.
 * @return                 Fraction of vertices in the giant component.
 */
double er_giant_component_frac(const component_info_t *comp, int *giant_id);

/**
 * Check whether a giant component exists in the graph.
 *
 * A component is considered "giant" if it contains at least
 * n / log n vertices (a standard criterion from random graph theory).
 *
 * @param g        Graph.
 * @param comp     Component information.
 * @return         true iff a component has size ? n / log2(n).
 */
bool er_has_giant_component(const erdos_renyi_graph_t *g, const component_info_t *comp);

/**
 * Get the component size distribution.
 *
 * Returns an array cs_dist[k] = number of components of size k.
 *
 * @param comp             Component information.
 * @param max_size         Output: maximum component size.
 * @return                 Array of length (max_size+1), caller must free.
 */
int *er_component_size_distribution(const component_info_t *comp, int *max_size);

/**
 * Determine the number of isolated vertices (degree zero).
 *
 * The expected number of isolated vertices in G(n,p) is
 *   E[#isolated] = n?(1-p)^{n-1}.
 *
 * At p = (log n + c)/n, this expectation tends to e^{-c} as n ? ?.
 * The number of isolated vertices converges to a Poisson(e^{-c}) distribution,
 * and the graph becomes connected precisely when the last isolated vertex
 * disappears (a.a.s.).
 *
 * @param g        Graph.
 * @param n_isol   Output: number of isolated vertices found.
 * @return         Array of isolated vertex indices (length n_isol), caller frees.
 */
int *er_find_isolated_vertices(const erdos_renyi_graph_t *g, int *n_isol);

/*
 * ==========================================================================
 * Degree Distribution Analysis
 * ==========================================================================
 */

/**
 * Compute the full degree distribution.
 *
 * For each k from 0 to max_degree, computes histogram[k] and pmf[k].
 * Also computes theoretical expected values for G(n,p).
 *
 * @param g        Graph.
 * @param dist     Pre-allocated degree_dist_t (or NULL to allocate).
 * @return         Degree distribution (caller must free via degree_dist_free).
 *
 * Complexity: O(n + max_degree).
 */
degree_dist_t *er_degree_distribution(const erdos_renyi_graph_t *g, degree_dist_t *dist);

/**
 * Free a degree_dist_t structure.
 */
void degree_dist_free(degree_dist_t *dist);

/**
 * Compute the degree assortativity coefficient r.
 *
 * Assortativity measures the Pearson correlation of degrees between
 * neighboring vertices: r ? [-1, 1]. Positive r means high-degree
 * vertices connect to high-degree vertices (assortative); negative r
 * means high-degree connect to low-degree (disassortative).
 *
 * For G(n,p), r ? 0 as n ? ? (no degree correlation).
 *
 * Formula (Newman, 2002):
 *   r = [?_e k_u?k_v / m - (?_e (k_u+k_v)/(2m))?]
 *     / [?_e (k_u?+k_v?)/(2m) - (?_e (k_u+k_v)/(2m))?]
 *
 * @return Assortativity coefficient in [-1, 1].
 */
double er_assortativity(const erdos_renyi_graph_t *g);

/**
 * Print the degree distribution to stdout in table format.
 */
void er_print_degree_distribution(const degree_dist_t *dist);

/*
 * ==========================================================================
 * Connectivity and Resilience
 * ==========================================================================
 */

/**
 * Compute the edge connectivity (minimum cut size) using the
 * Stoer-Wagner minimum cut algorithm.
 *
 * For G(n,p), edge connectivity ? minimum degree with high probability
 * when p >> log n / n.
 *
 * @param g        Graph.
 * @return         Size of the minimum edge cut.
 *
 * Complexity: O(n^3) using Stoer-Wagner algorithm.
 */
int er_edge_connectivity(const erdos_renyi_graph_t *g);

/**
 * Compute vertex connectivity (minimum vertex cut size) using
 * Menger's theorem reduction to max flow.
 *
 * @return Size of the minimum vertex cut.
 */
int er_vertex_connectivity(const erdos_renyi_graph_t *g);

/**
 * Simulate random edge removal and track the fraction of vertices
 * in the largest component as edges are removed.
 *
 * This is a basic percolation experiment:
 * - Remove each edge independently with probability q
 * - Record the size of the largest remaining component
 *
 * @param g            Original graph.
 * @param q_step        Step size for removal probability (e.g., 0.05).
 * @param n_steps       Number of steps (plus the initial point).
 * @param largest_frac  Output array (length n_steps+1, caller frees).
 * @param q_values      Output array (length n_steps+1, caller frees).
 */
void er_percolation_removal(const erdos_renyi_graph_t *g, double q_step, int n_steps,
                            double **largest_frac, double **q_values);

/*
 * ==========================================================================
 * Triangle Counting
 * ==========================================================================
 */

/**
 * Count the number of triangles in the graph.
 *
 * In G(n,p), the expected number of triangles is
 *   E[#triangles] = C(n,3)?p?.
 *
 * Two methods are provided:
 *  - Exact: O(n^3) enumeration ? always correct
 *  - Node-iterator: O(n?d?) for sparse graphs ? more efficient
 *
 * @param g        Graph.
 * @param method   0 for exact O(n^3), 1 for node-iterator method.
 * @return         Total number of triangles.
 */
long long er_count_triangles(const erdos_renyi_graph_t *g, int method);

/**
 * Count the number of connected triples (paths of length 2).
 *
 * A connected triple centered at vertex i with neighbors j and k
 * is counted once. Total: ?_i C(k_i, 2).
 *
 * This is used in the denominator of the global clustering coefficient.
 */
long long er_count_triples(const erdos_renyi_graph_t *g);

#endif /* RANDOM_GRAPH_PROPERTIES_H */
