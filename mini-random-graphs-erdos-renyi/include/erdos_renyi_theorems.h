/**
 * @file erdos_renyi_theorems.h
 * @brief Erd?s?R?nyi Theorems ? Threshold Functions, Phase Transitions, and
 *        Asymptotic Analysis
 *
 * This header provides the API for the mathematical analysis of Erd?s?R?nyi
 * random graph models, implementing key theorems:
 *
 * 1. Connectivity threshold theorem (Erd?s?R?nyi 1959):
 *    p = (log n + c)/n ? P(connected) ? e^{-e^{-c}}
 *
 * 2. Giant component emergence (Erd?s?R?nyi 1960):
 *    p = c/n: c < 1 ? largest component O(log n)
 *             c > 1 ? unique giant component of size ?(n)
 *             c = 1 ? largest component ~ n^{2/3}
 *
 * 3. Expected degree convergence:
 *    Binomial(n-1, p) ? Poisson(np) as n ? ?
 *
 * 4. Isolated vertex threshold:
 *    Last isolated vertex disappears at p ~ log n / n
 *
 * Reference: Erd?s & R?nyi, Publ. Math. Debrecen 6, 290-297 (1959)
 * Reference: Erd?s & R?nyi, Publ. Math. Inst. Hung. Acad. Sci. 5, 17-61 (1960)
 * Reference: Bollob?s, "Random Graphs" (2nd ed., 2001), Cambridge
 * Reference: Alon & Spencer, "The Probabilistic Method" (4th ed., 2016), Wiley
 *
 * Curriculum Mapping:
 *  MIT 18.226: Probabilistic Method ? threshold functions, random graphs
 *  Stanford CS265: Randomized Algorithms ? phase transitions
 *  Cambridge Part III: Random Graphs ? complete threshold theory
 *  Oxford: Advanced Combinatorics ? Erd?s?R?nyi evolution
 *  ETH 401-4601: Randomized Algorithms & Probabilistic Methods
 *
 * Knowledge Coverage:
 *  L4 Fundamental Laws: connectivity threshold, giant component, isolated vertices
 *  L8 Advanced Topics: critical window scaling, phase transition universality
 */

#ifndef ERDOS_RENYI_THEOREMS_H
#define ERDOS_RENYI_THEOREMS_H

#include "erdos_renyi.h"

/*
 * ==========================================================================
 * L4: Threshold Functions
 * ==========================================================================
 */

/**
 * Compute the critical edge probability for connectivity.
 *
 * The sharp connectivity threshold is p_c = log(n) / n.
 * More precisely, if p = (log n + c(n))/n:
 *   - If c(n) ?  -?, then a.a.s. G is disconnected.
 *   - If c(n) ?  +?, then a.a.s. G is connected.
 *   - If c(n) ?  c (constant), then P(connected) ? e^{-e^{-c}}.
 *
 * @param n    Number of vertices.
 * @return     p_critical = log(n)/n.
 */
double er_connectivity_threshold(int n);

/**
 * Estimate the probability that G(n,p) is connected using the
 * double-exponential formula.
 *
 * P(connected) ? exp(-n?(1-p)^{n-1})
 *
 * This follows from the fact that connectivity is equivalent to
 * the absence of isolated vertices with high probability (when
 * p is above the threshold).
 *
 * @param n    Number of vertices.
 * @param p    Edge probability.
 * @return     Estimated connectivity probability in [0, 1].
 */
double er_connectivity_probability(int n, double p);

/**
 * Compute the parameter c such that p = (log n + c)/n.
 *
 * This parameter governs the connectivity transition:
 *   c << 0 ? disconnected
 *   c >> 0 ? connected
 *   c ? 0 ? critical regime
 *
 * @param n    Number of vertices.
 * @param p    Edge probability.
 * @return     c = n?p - log(n)
 */
double er_connectivity_parameter(int n, double p);

/*
 * ==========================================================================
 * Giant Component Analysis
 * ==========================================================================
 */

/**
 * Compute the theoretical giant component fraction y(c) for G(n, p=c/n).
 *
 * y(c) is the unique positive solution of the implicit equation:
 *   1 - y = e^{-c?y}
 *
 * This equation arises from the Galton-Watson branching process
 * approximation of component exploration.
 *
 * Properties:
 *   c ? 1 ? y(c) = 0 (no giant component)
 *   c > 1 ? y(c) > 0 (giant component emerges)
 *   c ? ? ? y(c) ? 1
 *
 * @param c    Parameter c = n?p (expected average degree).
 * @return     y(c) ? [0, 1), the giant component fraction.
 *
 * Complexity: O(log(1/?)) using Newton's method.
 */
double er_giant_component_theory(double c);

/**
 * Compute the giant component emergence threshold.
 * p_g = 1/n is the critical value.
 *
 * @param n    Number of vertices.
 * @return     1.0 / n.
 */
double er_giant_component_threshold(int n);

/**
 * Determine the phase regime of a G(n,p) graph analytically
 * (without generating the graph).
 *
 * @param n    Number of vertices.
 * @param p    Edge probability.
 * @return     Phase regime.
 */
er_phase_t er_phase_identify(int n, double p);

/**
 * Perform a complete phase transition analysis on an existing graph.
 *
 * Computes all the diagnostic quantities: expected isolated vertices,
 * connectivity probability, giant component size, and identifies the
 * phase regime the graph is in.
 *
 * @param g        Graph to analyze.
 * @param analysis Pre-allocated phase_analysis_t (or NULL to allocate).
 * @return         Phase analysis (caller must free via phase_analysis_free).
 */
phase_analysis_t *er_phase_analysis(const erdos_renyi_graph_t *g,
                                     phase_analysis_t *analysis);

/**
 * Free a phase_analysis_t structure.
 */
void phase_analysis_free(phase_analysis_t *analysis);

/**
 * Print a phase analysis report.
 */
void er_print_phase_analysis(const phase_analysis_t *analysis);

/*
 * ==========================================================================
 * Critical Window and Finite-Size Scaling
 * ==========================================================================
 */

/**
 * Compute the critical scaling exponent for component sizes.
 *
 * In the critical window p = 1/n + ??n^{-4/3}, the largest component
 * size scales as n^{2/3} and follows a universal distribution
 * (Aldous, 1997).
 *
 * This function computes the scaling factors for finite-size analysis.
 *
 * @param n         Number of vertices.
 * @param lambda    Critical window parameter.
 * @param scale     Output: n^{2/3} scaling factor for component sizes.
 * @param width     Output: n^{-4/3} window width.
 */
void er_critical_window(double n, double lambda, double *scale, double *width);

/**
 * Compute the expected component size distribution near criticality
 * using the branching process approximation.
 *
 * For subcritical (c < 1):  P(|C(v)| = s) ~ const ? s^{-3/2} ? (c e^{-c})^{s-1}
 * For critical (c = 1):     P(|C(v)| = s) ~ const ? s^{-3/2}
 *
 * @param c            n?p (expected mean degree).
 * @param max_s        Maximum component size to compute.
 * @param dist         Output: dist[s] = P(|C(v)| = s) for s = 1..max_s
 *                     (caller allocates length max_s+1).
 */
void er_component_size_distribution_theory(double c, int max_s, double *dist);

/*
 * ==========================================================================
 * L4: Isolated Vertices and Connectivity
 * ==========================================================================
 */

/**
 * Compute the expected number of isolated vertices analytically.
 *
 * E[#isolated] = n ? (1-p)^{n-1}
 *
 * This is a key quantity because connectivity is equivalent to
 * the absence of isolated vertices near the threshold.
 *
 * At p = (log n + c)/n, the expected number ? e^{-c}.
 *
 * @param n    Number of vertices.
 * @param p    Edge probability.
 * @return     Expected number of isolated vertices.
 */
double er_expected_isolated(int n, double p);

/**
 * Compute the probability that no isolated vertices exist.
 *
 * Using the Poisson approximation:
 *   P(no isolated) ? exp(-E[#isolated]) = exp(-n?(1-p)^{n-1})
 *
 * @param n    Number of vertices.
 * @param p    Edge probability.
 * @return     Probability in [0, 1].
 */
double er_no_isolated_probability(int n, double p);

/*
 * ==========================================================================
 * Degree Distribution Theory
 * ==========================================================================
 */

/**
 * Compute the Poisson approximation to the degree distribution.
 *
 * For G(n,p) with ? = (n-1)?p, the probability that a vertex has
 * degree exactly k is approximately:
 *   P(k) ? e^{-?} ? ?^k / k!
 *
 * @param lambda    Expected degree ? = (n-1)?p.
 * @param kmax      Maximum degree to compute.
 * @param pk        Output: pk[k] = Poisson probability (caller allocates kmax+1).
 */
void er_poisson_degree_distribution(double lambda, int kmax, double *pk);

/**
 * Compute the exact Binomial degree distribution for G(n,p).
 *
 * P(degree = k) = C(n-1, k) ? p^k ? (1-p)^{n-1-k}
 *
 * @param n_1       n-1 (number of other vertices).
 * @param p         Edge probability.
 * @param kmax      Maximum degree to compute.
 * @param pk        Output: pk[k] = Binomial probability (caller allocates kmax+1).
 */
void er_binomial_degree_distribution(int n_1, double p, int kmax, double *pk);

/*
 * ==========================================================================
 * L4: Expected Graph Properties
 * ==========================================================================
 */

/**
 * Compute the theoretical expected clustering coefficient.
 *
 * For G(n,p): E[C] = p
 * This is because each edge is present independently with probability p,
 * so the probability that all three edges of a triangle are present is p^3,
 * but the conditional probability that two neighbors are connected is p.
 *
 * @param p    Edge probability.
 * @return     Expected clustering coefficient (= p).
 */
double er_expected_clustering(double p);

/**
 * Compute the expected number of triangles in G(n,p).
 *
 * E[#triangles] = C(n, 3) ? p^3 = n?(n-1)?(n-2)?p^3 / 6
 *
 * @param n    Number of vertices.
 * @param p    Edge probability.
 * @return     Expected number of triangles.
 */
double er_expected_triangles(int n, double p);

/**
 * Compute the expected diameter approximation.
 *
 * For connected ER graphs with average degree ?k? = np:
 *   diameter ? log(n) / log(np)
 *
 * This formula holds when np >> log n (far above the connectivity threshold).
 *
 * @param n    Number of vertices.
 * @param p    Edge probability.
 * @return     Estimated diameter.
 */
double er_expected_diameter(int n, double p);

/**
 * Compute the theoretical expected average path length.
 *
 * ? ? log(n) / log(np)   (Newman, 2018, ?12.7)
 *
 * @param n    Number of vertices.
 * @param p    Edge probability.
 * @return     Estimated average path length.
 */
double er_expected_avg_path_length(int n, double p);

/*
 * ==========================================================================
 * Probabilistic Method Utilities
 * ==========================================================================
 */

/**
 * Compute binomial coefficient C(n, k) using iterative multiplication
 * to avoid overflow for moderate n.
 *
 * @return C(n, k), or -1 on overflow.
 */
long long er_binomial_coeff(int n, int k);

/**
 * Compute the Poisson probability mass function.
 *   Pois(?, k) = e^{-?} ? ?^k / k!
 */
double er_poisson_pmf(double lambda, int k);

/**
 * Apply the Chernoff bound to bound the deviation of edge count
 * from its expectation.
 *
 * For G(n,p), m = number of edges ~ Binomial(N, p) where N = n(n-1)/2.
 *   P(|m - Np| ? ??Np) ? 2?exp(-???Np / 3)
 *
 * @param N         Number of trials (total possible edges).
 * @param p         Success probability.
 * @param epsilon   Relative deviation.
 * @return          Upper bound on P(|m/N - p| ? ?p).
 */
double er_chernoff_bound(int N, double p, double epsilon);

/*
 * ==========================================================================
 * L8: Advanced Phase Transition Analysis
 * ==========================================================================
 */

/**
 * Simulate the random graph evolution process.
 *
 * Starting from an empty graph on n vertices, edges are added one at a time
 * in random order (the "random graph process" G?(n,m)). At each step,
 * the size of the largest component is recorded.
 *
 * This reveals the "double jump" phenomenon:
 *   - For m < n/2: largest component O(log n)
 *   - Around m = n/2: sudden jump to ?(n^{2/3})
 *   - For m > n/2: rapid growth to ?(n)
 *
 * @param n              Number of vertices.
 * @param largest_sizes  Output: array of size n(n-1)/2+1 (caller frees).
 *                       largest_sizes[k] = size of largest component with k edges.
 * @return               0 on success.
 *
 * Complexity: O(n?) ? too expensive for large n; use for n ? 200.
 */
int er_random_graph_process(int n, int **largest_sizes);

/**
 * Compute the susceptibility ? ? the expected size of the component
 * containing a random vertex (excluding the giant component).
 *
 * In the subcritical regime:
 *   ? = 1 / (1 - c)   for c < 1
 *
 * This diverges as c ? 1?, signaling the phase transition.
 *
 * @param c    n?p (expected mean degree).
 * @return     Susceptibility ?.
 */
double er_susceptibility(double c);

/**
 * Analyze finite-size effects on the connectivity threshold.
 *
 * For finite n, the effective threshold p_eff differs from the
 * asymptotic p_c = log(n)/n by a correction of order O(1/n).
 *
 * @param n          Number of vertices.
 * @param p_eff      Output: effective threshold.
 * @param correction  Output: correction term.
 */
void er_finite_size_threshold(int n, double *p_eff, double *correction);

#endif /* ERDOS_RENYI_THEOREMS_H */
