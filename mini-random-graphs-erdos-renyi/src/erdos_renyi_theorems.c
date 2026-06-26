/**
 * @file erdos_renyi_theorems.c
 * @brief Erd?s?R?nyi Theorems ? Threshold Functions, Phase Transitions,
 *        Asymptotic Analysis, and Probabilistic Method Utilities
 *
 * This file implements the mathematical core of Erd?s?R?nyi random graph
 * theory. Each function corresponds to a specific theorem or analytical
 * result from the literature.
 *
 * Key theorems implemented:
 *
 * 1. Connectivity threshold (Erd?s?R?nyi 1959):
 *    p_c = log(n) / n.
 *    P(connected) ? e^{-e^{-c}} when p = (log n + c)/n.
 *
 * 2. Giant component emergence (Erd?s?R?nyi 1960):
 *    The equation 1 - y = e^{-c?y} governs the giant component fraction y(c).
 *    Solved via Newton iteration.
 *
 * 3. Isolated vertex threshold:
 *    E[#isolated] = n?(1-p)^{n-1} ? e^{-c} at the connectivity threshold.
 *    The graph becomes connected when the last isolated vertex disappears.
 *
 * 4. Degree distribution: Binomial(n-1, p) ? Poisson(?) as n??.
 *
 * 5. Expected properties: triangles, clustering, diameter, path length.
 *
 * 6. Chernoff bound for edge count deviation.
 *
 * 7. Random graph process (evolution from empty to complete).
 *
 * 8. Susceptibility and critical phenomena.
 *
 * Reference: Erd?s & R?nyi (1959, 1960), Bollob?s (2001), Janson et al. (2000)
 * Reference: Alon & Spencer, "The Probabilistic Method" (4th ed., 2016)
 * Reference: Chung & Lu, "Complex Graphs and Networks" (2006)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "erdos_renyi.h"
#include "erdos_renyi_theorems.h"

/*
 * ==========================================================================
 * L4: Connectivity Threshold Theorem
 * ==========================================================================
 */

double er_connectivity_threshold(int n) {
    if (n <= 1) return 0.0;

    /*
     * Theorem (Erd?s?R?nyi 1959):
     * The sharp threshold for connectivity in G(n, p) is p_c = log(n) / n.
     *
     * More formally, let p = (log n + c(n))/n. Then:
     *   - If c(n) ? -?, lim_{n??} P(connected) = 0
     *   - If c(n) ? +?, lim_{n??} P(connected) = 1
     *   - If c(n) ? c (constant), lim_{n??} P(connected) = e^{-e^{-c}}
     *
     * The "double exponential" form arises because connectivity fails
     * primarily due to isolated vertices, and the number of isolated
     * vertices is asymptotically Poisson(e^{-c}).
     *
     * Knowledge point (L4): This is one of the most celebrated results
     * in random graph theory ? the discovery that connectivity undergoes
     * a sharp threshold.
     */
    return log((double)n) / n;
}

double er_connectivity_probability(int n, double p) {
    if (n <= 1) return 1.0;
    if (p <= 0.0) return (n == 1) ? 1.0 : 0.0;
    if (p >= 1.0) return 1.0;

    /*
     * P(connected) ? exp(-n?(1-p)^{n-1})
     *
     * This is derived from the Poisson approximation to the number
     * of isolated vertices. The dominant obstruction to connectivity
     * near the threshold is isolated vertices. Other obstructions
     * (small components) have lower probability.
     *
     * Proof sketch (Erd?s?R?nyi 1959): Show that a.a.s., if there
     * are no isolated vertices, then the graph is connected.
     * This is true because any smallest component other than isolated
     * vertices would need at least 2 vertices, and the expected number
     * of such components vanishes above the threshold.
     */
    double term = 1.0 - p;
    double exponent = -n * pow(term, n - 1);
    return exp(exponent);
}

double er_connectivity_parameter(int n, double p) {
    if (n <= 0) return 0.0;

    /*
     * c = n?p - log(n)
     *
     * When p = (log n + c)/n, the connectivity parameter is exactly c.
     * This reparameterization is central to understanding the
     * connectivity phase transition.
     *
     * Knowledge point (L2): The parameter c characterizes the regime:
     *   c < -3  ?  almost surely disconnected
     *   c > 3   ?  almost surely connected
     *   |c| ? 3 ?  critical regime (finite probability of either)
     */
    return n * p - log((double)n);
}

/*
 * ==========================================================================
 * Phase Identification
 * ==========================================================================
 */

er_phase_t er_phase_identify(int n, double p) {
    if (n <= 1) return PHASE_CONNECTED;
    if (p <= 0.0) return PHASE_SUBCRITICAL;
    if (p >= 1.0) return PHASE_DENSE;

    double lambda = n * p;
    double log_n = log((double)n);

    /* Dense regime: p = ?(1) ? graph is nearly complete */
    if (p > 0.5) {
        return PHASE_DENSE;
    }

    /* Connected regime: p > (log n + c)/n with c > 0 */
    if (lambda > log_n + 1.0) {
        return PHASE_CONNECTED;
    }

    /* Subcritical: c < 1 */
    if (lambda < 0.5) {
        return PHASE_SUBCRITICAL;
    }

    /* Supercritical: c > 1 */
    if (lambda > 1.5) {
        return PHASE_SUPERCRITICAL;
    }

    /* Critical regime: 0.5 ? ? ? 1.5 */
    return PHASE_CRITICAL;
}

/*
 * ==========================================================================
 * L4: Giant Component Theorem
 * ==========================================================================
 */

double er_giant_component_threshold(int n) {
    if (n <= 0) return 0.0;
    /*
     * p_g = 1/n
     *
     * Theorem (Erd?s?R?nyi 1960):
     * At p = c/n:
     *   c < 1 ? a.a.s. all components are O(log n)
     *   c = 1 ? largest component is ?(n^{2/3})
     *   c > 1 ? a.a.s. there exists a unique giant component of size ?(n)
     *
     * The giant component fraction y(c) is the unique positive solution
     * of 1 - y = e^{-c?y}, which arises from the survival probability
     * of a Galton-Watson branching process with Poisson(c) offspring
     * distribution.
     *
     * Knowledge point (L4): The giant component emergence at p = 1/n
     * is the most dramatic phase transition in random graphs. It is
     * analogous to percolation on the complete graph.
     */
    return 1.0 / n;
}

double er_giant_component_theory(double c) {
    /*
     * Solve 1 - y = e^{-c?y} for y(c).
     *
     * For c ? 1: y(c) = 0 (no giant component).
     * For c > 1: y(c) > 0 is the unique positive root.
     *
     * We use Newton's method:
     *   f(y) = 1 - y - e^{-c?y}
     *   f'(y) = -1 + c?e^{-c?y}
     *   y_{k+1} = y_k - f(y_k)/f'(y_k)
     *
     * Knowledge point (L5): Newton's method for solving transcendental
     * equations. The equation 1-y = e^{-c?y} cannot be solved in closed
     * form, but Newton iteration converges quadratically.
     */
    if (c <= 1.0) return 0.0;

    /* Initial guess: y ? 1 - 1/c (asymptotic for c ? 1+) */
    double y = 1.0 - 1.0 / c;
    if (y < 1e-6) y = 1e-6;

    for (int iter = 0; iter < 50; iter++) {
        double exp_cy = exp(-c * y);
        double f   = 1.0 - y - exp_cy;
        double fp  = -1.0 + c * exp_cy;

        if (fabs(fp) < 1e-15) break;

        double dy = f / fp;
        y -= dy;

        if (fabs(dy) < 1e-14) break;
    }

    /* Clamp to [0, 1) */
    if (y < 0.0) y = 0.0;
    if (y >= 1.0) y = 1.0 - 1e-10;

    return y;
}

/*
 * ==========================================================================
 * Phase Analysis
 * ==========================================================================
 */

phase_analysis_t *er_phase_analysis(const erdos_renyi_graph_t *g,
                                     phase_analysis_t *analysis) {
    if (!g) return NULL;

    phase_analysis_t *pa = analysis;
    if (!pa) {
        pa = (phase_analysis_t *)calloc(1, sizeof(phase_analysis_t));
        if (!pa) return NULL;
    }

    int n = g->n;
    double p = (g->p >= 0.0) ? g->p : (2.0 * g->m / (n * (n - 1.0)));

    pa->lambda = n * p;
    pa->phase = er_phase_identify(n, p);
    pa->isolated_expected = er_expected_isolated(n, p);
    pa->conn_prob_est = er_connectivity_probability(n, p);
    pa->expected_edges = p * n * (n - 1) / 2.0;

    /* Compute theoretical giant component fraction */
    if (pa->lambda > 1.0) {
        pa->giant_frac = er_giant_component_theory(pa->lambda);
    } else {
        pa->giant_frac = 0.0;
    }

    /* Count isolated vertices in the actual graph */
    erdos_renyi_graph_t *gm = (erdos_renyi_graph_t *)g;
    er_compute_degrees(gm);
    pa->n_isolated = 0;
    for (int i = 0; i < n; i++) {
        if (g->degree[i] == 0) pa->n_isolated++;
    }
    pa->has_isolated = (pa->n_isolated > 0);

    return pa;
}

void phase_analysis_free(phase_analysis_t *analysis) {
    free(analysis);
}

void er_print_phase_analysis(const phase_analysis_t *analysis) {
    if (!analysis) return;

    printf("=== Phase Transition Analysis ===\n");
    printf("? = n?p:                 %.4f\n", analysis->lambda);

    const char *phase_names[] = {
        "SUBCRITICAL (c<1)",
        "CRITICAL (c?1)",
        "SUPERCRITICAL (c>1)",
        "CONNECTED",
        "DENSE"
    };
    printf("Phase:                   %s\n", phase_names[analysis->phase]);
    printf("Giant component frac:    %.6f (theoretical)\n", analysis->giant_frac);
    printf("E[#isolated]:            %.6f\n", analysis->isolated_expected);
    printf("Actual #isolated:        %d\n", analysis->n_isolated);
    printf("Has isolated vertices:   %s\n", analysis->has_isolated ? "YES" : "NO");
    printf("P(connected), estimated: %.6f\n", analysis->conn_prob_est);
    printf("Expected edges, E[m]:    %.2f\n", analysis->expected_edges);
    printf("================================\n");
}

/*
 * ==========================================================================
 * Critical Window and Finite-Size Scaling
 * ==========================================================================
 */

void er_critical_window(double n, double lambda, double *scale, double *width) {
    (void)lambda;  /* lambda parameterizes position within critical window */
    /*
     * At the critical window p = 1/n + ??n^{-4/3}:
     *   - Component size scale: n^{2/3}
     *   - Window width: n^{-4/3}
     *
     * Reference: Aldous (1997), "Brownian excursions, critical random graphs
     * and the multiplicative coalescent", Ann. Probab. 25, 812-854.
     *
     * Knowledge point (L8): The critical window scaling is a universal
     * feature of the Erd?s?R?nyi phase transition. It connects random
     * graphs to continuum random trees and Brownian excursions.
     */
    if (n <= 0.0) {
        if (scale) *scale = 0.0;
        if (width) *width = 0.0;
        return;
    }

    if (scale) *scale = pow(n, 2.0 / 3.0);
    if (width) *width = pow(n, -4.0 / 3.0);
}

void er_component_size_distribution_theory(double c, int max_s, double *dist) {
    if (!dist || max_s < 1) return;

    /*
     * Subcritical (c < 1): P(|C(v)| = s) ~ A?s^{-3/2}?(c?e^{1-c})^{s-1}
     * Critical (c = 1):     P(|C(v)| = s) ~ A?s^{-3/2}
     *
     * This power-law tail at criticality is a hallmark of the phase
     * transition. The exponent 3/2 is universal and appears in the
     * size distribution of critical Galton-Watson trees.
     *
     * Reference: Janson, ?uczak, Ruci?ski, "Random Graphs" (2000), ?5.
     *
     * Knowledge point (L8): Power-law component size distribution at
     * criticality ? a key signature of continuous phase transitions.
     */
    double factor;
    if (c < 1.0) {
        factor = c * exp(1.0 - c);
        /* Normalization constant (approximate) */
    } else {
        factor = 1.0;
    }

    double A = 1.0 / (2.0 * sqrt(M_PI));  /* Approximate normalization for s^{-3/2} */

    double sum = 0.0;
    for (int s = 1; s <= max_s; s++) {
        dist[s] = A * pow((double)s, -1.5) * pow(factor, s - 1);
        sum += dist[s];
    }

    /* Normalize */
    if (sum > 0.0) {
        for (int s = 1; s <= max_s; s++) {
            dist[s] /= sum;
        }
    }
}

/*
 * ==========================================================================
 * L4: Isolated Vertices
 * ==========================================================================
 */

double er_expected_isolated(int n, double p) {
    if (n <= 0) return 0.0;
    if (p >= 1.0) return 0.0;
    if (p <= 0.0) return (double)n;

    /*
     * E[#isolated] = n ? (1-p)^{n-1}
     *
     * Each vertex i is isolated iff all n-1 possible edges from i
     * are absent. Since edges are independent in G(n,p), this
     * probability is (1-p)^{n-1}. By linearity of expectation,
     * the expected number is n times this probability.
     *
     * At p = (log n + c)/n:
     *   (1-p)^{n-1} ? e^{-(n-1)?p} ? e^{-log n - c} = e^{-c} / n
     *   ? E[#isolated] ? e^{-c}
     *
     * Knowledge point (L4): The expected number of isolated vertices
     * controls connectivity. The graph becomes connected precisely
     * when E[#isolated] ? 0.
     */
    return n * pow(1.0 - p, n - 1);
}

double er_no_isolated_probability(int n, double p) {
    /*
     * Using the Poisson approximation:
     * P(no isolated) ? exp(-E[#isolated])
     *
     * The number of isolated vertices is approximately Poisson
     * with mean n?(1-p)^{n-1}. This is exact in the limit n??
     * at the connectivity threshold.
     *
     * Knowledge point (L4): Poisson approximation for rare events.
     * Each vertex has a small probability of being isolated, but
     * there are n vertices ? a classic "law of small numbers" setting.
     */
    double expected = er_expected_isolated(n, p);
    return exp(-expected);
}

/*
 * ==========================================================================
 * Degree Distribution Theory
 * ==========================================================================
 */

void er_poisson_degree_distribution(double lambda, int kmax, double *pk) {
    if (!pk || kmax < 0) return;

    /*
     * P(k) = e^{-?} ? ?^k / k!
     *
     * For G(n,p) with n large and p small such that ? = n?p is constant,
     * the Binomial(n-1, p) degree distribution converges to Poisson(?).
     *
     * This is the defining characteristic of ER random graphs:
     * a homogeneous, light-tailed degree distribution.
     *
     * Knowledge point (L3): Poisson convergence of the ER degree
     * distribution ? one of the simplest examples of the Poisson
     * limit theorem for binomial distributions.
     */
    double e_minus_lambda = exp(-lambda);
    double lambda_pow = 1.0;  /* ?^k, starting at k=0 */
    double factorial = 1.0;   /* k!, starting at k=0 */

    pk[0] = e_minus_lambda;  /* k=0: e^{-?} ? 1 / 1 */

    for (int k = 1; k <= kmax; k++) {
        lambda_pow *= lambda;
        factorial *= k;
        pk[k] = e_minus_lambda * lambda_pow / factorial;
    }
}

void er_binomial_degree_distribution(int n_1, double p, int kmax, double *pk) {
    if (!pk || kmax < 0) return;

    /*
     * P(degree = k) = C(n-1, k) ? p^k ? (1-p)^{n-1-k}
     *
     * This is the exact degree distribution for G(n,p).
     * For large n, computing C(n-1, k) directly can overflow,
     * so we use a recurrence:
     *
     * P(k+1) = P(k) ? (n-1-k)/(k+1) ? p/(1-p)
     *
     * Knowledge point (L3): The exact binomial degree distribution
     * of G(n,p) nodes is crucial for small-n analysis and for
     * understanding the Poisson approximation error.
     */
    /* Compute P(0) = (1-p)^{n-1} */
    pk[0] = pow(1.0 - p, n_1);

    for (int k = 1; k <= kmax; k++) {
        if (p >= 1.0) {
            pk[k] = (k == n_1) ? 1.0 : 0.0;
        } else {
            pk[k] = pk[k-1] * (n_1 - k + 1.0) / k * p / (1.0 - p);
        }
    }
}

/*
 * ==========================================================================
 * Expected Graph Properties
 * ==========================================================================
 */

double er_expected_clustering(double p) {
    /*
     * For G(n,p): E[C] = p
     *
     * The clustering coefficient is the probability that two neighbors
     * of a vertex are connected. Since edges are independent, this is
     * simply p regardless of n.
     *
     * This is why ER graphs fail to model real social networks:
     * real networks have high clustering (C ~ 0.1-0.5) independent
     * of average degree, while ER graphs have C = p = ?k?/n ? 0.
     *
     * Knowledge point (L4): The expected clustering coefficient of
     * G(n,p) reveals a fundamental limitation: sparse ER graphs
     * have vanishing clustering, contradicting empirical observations.
     */
    return p;
}

double er_expected_triangles(int n, double p) {
    if (n < 3) return 0.0;

    /*
     * E[#triangles] = C(n, 3) ? p^3 = n?(n-1)?(n-2)?p^3 / 6
     *
     * Each triple of vertices forms a triangle iff all three edges
     * are present. There are C(n,3) triples, each with probability p^3.
     *
     * Knowledge point (L4): The expected number of triangles quantifies
     * the degree of transitivity in the random graph. It grows as n^3?p^3,
     * so for p = c/n, E[triangles] ? c^3/6 > 0.
     */
    return n * (n - 1.0) * (n - 2.0) * p * p * p / 6.0;
}

double er_expected_diameter(int n, double p) {
    if (n <= 1 || p <= 0.0) return (double)n;
    if (p >= 1.0) return 1.0;

    /*
     * Expected diameter ? log(n) / log(n?p)
     *
     * This formula holds when n?p >> log n (far above the connectivity
     * threshold). In this regime, the graph is a.a.s. connected with
     * diameter concentrated around this value.
     *
     * Reference: Bollob?s (2001), Theorem 10.10.
     * Reference: Chung & Lu (2001), "The diameter of sparse random graphs",
     *   Adv. Appl. Math. 26, 257-279.
     *
     * Knowledge point (L4): The logarithmic diameter scaling is the
     * small-world property ? any two vertices are connected by a path
     * of length O(log n).
     */
    double np = n * p;
    if (np <= 1.0) return (double)n;  /* Disconnected regime */
    return log((double)n) / log(np);
}

double er_expected_avg_path_length(int n, double p) {
    if (n <= 1 || p <= 0.0) return 0.0;
    if (p >= 1.0) return 1.0;

    /*
     * Expected average path length ? log(n) / log(n?p)
     *
     * This is the same asymptotic form as the diameter, reflecting
     * the strong concentration of path lengths in random graphs.
     *
     * Knowledge point (L4): The average path length provides a more
     * robust measure than diameter (which is sensitive to outliers).
     * In ER graphs, all typical path lengths are similar.
     */
    double np = n * p;
    if (np <= 1.0) return (double)(n - 1);
    return log((double)n) / log(np);
}

/*
 * ==========================================================================
 * Probabilistic Method Utilities
 * ==========================================================================
 */

long long er_binomial_coeff(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k == 0 || k == n) return 1;
    if (k > n - k) k = n - k;  /* Use symmetry for efficiency */

    /*
     * Compute C(n, k) iteratively:
     * C(n, k) = n/1 ? (n-1)/2 ? (n-2)/3 ? ... ? (n-k+1)/k
     *
     * This avoids computing large factorials directly and reduces
     * overflow risk for moderate n.
     *
     * Knowledge point (L3): Efficient binomial coefficient computation
     * using multiplicative recurrence ? essential for probabilistic
     * combinatorics.
     */
    long long result = 1;
    for (int i = 1; i <= k; i++) {
        if (result > LLONG_MAX / (n - k + i)) {
            return -1;  /* Overflow */
        }
        result = result * (n - k + i) / i;
    }
    return result;
}

double er_poisson_pmf(double lambda, int k) {
    if (k < 0) return 0.0;
    if (lambda <= 0.0) return (k == 0) ? 1.0 : 0.0;

    /*
     * Pois(?, k) = e^{-?} ? ?^k / k!
     *
     * Computed stably using logarithms for large k to avoid overflow.
     * For small k, direct computation is used.
     *
     * Knowledge point (L3): Poisson PMF ? the fundamental distribution
     * for counting rare independent events. Key to understanding
     * isolated vertices, small components, and degree distributions
     * in sparse random graphs.
     */
    if (k <= 20) {
        /* Direct computation */
        double result = exp(-lambda);
        for (int i = 1; i <= k; i++) {
            result *= lambda / i;
        }
        return result;
    } else {
        /* Logarithmic computation for stability */
        double log_p = -lambda + k * log(lambda);
        for (int i = 1; i <= k; i++) {
            log_p -= log((double)i);
        }
        return exp(log_p);
    }
}

double er_chernoff_bound(int N, double p, double epsilon) {
    if (N <= 0 || p <= 0.0 || p >= 1.0 || epsilon <= 0.0) return 1.0;

    /*
     * Chernoff bound for Binomial(N, p):
     * P(|X - Np| ? ??Np) ? 2?exp(-???Np / 3)
     *
     * where X ~ Binomial(N, p) is the number of successes.
     *
     * Applied to ER graphs: N = n(n-1)/2 (total possible edges),
     * X = m (actual number of edges). This bound shows that the edge
     * count concentrates sharply around its expectation.
     *
     * The Chernoff bound is exponentially tighter than Chebyshev's
     * inequality, providing sub-Gaussian tails.
     *
     * Reference: Alon & Spencer, "The Probabilistic Method" (2016), ?A.1.
     *
     * Knowledge point (L5): Chernoff bounds are the workhorse of
     * probabilistic combinatorics. They show that sums of independent
     * random variables concentrate exponentially around their mean.
     */
    double deviation = epsilon * epsilon * N * p / 3.0;
    double bound = 2.0 * exp(-deviation);
    return (bound < 1.0) ? bound : 1.0;
}

/*
 * ==========================================================================
 * L4: Expected Number of Small Subgraphs
 * ==========================================================================
 */

/**
 * Compute the expected number of k-cycles in G(n, p).
 *
 * E[C_k] = C(n, k) ? (k-1)!/2 ? p^k
 *
 * This is because there are C(n,k) ways to choose k vertices,
 * (k-1)!/2 distinct ways to arrange them in a cycle, and each
 * of the k edges must be present (probability p^k).
 */
double er_expected_k_cycles(int n, double p, int k) {
    if (n < k || p <= 0.0) return 0.0;

    /* C(n, k) ? p^k */
    double result = p;
    for (int i = 1; i < k; i++) {
        result *= p * (n - i) / i;
    }
    /* Multiply by (k-1)!/2 */
    double factorial_half = 0.5;
    for (int i = 2; i < k; i++) {
        factorial_half *= i;
    }
    result *= factorial_half;

    return result;
}

/*
 * ==========================================================================
 * Random Graph Process ? Complete Evolution
 * ==========================================================================
 */

/**
 * Union-Find (Disjoint Set Union) data structure for efficiently
 * tracking connected components as edges are added.
 */
typedef struct {
    int *parent;
    int *size;
    int  n;
} union_find_t;

static union_find_t *uf_create(int n) {
    union_find_t *uf = (union_find_t *)malloc(sizeof(union_find_t));
    if (!uf) return NULL;
    uf->n = n;
    uf->parent = (int *)malloc((size_t)n * sizeof(int));
    uf->size   = (int *)malloc((size_t)n * sizeof(int));
    if (!uf->parent || !uf->size) {
        free(uf->parent); free(uf->size); free(uf);
        return NULL;
    }
    for (int i = 0; i < n; i++) {
        uf->parent[i] = i;
        uf->size[i] = 1;
    }
    return uf;
}

static int uf_find(union_find_t *uf, int x) {
    /* Path compression */
    while (uf->parent[x] != x) {
        uf->parent[x] = uf->parent[uf->parent[x]];
        x = uf->parent[x];
    }
    return x;
}

static int uf_union(union_find_t *uf, int x, int y) {
    int rx = uf_find(uf, x);
    int ry = uf_find(uf, y);
    if (rx == ry) return uf->size[rx];

    /* Union by size */
    if (uf->size[rx] < uf->size[ry]) {
        int tmp = rx; rx = ry; ry = tmp;
    }
    uf->parent[ry] = rx;
    uf->size[rx] += uf->size[ry];
    return uf->size[rx];
}

static void uf_free(union_find_t *uf) {
    if (!uf) return;
    free(uf->parent);
    free(uf->size);
    free(uf);
}

int er_random_graph_process(int n, int **largest_sizes) {
    if (n <= 0 || !largest_sizes) return -1;

    int N = n * (n - 1) / 2;
    *largest_sizes = (int *)malloc(((size_t)N + 1) * sizeof(int));
    if (!*largest_sizes) return -1;

    /* Edge enumeration */
    int *edges_i = (int *)malloc((size_t)N * sizeof(int));
    int *edges_j = (int *)malloc((size_t)N * sizeof(int));
    if (!edges_i || !edges_j) {
        free(*largest_sizes); free(edges_i); free(edges_j);
        *largest_sizes = NULL;
        return -1;
    }

    int idx = 0;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            edges_i[idx] = i;
            edges_j[idx] = j;
            idx++;
        }
    }

    /* Fisher-Yates shuffle all edges */
    uint64_t state = (uint64_t)n * 0x9E3779B97F4A7C15ULL;
    for (int t = N - 1; t > 0; t--) {
        int r = (int)(((state >> 11) * 0x1.0p-53) * (t + 1));
        /* Simple LCG advance for the shuffle */
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        if (r > t) r = t;

        int tmp_i = edges_i[t]; edges_i[t] = edges_i[r]; edges_i[r] = tmp_i;
        int tmp_j = edges_j[t]; edges_j[t] = edges_j[r]; edges_j[r] = tmp_j;
    }

    /* Run the random graph process */
    union_find_t *uf = uf_create(n);
    if (!uf) {
        free(*largest_sizes); free(edges_i); free(edges_j);
        *largest_sizes = NULL;
        return -1;
    }

    (*largest_sizes)[0] = 1;  /* Empty graph: each vertex is its own component */

    int max_comp_size = 1;

    for (int m = 0; m < N; m++) {
        int new_size = uf_union(uf, edges_i[m], edges_j[m]);
        if (new_size > max_comp_size) {
            max_comp_size = new_size;
        }
        (*largest_sizes)[m + 1] = max_comp_size;
    }

    uf_free(uf);
    free(edges_i);
    free(edges_j);

    /*
     * Knowledge point (L8): The random graph process G?(n,m) reveals
     * the "double jump" discovered by Erd?s & R?nyi (1960):
     *
     *   m < n/2:        largest component O(log n)
     *   m ? n/2:        sudden jump to ?(n^{2/3}) ? the "critical window"
     *   n/2 < m < n?log n/2: rapid growth to ?(n)
     *   m > n?log n/2:  graph becomes connected
     *
     * The largest_component_size vs m curve traces out this evolution.
     */

    return 0;
}

/*
 * ==========================================================================
 * Susceptibility ? Divergence at the Phase Transition
 * ==========================================================================
 */

double er_susceptibility(double c) {
    /*
     * Susceptibility ?: the expected size of the component containing
     * a uniformly random vertex, excluding the giant component.
     *
     * In the subcritical regime (c < 1):
     *   ? = 1 / (1 - c)
     *
     * This diverges as c ? 1? because the component structure
     * approaches criticality. The divergence signals the phase
     * transition.
     *
     * In the supercritical regime (c > 1), ? is finite after
     * conditioning on not being in the giant component.
     *
     * Reference: Janson et al. (2000), ?5.6.
     *
     * Knowledge point (L8): Susceptibility is the "order parameter"
     * susceptibility of the random graph phase transition, analogous
     * to magnetic susceptibility in the Ising model.
     */
    if (c >= 1.0) {
        /* Supercritical: ? is finite after excluding the giant */
        double y = er_giant_component_theory(c);
        double lambda_eff = c * (1.0 - y);
        if (lambda_eff >= 1.0) lambda_eff = 0.999;
        return 1.0 / (1.0 - lambda_eff);
    } else {
        /* Subcritical: exact formula from branching process */
        if (c >= 0.999) c = 0.999;
        return 1.0 / (1.0 - c);
    }
}

/*
 * ==========================================================================
 * Finite-Size Scaling
 * ==========================================================================
 */

void er_finite_size_threshold(int n, double *p_eff, double *correction) {
    if (n <= 1) {
        if (p_eff) *p_eff = 0.0;
        if (correction) *correction = 0.0;
        return;
    }

    /*
     * The asymptotic threshold is p_c = log(n) / n.
     *
     * For finite n, the effective threshold includes a correction:
     *   p_eff = (log n + log log n + ?(n)) / n
     *
     * where ?(n) ? ? arbitrarily slowly.
     *
     * Reference: Bollob?s (2001), ?7.1.
     *
     * Knowledge point (L8): Finite-size corrections are crucial for
     * practical threshold estimation. The asymptotic formula predicts
     * connectivity with probability approaching 1 only when an additional
     * log log n term is included.
     */
    double log_n = log((double)n);
    double loglog_n = log(log_n);
    if (loglog_n < 0) loglog_n = 0;

    *p_eff = (log_n + loglog_n) / n;
    *correction = loglog_n / n;
}
