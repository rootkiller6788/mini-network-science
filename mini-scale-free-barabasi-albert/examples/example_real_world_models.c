/**
 * @file example_real_world_models.c
 * @brief Example: Generate real-world inspired network models and analyze
 *        their degree distributions.
 *
 * Demonstrates:
 *   - Citation network (Price's model, gamma = 2 + 1/m)
 *   - Protein-protein interaction network (duplication-divergence)
 *   - Internet AS-level topology
 *   - Social network (triadic closure)
 *   - Fitness model (Bianconi-Barabási)
 *
 * For each model, the degree distribution is fitted to a power law
 * and compared against the theoretical prediction.
 *
 * This shows how variations on the BA model capture different
 * real-world network phenomena.
 */

#include "scale_free.h"
#include "barabasi_albert.h"
#include "network_metrics.h"
#include "degree_distribution.h"
#include "network_growth.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static void analyze_network(const char *name, sf_graph_t *g,
                            double expected_gamma,
                            bool check_clustering) {
    printf("\n--- %s ---\n", name);
    if (!g) {
        printf("  FAILED: Null graph returned.\n");
        return;
    }

    printf("  Nodes: %d, Edges: %d\n", g->num_nodes, g->num_edges);
    printf("  Mean degree: %.3f\n",
           2.0 * (double)g->num_edges / (double)g->num_nodes);

    /* Degree distribution */
    sf_degree_dist_t dist;
    sf_compute_degree_distribution(g, &dist);
    printf("  Max degree: %d\n", dist.max_degree);

    /* Power-law fit */
    sf_powerlaw_fit_t fit;
    int32_t rc = sf_fit_powerlaw(g, &fit, 50);
    if (rc == 0) {
        printf("  Fitted gamma = %.3f (expected ≈ %.2f)\n",
               fit.exponent, expected_gamma);
        printf("  k_min = %.1f\n", fit.xmin);
        printf("  KS D = %.4f, p = %.3f\n", fit.ks_statistic, fit.p_value);
        printf("  Scale-free plausible: %s\n",
               fit.passes_test ? "YES" : "NO");
    } else {
        printf("  Power-law fitting failed.\n");
    }

    /* Heterogeneity */
    double kappa = dd_heterogeneity(g);
    printf("  Heterogeneity kappa = <k^2>/<k> = %.3f\n", kappa);

    /* Gini coefficient */
    double G = dd_gini_coefficient(g);
    printf("  Gini coefficient = %.4f\n", G);

    /* Moments */
    double mean, var, skew, kurt;
    dd_moments(g, &mean, &var, &skew, &kurt);
    printf("  Moments: mean=%.2f, var=%.2f, skew=%.2f, kurt=%.2f\n",
           mean, var, skew, kurt);

    /* Clustering (optional) */
    if (check_clustering) {
        double c_trans;
        double C = nm_global_clustering(g, &c_trans);
        printf("  Clustering: C_avg=%.4f, C_trans=%.4f\n", C, c_trans);
    }

    /* Assortativity */
    double r = nm_assortativity(g);
    printf("  Assortativity: r = %.4f\n", r);

    /* PageRank concentration */
    double *pr = (double *)malloc(g->num_nodes * sizeof(double));
    if (pr) {
        nm_pagerank(g, 0.85, 1e-4, 50, pr);
        /* top-5 PageRank nodes */
        double top5_sum = 0.0;
        for (int32_t i = 0; i < g->num_nodes; i++) {
            /* simple max-5 tracking */
            int32_t pos = 0;
            for (int32_t j = 0; j < g->num_nodes; j++)
                if (pr[j] > pr[i]) pos++;
            if (pos < 5) top5_sum += pr[i];
        }
        top5_sum /= 5.0;
        /* PageRank should concentrate on hubs */
        printf("  PageRank top-5 avg: %.6f (uniform=%.6f)\n",
               top5_sum, 1.0 / (double)g->num_nodes);
        free(pr);
    }

    sf_degree_dist_free(&dist);
}

int main(void) {
    printf("══════════════════════════════════════════════\n");
    printf("  Real-World Network Models Comparison\n");
    printf("══════════════════════════════════════════════\n\n");

    int32_t N = 300;

    /* --- 1. Classic BA (baseline) --- */
    printf("══════════ 1. Classic BA Model (Baseline) ══════════\n");
    ba_params_t ba = { .m0 = 5, .m = 3, .N = N, .seed = 123 };
    sf_graph_t *g_ba = ba_generate(&ba);
    analyze_network("Classic BA (gamma=3)", g_ba, 3.0, true);

    /* --- 2. Citation Network (Price's Model) --- */
    printf("\n══════════ 2. Citation Network (Price 1976) ══════════\n");
    printf("Price's model: P(k) ~ k^(-gamma), gamma = 2 + 1/m\n");
    printf("With m=3: expected gamma = 2.333\n");
    sf_graph_t *g_citation = ng_citation_network(N, 3, 456);
    analyze_network("Citation (gamma≈2.33)", g_citation, 2.33, false);

    /* --- 3. PPI Network (Duplication-Divergence) --- */
    printf("\n══════════ 3. PPI Network (Vázquez 2003) ══════════\n");
    printf("Duplication-divergence: p_retain=0.4, m_new=2\n");
    sf_graph_t *g_ppi = ng_ppi_network(N, 0.4, 2, 789);
    analyze_network("PPI (gamma≈2.5)", g_ppi, 2.5, true);

    /* --- 4. Internet AS Topology --- */
    printf("\n══════════ 4. Internet AS Topology ══════════\n");
    printf("Internet model: m=3 provider + m/2 peer links\n");
    sf_graph_t *g_internet = ng_internet_topology(N, 3, 101112);
    analyze_network("Internet AS (gamma≈2.2)", g_internet, 2.2, false);

    /* --- 5. Social Network (Triadic Closure) --- */
    printf("\n══════════ 5. Social Network (Triadic Closure) ══════════\n");
    printf("Triadic closure: p_triadic=0.4, m=3\n");
    sf_graph_t *g_social = ng_social_network(N, 3, 0.4, 131415);
    analyze_network("Social (high clustering)", g_social, 3.0, true);

    /* --- 6. Nonlinear BA (sub-linear) --- */
    printf("\n══════════ 6. Nonlinear BA (alpha=0.5, sub-linear) ══════════\n");
    printf("Sub-linear preferential attachment: Pi ~ ki^alpha\n");
    printf("alpha < 1 → stretched exponential distribution\n");
    ba_extended_params_t ext_nl = {
        .variant = BA_NONLINEAR, .alpha = 0.5,
        .A = 0.0, .aging_rate = 0.0, .fitness = NULL
    };
    sf_graph_t *g_nl = ba_generate_extended(&ba, &ext_nl);
    analyze_network("Nonlinear BA (stretched exp)", g_nl, 4.0, false);

    /* --- 7. Fitness Model --- */
    printf("\n══════════ 7. Fitness Model (Bianconi-Barabási 2001) ══════════\n");
    printf("Fitness model: Pi ∝ eta_i * ki, eta ~ Uniform(0.5, 1.5)\n");
    ba_extended_params_t ext_fit = {
        .variant = BA_FITNESS, .alpha = 0.0,
        .A = 0.0, .aging_rate = 0.0, .fitness = NULL
    };
    sf_graph_t *g_fit = ba_generate_extended(&ba, &ext_fit);
    analyze_network("Fitness model", g_fit, 3.0, false);

    /* --- 8. Initial Attractiveness Model --- */
    printf("\n══════════ 8. Initial Attractiveness (A=3) ══════════\n");
    printf("Pi ∝ ki + A, with A=3 (reduces first-mover advantage)\n");
    ba_extended_params_t ext_ia = {
        .variant = BA_INITIAL_ATTRACTIVE, .alpha = 0.0,
        .A = 3.0, .aging_rate = 0.0, .fitness = NULL
    };
    sf_graph_t *g_ia = ba_generate_extended(&ba, &ext_ia);
    analyze_network("Initial Attractiveness (A=3)", g_ia, 3.0, false);

    /* --- Summary Table --- */
    printf("\n══════════════════════════════════════════════\n");
    printf("  Model Comparison Summary\n");
    printf("══════════════════════════════════════════════\n");
    printf("  %-25s  %8s  %8s\n", "Model", "gamma", "kappa");
    printf("  %-25s  %8s  %8s\n", "-------------------------", "--------", "--------");

    sf_graph_t *graphs[] = {g_ba, g_citation, g_ppi, g_internet,
                            g_social, g_nl, g_fit, g_ia};
    const char *names[] = {
        "Classic BA", "Citation (Price)", "PPI (Dup-Div)",
        "Internet AS", "Social (Triadic)", "Nonlinear BA",
        "Fitness Model", "Init-Attractive"
    };

    for (int32_t i = 0; i < 8 && graphs[i]; i++) {
        sf_powerlaw_fit_t f;
        sf_fit_powerlaw(graphs[i], &f, 0);
        double k = dd_heterogeneity(graphs[i]);
        printf("  %-25s  %8.3f  %8.2f\n", names[i], f.exponent, k);
    }

    /* --- Cleanup --- */
    sf_graph_free(g_ba);
    sf_graph_free(g_citation);
    sf_graph_free(g_ppi);
    sf_graph_free(g_internet);
    sf_graph_free(g_social);
    sf_graph_free(g_nl);
    sf_graph_free(g_fit);
    sf_graph_free(g_ia);

    printf("\n══════════════════════════════════════════════\n");
    printf("  All models analyzed and compared.\n");
    printf("══════════════════════════════════════════════\n");

    return 0;
}
