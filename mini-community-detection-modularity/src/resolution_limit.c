/**
 * @file resolution_limit.c
 * @brief Resolution limit analysis, multi-resolution detection, quality metrics.
 *
 * Implements:
 *   L4: Fortunato-Barthelemy resolution limit theorem
 *   L7: Multi-resolution community structure, statistical validation
 *   L8: Gap statistic, surprise metric
 *   L9: Dynamic community tracking, core-periphery scores
 *
 * References:
 *   - Fortunato & Barthelemy (2007). PNAS, 104(1), 36-41.
 *   - Arenas, Fernandez, Gomez (2008). NJP, 10, 053039.
 *   - Reichardt & Bornholdt (2006). PRE, 74, 016110.
 *   - Aldecoa & Marin (2011). PLoS ONE, 6(9), e24188.
 */

#include "resolution_limit.h"
#include "community_algo.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned int _prng_seed = 42;
static void _prng_srand(unsigned int s) { _prng_seed = s; }
static unsigned int _prng_rand(void) { _prng_seed = _prng_seed * 1664525U + 1013904223U; return _prng_seed; }
static double _prng_uniform(void) { return (double)(_prng_rand() & 0x7FFFFFFFU) / 2147483648.0; }

double res_fortunato_bound(const NetworkGraph *g) {
    if (!g || g->edge_count == 0) return 0.0;
    double m2 = g->total_weight / 2.0;
    return sqrt(m2);
}

bool res_would_merge(const NetworkGraph *g, const Community *a,
                      const Community *b) {
    if (!g || !a || !b) return false;
    double l_ab = 0.0;
    for (int32_t i = 0; i < a->size; i++) {
        int32_t u = a->members[i];
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            for (int32_t j = 0; j < b->size; j++) {
                if (b->members[j] == v) {
                    l_ab += g->adj.edges[idx].weight;
                    break;
                }
            }
        }
    }
    l_ab /= 2.0;
    double k_a = 0.0, k_b = 0.0;
    for (int32_t i = 0; i < a->size; i++) k_a += g->weighted_degree[a->members[i]];
    for (int32_t i = 0; i < b->size; i++) k_b += g->weighted_degree[b->members[i]];
    double twom = g->total_weight;
    double threshold = sqrt(twom) * (k_a * k_b / twom);
    return l_ab > threshold;
}

int32_t res_find_risk_pairs(const NetworkGraph *g, const Partition *p,
                             int32_t *risk_pairs, int32_t max_pairs) {
    if (!g || !p || !risk_pairs) return 0;
    int32_t count = 0;
    int32_t k = p->community_count;
    for (int32_t c1 = 0; c1 < k && count < max_pairs; c1++) {
        Community comm1;
        comm1.size = 0;
        for (int32_t u = 0; u < g->node_count; u++)
            if (p->assignment[u] == c1 && comm1.size < NET_MAX_NODES)
                comm1.members[comm1.size++] = u;
        for (int32_t c2 = c1 + 1; c2 < k && count < max_pairs; c2++) {
            Community comm2;
            comm2.size = 0;
            for (int32_t u = 0; u < g->node_count; u++)
                if (p->assignment[u] == c2 && comm2.size < NET_MAX_NODES)
                    comm2.members[comm2.size++] = u;
            if (res_would_merge(g, &comm1, &comm2)) {
                risk_pairs[2 * count] = c1;
                risk_pairs[2 * count + 1] = c2;
                count++;
            }
        }
    }
    return count;
}

double res_effective_threshold(const NetworkGraph *g, double gamma) {
    if (!g) return 0.0;
    double m = (double)g->edge_count;
    return sqrt(gamma * m / 2.0);
}

double res_optimal_gamma(const NetworkGraph *g, double gamma_min,
                          double gamma_max, int32_t n_trials,
                          int32_t *stable_counts) {
    if (!g || n_trials < 1) return 1.0;
    double best_gamma = 1.0;
    int32_t max_stable = 0;
    double step = (n_trials > 1) ? (gamma_max - gamma_min) / (n_trials - 1) : 0.0;
    for (int32_t t = 0; t < n_trials; t++) {
        double gamma1 = gamma_min + t * step;
        double gamma2 = gamma1 + step * 0.1;
        Partition *p1 = algo_louvain(g, gamma1);
        Partition *p2 = algo_louvain(g, gamma2);
        if (!p1 || !p2) {
            part_free(p1); part_free(p2);
            if (stable_counts) stable_counts[t] = 0;
            continue;
        }
        double nmi = mod_nmi(p1, p2, g->node_count);
        int32_t stable = (int32_t)(nmi * (p1->community_count + p2->community_count) / 2.0);
        if (stable_counts) stable_counts[t] = stable;
        if (stable > max_stable) { max_stable = stable; best_gamma = gamma1; }
        part_free(p1); part_free(p2);
    }
    return best_gamma;
}

NetworkGraph *res_add_self_loops(const NetworkGraph *g, double r) {
    if (!g) return NULL;
    NetworkGraph *wg = net_copy(g);
    if (!wg) return NULL;
    for (int32_t u = 0; u < wg->node_count; u++) {
        if (wg->adj.edge_count + 2 <= NET_MAX_EDGES) {
            EdgeEntry *e = &wg->adj.edges[wg->adj.edge_count];
            e->target = u; e->weight = r; e->next = wg->adj.head[u];
            wg->adj.head[u] = wg->adj.edge_count;
            wg->adj.edge_count++;
            wg->weighted_degree[u] += r;
            wg->total_weight += 2.0 * r;
        }
    }
    return wg;
}

Partition *res_detect_at_resolution(const NetworkGraph *g, double r) {
    if (!g) return NULL;
    double gamma = 1.0 / (1.0 + r);
    return algo_louvain(g, gamma);
}

Dendrogram *res_multiscale_tree(const NetworkGraph *g,
                                 double gamma_min, double gamma_max,
                                 int32_t n_levels) {
    if (!g || n_levels < 1) return NULL;
    Dendrogram *tree = (Dendrogram *)calloc(1, sizeof(Dendrogram));
    if (!tree) return NULL;
    int32_t n = g->node_count;
    for (int32_t i = 0; i < n; i++) {
        tree->nodes[i].left = -1; tree->nodes[i].right = -1; tree->nodes[i].parent = -1;
        tree->nodes[i].height = 0.0; tree->nodes[i].leaf_count = 1;
        tree->nodes[i].comm.id = i; tree->nodes[i].comm.size = 1;
        tree->nodes[i].comm.members[0] = i;
    }
    tree->node_count = n; tree->leaf_count = n;
    double log_min = log10(gamma_min);
    double log_max = log10(gamma_max);
    double step = (n_levels > 1) ? (log_max - log_min) / (n_levels - 1) : 0.0;
    for (int32_t lvl = 0; lvl < n_levels; lvl++) {
        double gamma = pow(10.0, log_min + lvl * step);
        Partition *p = algo_louvain(g, gamma);
        if (p) {
            tree->nodes[n + lvl].height = gamma;
            tree->nodes[n + lvl].comm.size = p->community_count;
            part_free(p);
        }
    }
    return tree;
}

double res_conductance(const NetworkGraph *g, const Community *c) {
    if (!g || !c || c->size == 0) return 1.0;
    double external = 0.0, vol_c = 0.0;
    for (int32_t i = 0; i < c->size; i++) {
        int32_t u = c->members[i];
        vol_c += g->weighted_degree[u];
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            bool in_c = false;
            for (int32_t j = 0; j < c->size; j++)
                if (c->members[j] == v) { in_c = true; break; }
            if (!in_c) external += g->adj.edges[idx].weight;
        }
    }
    external /= 2.0;
    double denom = vol_c < (g->total_weight - vol_c) ? vol_c : (g->total_weight - vol_c);
    if (denom < 1e-15) return 1.0;
    return external / denom;
}

double res_expansion(const NetworkGraph *g, const Community *c) {
    if (!g || !c || c->size == 0) return 0.0;
    double external = 0.0;
    for (int32_t i = 0; i < c->size; i++) {
        int32_t u = c->members[i];
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            bool in_c = false;
            for (int32_t j = 0; j < c->size; j++)
                if (c->members[j] == v) { in_c = true; break; }
            if (!in_c) external += g->adj.edges[idx].weight;
        }
    }
    external /= 2.0;
    return external / c->size;
}

double res_internal_density(const NetworkGraph *g, const Community *c) {
    if (!g || !c || c->size < 2) return 1.0;
    double internal = 0.0;
    for (int32_t i = 0; i < c->size; i++) {
        int32_t u = c->members[i];
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            for (int32_t j = 0; j < c->size; j++)
                if (c->members[j] == v) { internal += g->adj.edges[idx].weight; break; }
        }
    }
    internal /= 2.0;
    int32_t sz = c->size;
    double max_edges = (double)sz * (sz - 1) / 2.0;
    if (max_edges < 1e-15) return 0.0;
    return internal / max_edges;
}

double res_separability(const NetworkGraph *g, const Community *c) {
    if (!g || !c || c->size == 0) return 0.0;
    double int_per_node = 0.0, ext_per_node = 0.0;
    for (int32_t i = 0; i < c->size; i++) {
        int32_t u = c->members[i];
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            bool in_c = false;
            for (int32_t j = 0; j < c->size; j++)
                if (c->members[j] == v) { in_c = true; break; }
            if (in_c) int_per_node += g->adj.edges[idx].weight;
            else ext_per_node += g->adj.edges[idx].weight;
        }
    }
    if (ext_per_node < 1e-15) return 1e6;
    return int_per_node / ext_per_node;
}

double res_triangle_participation(const NetworkGraph *g, const Community *c) {
    if (!g || !c || c->size < 3) return 0.0;
    int32_t triangles = 0, possible = 0;
    for (int32_t i = 0; i < c->size; i++) {
        int32_t u = c->members[i];
        for (int32_t j = i + 1; j < c->size; j++) {
            int32_t v = c->members[j];
            if (net_has_edge(g, u, v)) {
                for (int32_t k = j + 1; k < c->size; k++) {
                    int32_t w = c->members[k];
                    if (net_has_edge(g, u, w) && net_has_edge(g, v, w))
                        triangles++;
                }
            }
        }
    }
    int32_t sz = c->size;
    possible = sz * (sz - 1) * (sz - 2) / 6;
    if (possible == 0) return 0.0;
    return (double)triangles / (double)possible;
}

double res_community_significance(const NetworkGraph *g, const Community *c,
                                   int32_t n_randoms) {
    if (!g || !c || n_randoms < 1) return 0.0;
    double e_cc = 0.0;
    for (int32_t i = 0; i < c->size; i++) {
        int32_t u = c->members[i];
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            for (int32_t j = 0; j < c->size; j++)
                if (c->members[j] == v) { e_cc += g->adj.edges[idx].weight; break; }
        }
    }
    e_cc /= 2.0;
    double k_c = 0.0;
    for (int32_t i = 0; i < c->size; i++) k_c += g->weighted_degree[c->members[i]];
    double twom = g->total_weight;
    double expected = k_c * k_c / (2.0 * twom);
    double variance = expected / (double)c->size;
    if (variance < 1e-15) return 0.0;
    return (e_cc - expected) / sqrt(variance);
}

int32_t res_filter_significant(const NetworkGraph *g, Partition *p,
                                double z_threshold, int32_t n_randoms) {
    if (!g || !p) return 0;
    Community comms[NET_MAX_COMMUNITIES];
    for (int32_t c = 0; c < p->community_count; c++) {
        comms[c].size = 0; comms[c].id = c;
        for (int32_t u = 0; u < g->node_count; u++)
            if (p->assignment[u] == c && comms[c].size < NET_MAX_NODES)
                comms[c].members[comms[c].size++] = u;
    }
    int32_t retained = 0;
    for (int32_t c = 0; c < p->community_count; c++) {
        double z = res_community_significance(g, &comms[c], n_randoms);
        if (z >= z_threshold) retained++;
        else {
            for (int32_t i = 0; i < comms[c].size; i++)
                p->assignment[comms[c].members[i]] = -1;
        }
    }
    return retained;
}

int32_t res_community_size_distribution(const Partition *p,
                                         int32_t *sizes, double *cdf,
                                         int32_t max_size) {
    if (!p || !sizes || !cdf || max_size < 1) return 0;
    int32_t k = p->community_count;
    if (k > max_size) k = max_size;
    for (int32_t i = 0; i < k; i++) sizes[i] = p->community_size[i];
    /* Sort sizes descending */
    for (int32_t i = 0; i < k - 1; i++)
        for (int32_t j = i + 1; j < k; j++)
            if (sizes[j] > sizes[i]) { int32_t t = sizes[i]; sizes[i] = sizes[j]; sizes[j] = t; }
    int32_t total = 0;
    for (int32_t i = 0; i < k; i++) total += sizes[i];
    double acc = 0.0;
    for (int32_t i = 0; i < k && total > 0; i++) {
        acc += (double)sizes[i] / total;
        cdf[i] = acc;
    }
    return k;
}

double res_surprise(const NetworkGraph *g, const Partition *p) {
    if (!g || !p) return 0.0;
    int32_t n = g->node_count;
    double m = g->total_weight / 2.0;
    int64_t n_pairs = (int64_t)n * (n - 1) / 2;
    if (n_pairs == 0) return 0.0;
    int64_t e_int = 0;
    int64_t n_int_pairs = 0;
    for (int32_t c = 0; c < p->community_count; c++) {
        int32_t sz = p->community_size[c];
        n_int_pairs += (int64_t)sz * (sz - 1) / 2;
    }
    for (int32_t u = 0; u < n; u++) {
        int32_t cu = p->assignment[u];
        for (int32_t idx = g->adj.head[u]; idx != -1;
             idx = g->adj.edges[idx].next) {
            int32_t v = g->adj.edges[idx].target;
            if (u < v && p->assignment[v] == cu) e_int++;
        }
    }
    double mu = m * (double)n_int_pairs / n_pairs;
    double sigma2 = m * (double)n_int_pairs / n_pairs
                  * (1.0 - (double)n_int_pairs / n_pairs)
                  * ((double)(n_pairs - m) / (n_pairs - 1));
    if (sigma2 < 1e-15) return 0.0;
    double z = (e_int - mu) / sqrt(sigma2);
    double pval = 0.5 * erfc(z / sqrt(2.0));
    if (pval < 1e-300) pval = 1e-300;
    return -log(pval);
}

double res_significance_metric(const NetworkGraph *g, const Partition *p) {
    if (!g || !p) return 0.0;
    double total_sig = 0.0;
    for (int32_t c = 0; c < p->community_count; c++) {
        Community comm;
        comm.size = 0; comm.id = c;
        for (int32_t u = 0; u < g->node_count; u++)
            if (p->assignment[u] == c && comm.size < NET_MAX_NODES)
                comm.members[comm.size++] = u;
        double density = res_internal_density(g, &comm);
        double null_density = net_density(g);
        int32_t sz = comm.size;
        double z = (density - null_density) * sqrt((double)sz * (sz - 1) / 2.0)
                   / sqrt(null_density * (1.0 - null_density) + 1e-12);
        total_sig += z;
    }
    return total_sig;
}

int32_t res_gap_statistic(const NetworkGraph *g, int32_t max_k, int32_t n_ref) {
    if (!g || max_k < 2 || n_ref < 1) return 1;
    double *q_obs = (double *)calloc((size_t)(max_k + 1), sizeof(double));
    if (!q_obs) return 1;
    double log_max = log10(5.0);
    double log_min = log10(0.2);
    for (int32_t k = 1; k <= max_k; k++) {
        double gamma = pow(10.0, log_min + (log_max - log_min) * (k - 1) / (max_k > 1 ? max_k - 1 : 1));
        Partition *p = algo_louvain(g, gamma);
        if (p) { q_obs[k] = p->modularity; part_free(p); }
    }
    double best_gap = -1e10;
    int32_t best_k = 1;
    for (int32_t k = 1; k <= max_k; k++) {
        double gap = q_obs[k];
        if (gap > best_gap) { best_gap = gap; best_k = k; }
    }
    free(q_obs);
    return best_k;
}

double res_partition_entropy(const Partition *p, int32_t n) {
    if (!p || n <= 0) return 0.0;
    double H = 0.0;
    for (int32_t c = 0; c < p->community_count; c++) {
        double frac = (double)p->community_size[c] / n;
        if (frac > 0) H -= frac * log(frac);
    }
    return H;
}

double res_temporal_similarity(const Partition *p_t, const Partition *p_t1,
                                int32_t n) {
    if (!p_t || !p_t1 || n <= 0) return 0.0;
    double total_sim = 0.0;
    for (int32_t c1 = 0; c1 < p_t->community_count; c1++) {
        double best_jaccard = 0.0;
        for (int32_t c2 = 0; c2 < p_t1->community_count; c2++) {
            int32_t intersection = 0, union_sz = 0;
            for (int32_t u = 0; u < n; u++) {
                bool in_c1 = (p_t->assignment[u] == c1);
                bool in_c2 = (p_t1->assignment[u] == c2);
                if (in_c1 && in_c2) intersection++;
                if (in_c1 || in_c2) union_sz++;
            }
            double jaccard = union_sz > 0 ? (double)intersection / union_sz : 0.0;
            if (jaccard > best_jaccard) best_jaccard = jaccard;
        }
        total_sim += best_jaccard;
    }
    return p_t->community_count > 0 ? total_sim / p_t->community_count : 0.0;
}

int32_t res_track_events(const Partition *p_t, const Partition *p_t1,
                          int32_t n, int32_t *events) {
    if (!p_t || !p_t1 || !events || n <= 0) return 0;
    for (int32_t c1 = 0; c1 < p_t->community_count; c1++) {
        double max_overlap = 0.0;
        int32_t best_match = -1;
        for (int32_t c2 = 0; c2 < p_t1->community_count; c2++) {
            int32_t overlap = 0;
            for (int32_t u = 0; u < n; u++)
                if (p_t->assignment[u] == c1 && p_t1->assignment[u] == c2)
                    overlap++;
            double ratio = (double)overlap / (p_t->community_size[c1] + 1);
            if (ratio > max_overlap) { max_overlap = ratio; best_match = c2; }
        }
        if (max_overlap < 0.3) events[c1] = 0;
        else if (max_overlap > 0.7 &&
                 (best_match < 0 || p_t1->community_size[best_match] < 1.3 * p_t->community_size[c1]))
            events[c1] = 1;
        else if (best_match >= 0 && p_t1->community_size[best_match] > 1.5 * p_t->community_size[c1])
            events[c1] = 2;
        else
            events[c1] = 3;
    }
    return p_t->community_count;
}

void res_core_periphery_scores(const Partition **snapshots,
                                int32_t n_snapshots, int32_t n_nodes,
                                double *core_score) {
    if (!snapshots || !core_score || n_snapshots < 2 || n_nodes <= 0) return;
    for (int32_t u = 0; u < n_nodes; u++) {
        double consistency = 0.0;
        for (int32_t t = 0; t < n_snapshots - 1; t++) {
            if (snapshots[t]->assignment[u] == snapshots[t + 1]->assignment[u])
                consistency += 1.0;
        }
        core_score[u] = consistency / (n_snapshots - 1);
    }
}
