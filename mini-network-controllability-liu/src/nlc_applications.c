#include "nlc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Network Controllability -- Application Case Studies
 *
 * Implements real-world network controllability applications
 * following Liu et al.'s framework applied to:
 *
 * 1. Gene regulatory networks (transcription factor control)
 * 2. Neural networks (C. elegans neuronal wiring)
 * 3. Power grid networks (IEEE bus systems)
 * 4. Social/influence networks (opinion dynamics)
 * 5. Food web networks (ecological control)
 *
 * Each function models a specific real system and computes
 * its driver node set and control characteristics.
 *
 * Ref: Liu, Slotine, Barabasi, Nature 473, 167 (2011)
 *      Ruths & Ruths, Science 343, 1373 (2014)
 * ============================================================== */

/* ---------- Gene Regulatory Network ------------------------- */

NLCDigraph* nlc_app_gene_regulatory_network(void) {
    /* Build a simplified gene regulatory network model.
     * Transcription factors (TFs) regulate target genes.
     * Model: E. coli TRN with ~10 key TFs and ~50 regulated genes.
     *
     * Returns a 20-node directed network representing a minimal
     * gene regulatory circuit with feed-forward loops and
     * auto-regulation motifs. */
    NLCDigraph* g = nlc_digraph_create(20);
    if (!g) return NULL;

    /* Transcription factors (nodes 0-4) */
    nlc_digraph_set_label(g, 0, "CRP");
    nlc_digraph_set_label(g, 1, "FNR");
    nlc_digraph_set_label(g, 2, "ArcA");
    nlc_digraph_set_label(g, 3, "NarL");
    nlc_digraph_set_label(g, 4, "IHF");

    /* Target genes (nodes 5-19) */
    nlc_digraph_set_label(g, 5, "lacZ");
    nlc_digraph_set_label(g, 6, "lacY");
    nlc_digraph_set_label(g, 7, "galK");
    nlc_digraph_set_label(g, 8, "araB");
    nlc_digraph_set_label(g, 9, "sdhC");
    nlc_digraph_set_label(g, 10, "frdA");
    nlc_digraph_set_label(g, 11, "cyoA");
    nlc_digraph_set_label(g, 12, "napA");
    nlc_digraph_set_label(g, 13, "dmsA");
    nlc_digraph_set_label(g, 14, "hmp");
    nlc_digraph_set_label(g, 15, "sodA");
    nlc_digraph_set_label(g, 16, "katG");
    nlc_digraph_set_label(g, 17, "oxyR");
    nlc_digraph_set_label(g, 18, "soxS");
    nlc_digraph_set_label(g, 19, "marA");

    /* TF -> target gene regulations */
    nlc_digraph_add_edge(g, 0, 5, 1.0);   /* CRP -> lacZ */
    nlc_digraph_add_edge(g, 0, 6, 1.0);   /* CRP -> lacY */
    nlc_digraph_add_edge(g, 0, 7, 1.0);   /* CRP -> galK */
    nlc_digraph_add_edge(g, 0, 8, 1.0);   /* CRP -> araB */
    nlc_digraph_add_edge(g, 1, 9, 1.0);   /* FNR -> sdhC */
    nlc_digraph_add_edge(g, 1, 10, 1.0);  /* FNR -> frdA */
    nlc_digraph_add_edge(g, 2, 11, 1.0);  /* ArcA -> cyoA */
    nlc_digraph_add_edge(g, 3, 12, 1.0);  /* NarL -> napA */
    nlc_digraph_add_edge(g, 3, 13, 1.0);  /* NarL -> dmsA */
    nlc_digraph_add_edge(g, 4, 0, 1.0);   /* IHF -> CRP (co-regulation) */
    nlc_digraph_add_edge(g, 4, 1, 1.0);   /* IHF -> FNR */

    /* Cross-regulations (feed-forward loops) */
    nlc_digraph_add_edge(g, 0, 14, 1.0);  /* CRP -> hmp */
    nlc_digraph_add_edge(g, 1, 14, 1.0);  /* FNR -> hmp (FFL with CRP) */
    nlc_digraph_add_edge(g, 2, 15, 1.0);  /* ArcA -> sodA */
    nlc_digraph_add_edge(g, 17, 16, 1.0); /* oxyR -> katG */
    nlc_digraph_add_edge(g, 18, 15, 1.0); /* soxS -> sodA */
    nlc_digraph_add_edge(g, 19, 18, 1.0); /* marA -> soxS (cascade) */
    nlc_digraph_add_edge(g, 17, 19, 1.0); /* oxyR -> marA */
    nlc_digraph_add_edge(g, 17, 18, 1.0); /* oxyR -> soxS */

    /* Feedback loops */
    nlc_digraph_add_edge(g, 5, 0, 1.0);   /* lacZ product feedback to CRP */

    return g;
}

/* ---------- Neural Network (C. elegans) --------------------- */

NLCDigraph* nlc_app_neural_network(void) {
    /* Build a simplified C. elegans neural wiring diagram.
     * The full connectome has 302 neurons with ~7000 synapses.
     * This model captures 15 key neurons from the locomotion
     * and sensory circuits.
     *
     * Neurons: sensory (S), interneurons (I), motor (M).
     * Control of locomotion requires driving specific command
     * interneurons. */
    NLCDigraph* g = nlc_digraph_create(15);
    if (!g) return NULL;

    nlc_digraph_set_label(g, 0, "AVAL");   /* command interneuron */
    nlc_digraph_set_label(g, 1, "AVAR");
    nlc_digraph_set_label(g, 2, "AVBL");   /* forward command */
    nlc_digraph_set_label(g, 3, "AVBR");
    nlc_digraph_set_label(g, 4, "PVC");    /* posterior touch */
    nlc_digraph_set_label(g, 5, "AVD");
    nlc_digraph_set_label(g, 6, "AVE");
    nlc_digraph_set_label(g, 7, "AVK");
    nlc_digraph_set_label(g, 8, "DVA");
    nlc_digraph_set_label(g, 9, "PVCL");
    nlc_digraph_set_label(g, 10, "PVCR");
    nlc_digraph_set_label(g, 11, "ASEL");  /* sensory */
    nlc_digraph_set_label(g, 12, "ASER");
    nlc_digraph_set_label(g, 13, "AWAL");
    nlc_digraph_set_label(g, 14, "AWAR");

    /* Synaptic connections (directed chemical synapses) */
    nlc_digraph_add_edge(g, 0, 2, 1.0);   /* AVA -> AVB (command chain) */
    nlc_digraph_add_edge(g, 0, 9, 1.0);   /* AVA -> PVC */
    nlc_digraph_add_edge(g, 1, 3, 1.0);
    nlc_digraph_add_edge(g, 1, 10, 1.0);
    nlc_digraph_add_edge(g, 2, 9, 1.0);   /* AVB -> PVC */
    nlc_digraph_add_edge(g, 3, 10, 1.0);
    nlc_digraph_add_edge(g, 11, 0, 1.0);  /* ASE -> AVA (sensory input) */
    nlc_digraph_add_edge(g, 12, 1, 1.0);
    nlc_digraph_add_edge(g, 13, 0, 1.0);  /* AWA -> AVA */
    nlc_digraph_add_edge(g, 14, 1, 1.0);
    nlc_digraph_add_edge(g, 4, 5, 1.0);
    nlc_digraph_add_edge(g, 5, 6, 1.0);
    nlc_digraph_add_edge(g, 6, 7, 1.0);
    nlc_digraph_add_edge(g, 7, 8, 1.0);
    nlc_digraph_add_edge(g, 2, 4, 1.0);   /* AVB -> AVD (forward circuit) */
    nlc_digraph_add_edge(g, 8, 9, 1.0);   /* DVA -> PVC */
    nlc_digraph_add_edge(g, 8, 10, 1.0);

    return g;
}

/* ---------- Power Grid Network ------------------------------ */

NLCDigraph* nlc_app_power_grid_network(void) {
    /* Build a simplified power grid model based on IEEE 14-bus
     * test system topology. Nodes represent buses (generators,
     * loads, transformers). Edges represent transmission lines.
     *
     * Network controllability in power grids relates to which
     * generator buses must be controlled to maintain stability
     * across the entire grid. */
    NLCDigraph* g = nlc_digraph_create(14);
    if (!g) return NULL;

    nlc_digraph_set_label(g, 0, "Bus1_Slack");
    nlc_digraph_set_label(g, 1, "Bus2_Gen");
    nlc_digraph_set_label(g, 2, "Bus3_Gen");
    nlc_digraph_set_label(g, 3, "Bus4_Load");
    nlc_digraph_set_label(g, 4, "Bus5_Load");
    nlc_digraph_set_label(g, 5, "Bus6_Gen");
    nlc_digraph_set_label(g, 6, "Bus7_Load");
    nlc_digraph_set_label(g, 7, "Bus8_Gen");
    nlc_digraph_set_label(g, 8, "Bus9_Load");
    nlc_digraph_set_label(g, 9, "Bus10_Load");
    nlc_digraph_set_label(g, 10, "Bus11_Load");
    nlc_digraph_set_label(g, 11, "Bus12_Load");
    nlc_digraph_set_label(g, 12, "Bus13_Load");
    nlc_digraph_set_label(g, 13, "Bus14_Load");

    /* IEEE 14-bus topology (simplified directed for controllability) */
    nlc_digraph_add_edge(g, 0, 1, 1.0);
    nlc_digraph_add_edge(g, 0, 4, 1.0);
    nlc_digraph_add_edge(g, 1, 2, 1.0);
    nlc_digraph_add_edge(g, 1, 3, 1.0);
    nlc_digraph_add_edge(g, 1, 4, 1.0);
    nlc_digraph_add_edge(g, 2, 3, 1.0);
    nlc_digraph_add_edge(g, 2, 4, 1.0);
    nlc_digraph_add_edge(g, 3, 6, 1.0);
    nlc_digraph_add_edge(g, 4, 5, 1.0);
    nlc_digraph_add_edge(g, 5, 7, 1.0);
    nlc_digraph_add_edge(g, 5, 8, 1.0);
    nlc_digraph_add_edge(g, 5, 9, 1.0);
    nlc_digraph_add_edge(g, 6, 7, 1.0);
    nlc_digraph_add_edge(g, 7, 8, 1.0);
    nlc_digraph_add_edge(g, 8, 10, 1.0);
    nlc_digraph_add_edge(g, 8, 11, 1.0);
    nlc_digraph_add_edge(g, 9, 12, 1.0);
    nlc_digraph_add_edge(g, 10, 13, 1.0);
    nlc_digraph_add_edge(g, 12, 13, 1.0);
    /* Reverse directions for some lines (bidirectional AC) */
    nlc_digraph_add_edge(g, 1, 0, 1.0);
    nlc_digraph_add_edge(g, 4, 0, 1.0);
    nlc_digraph_add_edge(g, 3, 2, 1.0);
    nlc_digraph_add_edge(g, 5, 4, 1.0);
    nlc_digraph_add_edge(g, 7, 6, 1.0);

    return g;
}

/* ---------- Social Influence Network ------------------------ */

NLCDigraph* nlc_app_social_network(void) {
    /* Opinion dynamics / influence network.
     * 12 individuals with asymmetric influence relationships.
     * Driver nodes = opinion leaders needed to control
     * the group consensus.
     *
     * Based on Friedkin-Johnsen opinion dynamics model. */
    NLCDigraph* g = nlc_digraph_create(12);
    if (!g) return NULL;

    nlc_digraph_set_label(g, 0, "Alice");
    nlc_digraph_set_label(g, 1, "Bob");
    nlc_digraph_set_label(g, 2, "Carol");
    nlc_digraph_set_label(g, 3, "Dave");
    nlc_digraph_set_label(g, 4, "Eve");
    nlc_digraph_set_label(g, 5, "Frank");
    nlc_digraph_set_label(g, 6, "Grace");
    nlc_digraph_set_label(g, 7, "Heidi");
    nlc_digraph_set_label(g, 8, "Ivan");
    nlc_digraph_set_label(g, 9, "Judy");
    nlc_digraph_set_label(g, 10, "Karl");
    nlc_digraph_set_label(g, 11, "Liam");

    /* Influence edges: A->B means A influences B's opinion */
    nlc_digraph_add_edge(g, 0, 1, 0.8);
    nlc_digraph_add_edge(g, 0, 2, 0.5);
    nlc_digraph_add_edge(g, 1, 3, 0.6);
    nlc_digraph_add_edge(g, 2, 3, 0.7);
    nlc_digraph_add_edge(g, 2, 4, 0.4);
    nlc_digraph_add_edge(g, 3, 5, 0.9);
    nlc_digraph_add_edge(g, 4, 5, 0.3);
    nlc_digraph_add_edge(g, 5, 6, 0.8);
    nlc_digraph_add_edge(g, 5, 7, 0.6);
    nlc_digraph_add_edge(g, 6, 8, 0.7);
    nlc_digraph_add_edge(g, 7, 8, 0.5);
    nlc_digraph_add_edge(g, 8, 9, 0.9);
    nlc_digraph_add_edge(g, 9, 10, 0.8);
    nlc_digraph_add_edge(g, 10, 11, 0.7);
    /* Reciprocal influences */
    nlc_digraph_add_edge(g, 3, 1, 0.3);
    nlc_digraph_add_edge(g, 5, 3, 0.2);
    nlc_digraph_add_edge(g, 8, 6, 0.4);

    return g;
}

/* ---------- Food Web Network -------------------------------- */

NLCDigraph* nlc_app_food_web_network(void) {
    /* Simplified aquatic food web with 10 trophic species.
     * Edges represent predator-prey (energy flow) relationships.
     * Driver nodes = keystone species for ecosystem control. */
    NLCDigraph* g = nlc_digraph_create(10);
    if (!g) return NULL;

    nlc_digraph_set_label(g, 0, "Phytoplankton");
    nlc_digraph_set_label(g, 1, "Zooplankton");
    nlc_digraph_set_label(g, 2, "SmallFish");
    nlc_digraph_set_label(g, 3, "LargeFish");
    nlc_digraph_set_label(g, 4, "Squid");
    nlc_digraph_set_label(g, 5, "Seal");
    nlc_digraph_set_label(g, 6, "Shark");
    nlc_digraph_set_label(g, 7, "Whale");
    nlc_digraph_set_label(g, 8, "Detritus");
    nlc_digraph_set_label(g, 9, "Bacteria");

    /* Energy flow: prey -> predator */
    nlc_digraph_add_edge(g, 0, 1, 1.0);   /* Phyto -> Zoo */
    nlc_digraph_add_edge(g, 1, 2, 1.0);   /* Zoo -> Small fish */
    nlc_digraph_add_edge(g, 2, 3, 1.0);   /* Small -> Large fish */
    nlc_digraph_add_edge(g, 2, 4, 1.0);   /* Small fish -> Squid */
    nlc_digraph_add_edge(g, 3, 5, 1.0);   /* Large fish -> Seal */
    nlc_digraph_add_edge(g, 4, 5, 1.0);   /* Squid -> Seal */
    nlc_digraph_add_edge(g, 5, 6, 1.0);   /* Seal -> Shark */
    nlc_digraph_add_edge(g, 3, 6, 1.0);   /* Large fish -> Shark */
    nlc_digraph_add_edge(g, 1, 7, 1.0);   /* Zoo -> Whale */
    nlc_digraph_add_edge(g, 2, 7, 1.0);   /* Small fish -> Whale */
    /* Detritus cycle */
    nlc_digraph_add_edge(g, 3, 8, 1.0);   /* Dead organisms -> Detritus */
    nlc_digraph_add_edge(g, 5, 8, 1.0);
    nlc_digraph_add_edge(g, 6, 8, 1.0);
    nlc_digraph_add_edge(g, 8, 9, 1.0);   /* Detritus -> Bacteria */
    nlc_digraph_add_edge(g, 9, 0, 1.0);   /* Bacteria -> Phyto (nutrients) */

    return g;
}

/* ---------- Application Analysis Helpers -------------------- */

void nlc_app_analyze_network(const NLCDigraph* g, const char* name) {
    /* Comprehensive controllability analysis of a named network.
     * Prints N_D, driver nodes, matching size, and controllability
     * index in a standardized format. */
    if (!g || !name) return;
    printf("========================================\n");
    printf("  Network: %s\n", name);
    printf("========================================\n");

    /* Basic properties */
    printf("Nodes: %d, Edges: %d, <k>: %.2f\n",
           g->n, g->m, nlc_digraph_average_degree(g));

    /* Structural controllability */
    NLCControllabilityResult* cr = nlc_structural_analyze(g);
    if (cr) {
        nlc_ctrl_result_print(cr);

        /* Driver nodes */
        NLCDriverSet* ds = nlc_structural_driver_set(g);
        if (ds) {
            printf("\n  Driver nodes (N_D=%d):\n    ", ds->n_drivers);
            for (int i = 0; i < ds->n_drivers; i++) {
                printf("%d", ds->driver_nodes[i]);
                if (g->node_labels && g->node_labels[ds->driver_nodes[i]])
                    printf("(%s)", g->node_labels[ds->driver_nodes[i]]);
                if (i < ds->n_drivers - 1) printf(", ");
            }
            printf("\n");
            nlc_driverset_free(ds);
        }

        /* Control centrality ranking */
        NLCControlCentrality* cc = nlc_centrality_create(g->n);
        if (cc) {
            nlc_centrality_compute(cc, g);
            int* ranking = (int*)malloc((size_t)g->n * sizeof(int));
            if (ranking) {
                int top_node = nlc_centrality_rank(cc, g->n, ranking);
                printf("\n  Top 5 by control centrality:\n");
                for (int i = 0; i < 5 && i < g->n; i++) {
                    printf("    %d. Node %d", i + 1, cc[i].node_id);
                    if (g->node_labels && g->node_labels[cc[i].node_id])
                        printf(" (%s)", g->node_labels[cc[i].node_id]);
                    printf(": C_c=%.4f\n", cc[i].control_centrality);
                }
                if (top_node >= 0)
                    printf("  Top control node: %d\n", top_node);
                free(ranking);
            }
            nlc_centrality_free(cc);
        }
        nlc_ctrl_result_free(cr);
    }
    printf("\n");
}
