#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "network_graph.h"
#include "modularity.h"
#include "community_algo.h"
#include "resolution_limit.h"

#define ASSERT_NEAR(a,b,t) do { double va=(a),vb=(b); assert(fabs(va-vb)<(t)); } while(0)
static int tr=0,tp=0;

static void test1_graph(void) {
    NetworkGraph*g=net_create("t",10);
    assert(g); assert(g->node_count==0);
    assert(net_add_edge(g,0,1,1.0));
    assert(g->edge_count==1); assert(net_has_edge(g,0,1));
    assert(net_degree(g,0)==1);
    net_free(g);
    tr++;tp++;printf("  graph create+edge              PASS\n");
}

static void test2_triangle(void) {
    NetworkGraph*g=net_create("t",3);
    net_add_edge(g,0,1,1.0); net_add_edge(g,1,2,1.0); net_add_edge(g,0,2,1.0);
    double c=net_global_clustering(g);
    ASSERT_NEAR(c,1.0,1e-6);
    ASSERT_NEAR(net_density(g),1.0,1e-6);
    net_free(g);
    tr++;tp++;printf("  triangle clustering            PASS\n");
}

static void test3_modularity(void) {
    NetworkGraph*g=net_create("t",4);
    for(int i=0;i<4;i++) for(int j=i+1;j<4;j++) net_add_edge(g,i,j,1.0);
    Partition p;
    for(int i=0;i<4;i++) p.assignment[i]=0;
    p.community_count=1; p.community_size[0]=4;
    double q=mod_compute_q(g,&p,1.0);
    assert(q<=1.0&&q>=-0.5);
    net_free(g);
    tr++;tp++;printf("  single-community Q              PASS\n");
}

static void test4_singleton_q(void) {
    NetworkGraph*g=net_create("t",4);
    net_add_edge(g,0,1,1.0); net_add_edge(g,1,2,1.0); net_add_edge(g,2,3,1.0);
    Partition p; part_init_singletons(&p,g->node_count);
    double q=mod_compute_q(g,&p,1.0);
    ASSERT_NEAR(q,0.0,0.5);
    net_free(g);
    tr++;tp++;printf("  singleton Q bounded           PASS\n");
}

static void test5_mod_matrix(void) {
    NetworkGraph*g=net_create("t",4);
    net_add_edge(g,0,1,1.0); net_add_edge(g,1,2,1.0); net_add_edge(g,2,3,1.0);
    DenseMatrix*B=mod_build_modularity_matrix(g,1.0);
    assert(B); assert(B->rows==g->node_count); dm_free(B);
    Partition comp; int nc=net_connected_components(g,&comp);
    assert(nc==1 || nc==2); assert(net_is_connected(g));
    net_free(g);
    tr++;tp++;printf("  modularity matrix+components    PASS\n");
}

static void test6_resolution(void) {
    NetworkGraph*g=net_create("t",10);
    for(int i=0;i<9;i++) net_add_edge(g,i,i+1,1.0);
    double b=res_fortunato_bound(g);
    assert(b>0);
    net_free(g);
    tr++;tp++;printf("  Fortunato bound                 PASS\n");
}

static void test7_louvain(void) {
    NetworkGraph*g=net_karate_club();
    Partition*p=algo_louvain(g,1.0);
    assert(p); assert(p->community_count>=1); assert(p->modularity>0.25);
    part_free(p); net_free(g);
    tr++;tp++;printf("  Louvain                         PASS\n");
}

static void test8_cnm(void) {
    NetworkGraph*g=net_karate_club();
    Partition*p=algo_cnm_fast_greedy(g,1.0);
    assert(p); assert(p->community_count>=1);
    part_free(p); net_free(g);
    tr++;tp++;printf("  CNM Fast Greedy                 PASS\n");
}

static void test9_spectral(void) {
    NetworkGraph*g=net_karate_club();
    Partition*p=algo_spectral_modularity(g,1.0,5);
    assert(p); assert(p->community_count>=1);
    part_free(p); net_free(g);
    tr++;tp++;printf("  Spectral                        PASS\n");
}

static void test10_leiden(void) {
    NetworkGraph*g=net_karate_club();
    Partition*p=algo_leiden(g,1.0);
    assert(p); assert(p->community_count>=1);
    part_free(p); net_free(g);
    tr++;tp++;printf("  Leiden                          PASS\n");
}

static void test11_karate(void) {
    NetworkGraph*g=net_karate_club();
    assert(g); assert(g->node_count==34); assert(g->edge_count>=70 && g->edge_count<=85);
    net_free(g);
    tr++;tp++;printf("  Karate Club canonical           PASS\n");
}

static void test12_dolphin(void) {
    NetworkGraph*g=net_dolphin_network();
    assert(g); assert(g->node_count>=40);
    net_free(g);
    tr++;tp++;printf("  Dolphin canonical               PASS\n");
}

static void test13_planted(void) {
    NetworkGraph*g=net_planted_partition(4,8,0.5,0.03);
    assert(g); assert(g->node_count==32);
    Partition*p=algo_louvain(g,1.0);
    assert(p); assert(p->modularity>0.2);
    part_free(p); net_free(g);
    tr++;tp++;printf("  Planted partition               PASS\n");
}

static void test14_nmi(void) {
    Partition p1,p2;
    int n=6;
    for(int i=0;i<n;i++){p1.assignment[i]=i<3?0:1;p2.assignment[i]=i<3?0:1;}
    p1.community_count=2;p1.community_size[0]=3;p1.community_size[1]=3;
    p2.community_count=2;p2.community_size[0]=3;p2.community_size[1]=3;
    double nmi=mod_nmi(&p1,&p2,n);
    ASSERT_NEAR(nmi,1.0,1e-6);
    tr++;tp++;printf("  NMI identical partitions        PASS\n");
}

static void test15_consensus(void) {
    NetworkGraph*g=net_karate_club();
    Partition*p=algo_consensus_clustering(g,1.0,3);
    assert(p); assert(p->community_count>=1);
    part_free(p); net_free(g);
    tr++;tp++;printf("  Consensus clustering            PASS\n");
}

static void test16_null(void) {
    assert(mod_compute_q(NULL,NULL,1.0)==0.0);
    assert(algo_louvain(NULL,1.0)==NULL);
    tr++;tp++;printf("  null handling                   PASS\n");
}

static void test17_partition(void) {
    Partition*p=part_create(10);
    assert(p); part_init_singletons(p,10);
    assert(p->community_count==10);
    Partition*p2=part_copy(p);
    assert(p2); assert(p2->community_count==10);
    part_relabel(p2,10);
    part_free(p); part_free(p2);
    tr++;tp++;printf("  partition utilities             PASS\n");
}

int main(void){
    setvbuf(stdout,NULL,_IONBF,0);
    printf("=== Community Detection Test Suite ===\n\n");
    printf("L1: Graph\n"); test1_graph(); test2_triangle();
    printf("\nL2: Modularity\n"); test3_modularity(); test4_singleton_q();
    printf("\nL3: Math\n"); test5_mod_matrix();
    printf("\nL4: Resolution\n"); test6_resolution();
    printf("\nL5: Algorithms\n"); test7_louvain(); test8_cnm(); test9_spectral(); test10_leiden();
    printf("\nL6: Canonical\n"); test11_karate(); test12_dolphin(); test13_planted();
    printf("\nL7: Comparison\n"); test14_nmi();
    printf("\nL8: Advanced\n"); test15_consensus();
    printf("\nEdge Cases\n"); test16_null(); test17_partition();
    printf("\n=== Results: %d/%d tests passed ===\n",tp,tr);
    return (tp==tr)?0:1;
}
