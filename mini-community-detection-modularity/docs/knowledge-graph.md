# Knowledge Graph ? Community Detection & Modularity

## L1: Definitions (Complete)
- Network graph: nodes, edges, adjacency
- Community: densely connected node subset
- Modularity Q: Newman-Girvan quality function
- Delta-Q: change in Q when moving/merging nodes
- Partition: assignment of nodes to communities
- Modularity matrix B: B_ij = A_ij - k_i k_j / (2m)
- Resolution parameter gamma
- Dendrogram: hierarchical community tree
- Adjacency list, adjacency matrix

## L2: Core Concepts (Complete)
- Community structure in complex networks
- Resolution limit (Fortunato-Barthelemy 2007)
- Modularity optimization
- Hierarchical community detection
- Spectral modularity
- Null model (configuration model)
- Local moving heuristics
- Community quality metrics (conductance, expansion, density)
- Consensus clustering

## L3: Mathematical Structures (Complete)
- Q = (1/2m) Sum_ij [A_ij - gamma * k_i*k_j/(2m)] * delta(c_i,c_j)
- Modularity matrix B with zero row/column sums
- Delta-Q formulas for node moves and community merges
- Graph Laplacian L = D - A
- Expected edge weight: P_ij = k_i*k_j/(2m)
- Chung-Lu configuration model
- Normalized Mutual Information (NMI)
- Adjusted Rand Index (ARI)
- Variation of Information (VI)
- Fowlkes-Mallows index

## L4: Fundamental Laws (Complete)
- Newman modularity theorem (2006): leading eigenvector of B maximizes Q approximation
- Fortunato-Barthelemy resolution limit (2007): communities < sqrt(m/2) undetectable
- Brandes et al. (2006): modularity maximization is NP-hard
- Spectral bisection: sign of leading eigenvector gives optimal split
- Resolution conservation: Q(gamma) monotone in gamma

## L5: Algorithms (Complete)
- Girvan-Newman edge betweenness (2002): O(m^2 n)
- Louvain algorithm (Blondel et al. 2008): O(n log n)
- CNM fast greedy (Clauset-Newman-Moore 2004): O(m d log n)
- Spectral modularity optimization (Newman 2006): O(k n^2)
- Kernighan-Lin refinement (1970): O(n^2) per pass
- Leiden algorithm (Traag et al. 2019): guarantees connectivity
- Clique Percolation Method (CPM) for overlapping communities
- Resolution sweep across gamma values

## L6: Canonical Problems (Complete)
- Zachary Karate Club (34 nodes, 78 edges)
- Dolphin social network (62 nodes, 159 edges)
- College football network (115 nodes, 613 edges)
- Planted partition model (Condon-Karp)
- LFR benchmark graphs (Lancichinetti-Fortunato-Radicchi 2008)

## L7: Applications (Partial+)
- Social network community detection (Karate, Dolphin)
- Sports conference detection (Football)
- Multi-resolution community structure (Arenas et al. 2008)
- Statistical validation via z-scores
- Partition comparison metrics (NMI, ARI)
- Community quality assessment (conductance, density)
- Modularity significance testing

## L8: Advanced Topics (Partial+)
- Resolution limit & multi-resolution methods
- Overlapping community detection (CPM)
- Consensus clustering
- Community stability across resolutions
- Leiden algorithm (improved Louvain)
- Surprise metric (Aldecoa & Marin 2011)
- Gap statistic for community count estimation
- Significance metric (Traag et al. 2013)

## L9: Research Frontiers (Partial)
- Dynamic/temporal community detection
- Core-periphery analysis
- Temporal similarity (Jaccard-based)
- Community event tracking (birth/death/merge/split)
- Meta-modularity analysis
- Resolution parameter optimization
- Statistical significance of communities
