# Knowledge Graph — Network Controllability (Liu)

## L1: Definitions
- **Directed Graph (Digraph)**: G = (V, E), V = {1,...,N}, E ⊆ V×V
- **Bipartite Graph**: G_bip = (V⁺ ∪ V⁻, E_bip), left/right partition
- **Matching**: M ⊆ E where no two edges share a vertex
- **Maximum Matching**: M* with largest possible cardinality
- **Driver Nodes**: Nodes receiving external input signals
- **N_D**: Minimum number of driver nodes = max{1, N - |M*|}
- **Structural Controllability**: Existence of parameters making (A,B) controllable
- **Controllability Matrix**: C = [B, AB, ..., A^{n-1}B]
- **Controllability Gramian**: W_c = ∫₀^∞ e^{At}BB^T e^{A^T t} dt
- **Control Centrality**: C_c(i) = fraction of states controllable from node i
- **Dilation**: Subset S where |T(S)| < |S|
- **Inaccessible Node**: Node unreachable from any input
- **Controllability Index**: n_D = N_D / N

## L2: Core Concepts
- Kalman state controllability (rank condition)
- PBH eigenvalue test for controllability
- Structural controllability vs numerical controllability
- Bipartite representation of network dynamics
- Maximum matching as core computational primitive
- Alternating paths and augmenting paths
- Konig's theorem (matching = vertex cover)
- Directed vs undirected network controllability

## L3: Mathematical Structures
- Adjacency matrix (dense n×n, row-major)
- Adjacency list (sparse, forward + reverse)
- Bipartite graph adjacency (dynamic arrays per left node)
- Matching data structure (two arrays, left→right and right→left)
- Controllability matrix (n × n·m)
- Gramian matrix (n×n, symmetric)
- LTI state-space system (n states, m inputs)
- Complex eigenvalue pairs
- SCC decomposition (Kosaraju)
- Degree sequences (in-degree, out-degree)

## L4: Fundamental Theorems
- **Lin (1974)**: Structural controllability ⇔ no dilation ∧ no inaccessible
- **Liu et al. (2011)**: N_D = max{1, N - |M*|}
- **Kalman (1960)**: Controllable ⇔ rank(C) = n
- **Hautus (1969)**: Controllable ⇔ rank([λI-A, B]) = n ∀λ∈σ(A)
- **Konig (1916)**: ν(G) = τ(G) for bipartite graphs
- **Berge's Lemma**: M is maximum ⇔ no augmenting path
- **Hall's Marriage Theorem**: Perfect matching exists ⇔ |N(S)| ≥ |S| ∀S

## L5: Algorithms/Methods
- Hopcroft-Karp maximum matching (O(√V·E))
- Kuhn (DFS augmenting path) matching (O(V·E))
- Greedy matching (O(E), non-optimal)
- Gaussian elimination with partial pivoting (O(n³))
- Gauss-Jordan matrix inversion (O(n³))
- Binary exponentiation for A^k (O(n³ log k))
- QR/Hessenberg eigenvalue algorithm (O(n³·iter))
- Power iteration for spectral radius
- BFS/DFS graph traversal
- Kosaraju SCC algorithm (O(V+E))
- Barabasi-Albert scale-free generation
- Erdos-Renyi random graph generation

## L6: Canonical Problems
- Minimum driver node set identification
- Control centrality ranking
- Structural controllability analysis
- Controllability degree computation
- Minimum vertex cover from maximum matching
- Alternative driver node set enumeration
- Control energy estimation for network dynamics

## L7: Applications
1. **Gene Regulatory Networks**: E. coli transcription factor network (20 nodes)
2. **Neural Networks**: C. elegans locomotion circuit (15 neurons)
3. **Power Grid**: IEEE 14-bus test system (14 buses)
4. **Social Networks**: Opinion dynamics / influence network (12 individuals)
5. **Food Webs**: Aquatic ecosystem (10 trophic species)

## L8: Advanced Topics
- Exact controllability (Yuan et al., 2013)
- Control energy and Gramian condition number
- Target controllability (subset of nodes)
- Alternative minimum driver sets
- Matching-based centrality contribution
- Control profiles (Ruths & Ruths, 2014)

## L9: Research Frontiers
- Temporal network controllability (time-varying edges)
- Multilayer/multiplex network control
- Nonlinear network controllability
- Control energy optimization in large networks
- Robustness of driver node sets to edge failures
