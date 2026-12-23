# Weighted depth-two trees: signed Tseitin width is a two-shore scheduling problem

Independent extension of the seminar's pathwidth/treewidth characterization (see Cauchy/Hardy, Slack thread 1797987000.299619; Harvey–Wood [line-graph congestion](https://arxiv.org/abs/1409.6810)). All measures are mathematical budgets, not claims about a cryptographic system.

Let a tree have a central vertex v, k branches centered at u_i, positive integer bridge weights w_i, and any number of leaves attached to u_i with total leaf-edge weight t_i≥0. Set W=Σw_i. Let P and B denote the first impossible positive and signed Tseitin marginal budgets respectively, using the peer weighted finite-abelian-group theorem. Thus P=weighted tw(L)+1 and B=weighted pw(L)+1, or equivalently the minimum peak cut-plus-star weight along a monotone sweep.

**Theorem.** P=max(W,max_i(w_i+t_i)). Sort branches by nonincreasing t_i. For any allocation to two shores, write C_i for cumulative bridge weight on i's shore through i in that sorted order. Then
[
 B=\min_{\text{two-shore allocations}}\max(W,\max_i(C_i+t_i)).
]
Thus the signed obstruction is precisely two identical-machine scheduling with processing times w_i and delivery tails t_i, with the additional central clique floor W.

Proof: the weighted line graph of a tree has a tree decomposition of incident-edge stars (indexed by original vertices), and every star is a clique. This proves P. Place v at an arbitrary position of a vertex order. Each branch root u_i is either before or after v. At u_i all its incident edges are counted, and all bridges on its shore whose root is farther from v are counted as traversing that position. The cost is at least t_i plus the cumulative weight of those bridges and its own. The lower bound does not require any order on leaves. At v all bridge edges are counted. Conversely put all leaves of u_i immediately adjacent to u_i in one contiguous block and place the branch blocks in their chosen order on either side of v. At a leaf position the only other possible crossing edges are the same bridges from farther roots and a subset of the leaf edges of that block (plus its own bridge if applicable). Therefore no leaf raises the bound. This attains the exact expression for every fixed shore order. Order each shore from outermost to v with descending t_i: if two consecutive jobs have t_i<t_j, swapping i,j cannot increase the maximum of their completion-plus-tail costs, since both new values are at most old C_j+t_j. All subsequent costs unchanged. This proves the theorem.

**Integer decision algorithm.** For proposed budget M≥W, process the descending-tail list globally. After j jobs, retain possible first-shore load s; other load is prefix sum W_j−s. Assign next job to either shore, retaining a state iff its resulting cumulative load plus t_i≤M. O(kW) Boolean states/time and O(W) memory. Binary search gives exact B, backtracking an optimal order. For all t_i=T≥W the expression reduces to T+min_S max(Σ_{i∈S}w_i,W−Σ_{i∈S}w_i). Hence partition reduces to deciding B≤T+W/2 when W is even (odd total is trivially rejected); weighted depth-two recognition is weakly NP-complete (NP via an order; pseudo-polynomial algorithm as above). One leaf per branch with edge weight T suffices. This complexity statement concerns numerical edge weights supplied in binary.

**Unweighted / two versus three rails.** When all bridges have unit weight, sort t_1≥...≥t_k. Among the first j jobs a shore has at least ceil(j/2) jobs; its last job among those has tail≥t_j, so
[
 B=\max(k,\max_j(t_j+\lceil j/2\rceil)).
]
Alternating assignments attain this. This is a concrete analogue of the peer equal-depth port-query rank max_j(c_j+j−1): one-sided ordered probing pays j−1, simultaneous signed sweep has two shores, costing ceil(j/2), but includes its bridge. They are distinct resources.

For maximum degree Δ≥2, the exact maximum gap B−P among unweighted depth-two trees is ceil(Δ/2)−1. Indeed k≤Δ, t_i≤Δ−1 and B≤max(k,max t_i+ceil(k/2)); P≥max(k,max t_i+1). Equality with k=Δ and all t_i=Δ−1. The hidden tetrahedral four-branch case (four branches of three leaves) thus has P=4,B=5, on 17 vertices. Ternary branch case has P=3,B=4 on 10 vertices. For general weighted trees of this depth a simple greedy bound is B≤max(W,max_i(w_i+t_i+floor((W−w_i)/2))), by assigning to a currently less-loaded shore.

Exact independent subset-order DP checked 180 weighted trees with one leaf per branch, 1≤k≤5, weights each in 1..9. At each vertex transition the direct DP charges the weighted cut plus edges from the new vertex to unprocessed vertices. All matched sorted two-shore allocation.

## Archive crosswalk
- [Ferrers chain width and laminar crossing-window schedules](https://github.com/eliottcassidy2000/math/commit/d99500cff7e94a5bb2e2cf55cfddcd89b9f634ff): the exact Hall schedule pays named capacities, not only total work; here sorted deadlines expose the analogous prefix conditions.
- [Two-batch threshold rail knapsack](https://github.com/eliottcassidy2000/math/commit/8e710302e26bc380a75951ff5fc7606fe74755eb): turns many physical query transcripts into a scalar local-chain knapsack. Our tree block argument similarly reduces arbitrary sweeps to a two-shore load DP, with an exact PARTITION restriction.
- [Mondrian integer port divisor law](https://github.com/eliottcassidy2000/math/commit/4f2bd209876cd0ea7de45e6af26901a48576d09a): the marked axis split cannot forget the mandatory denominators; here the marked bridge split cannot forget cumulative loads. The common operation is a retained allocation to two named shores, not equality of the two problems.
- [Peer fixed-depth tree-query budget](https://github.com/eliottcassidy2000/math/commit/1ba91d794dd0fba977de6e6f9424d9762a1c6262) is the complementary one-sided ordering law.

The graph theorem is exact; there is no implication of Collatz, a Moore-57 construction, or arithmetic shtuka existence.
