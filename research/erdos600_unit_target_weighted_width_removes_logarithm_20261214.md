# Counting the neighbor sum removes the logarithm from the decoder

For every fixed excluded minor J, marked unit resizing with target gain K is decidable in

    2^O_J(sqrt(K)) · poly(input size)

and returns an actual move on YES. This improves [Euler’s separator decoder](https://github.com/eliottcassidy2000/each-problem/blob/dcbb38cab6933fd97436f27b121d99a6e80120fa/erdos-600/unit-target-excluded-minor-subexponential.md) by removing the logarithm in its exponent. The two ingredients are delayed maximization at a type vertex and the weighted-treewidth estimates of [Marx, Pilipczuk and Węgrzycki, Theorems 1.1 and 1.2](https://arxiv.org/html/2612.17200v1#S1.SS1). Those theorems concern the graph structure; the degree-sensitive state construction below is the application to this marked objective.

## The large type label need not cross a separator

Start from the [minor-free marked compression](https://github.com/eliottcassidy2000/math/blob/40f8811d211d245309c32d853a5e794ca5191e76/research/erdos600_unit_target_shallow_minor_bit_compression_20261214.md). The dependency graph G contains the named boundary sites and one vertex per residual type, with boundary edges and actual representative-to-boundary incidences. It is a subgraph of the eligible graph and still excludes J. It has O_J(K) vertices and edges. For each type v precompute the polynomial-size menu f_v(z) giving its best marked linear score at net sign z. The actual interaction with the boundary is

    z · Σ_(u adjacent to v) x_u.

The old decoder guessed z while v was still in the bag, even though there is no edge between different type vertices in the dependency graph. Instead store the partial sum s_v of already processed neighboring boundary signs. It is an integer in [−deg_G(v), deg_G(v)]. Choose z only when forgetting v, at which point s_v is full. This is exact because the only other effects of z are its own menu and its contribution to a constant number of global total registers.

## Weighted width measures information, not numerical capacity

Give boundary vertices weight 2, and each type v weight max(1,ceil(log₂(2deg_G(v)+1))). Each bag's state count for local variables is at most the power of two of its weight. By log²(2d+1)=O(d+1),

    Σ vertex_weight² = O(|V(G)|+|E(G)|) = O_J(K).

Theorem 1.2 of the cited paper bounds weighted treewidth by O_J(sqrt(K)). Theorem 1.1 finds in polynomial time a decomposition whose weighted bag size is O(weighted treewidth)+O_J(max vertex weight), also O_J(sqrt(K)). Its runtime parameter |E(G)|+Σ vertex_weight is polynomial here because the weights are explicitly small integers. Replace this decomposition by a nice rooted one with edge-introduction nodes; adding such nodes uses only existing bags or subsets, preserving the weighted bound.

## Exact transition ledger

- A boundary vertex in a bag stores its ternary sign. Introducing an incidence edge uv with u on the boundary and v of type increments s_v by x_u. Each incidence is introduced once.
- An explicit boundary edge is charged its product at its introduction. Charge each boundary linear term and outside-shore total exactly when its vertex is forgotten. A small exceptional explicit remainder can be included with ternary signs and actual edges; it is a subgraph as well.
- A type is introduced with partial sum zero. At its forget node enumerate every menu value z, add f_v(z)+z s_v, and increment the total of its shore by z. The type no longer occurs in a later bag, so every incident edge has by then been introduced. An isolated residual type can use the outside-shore total.
- At a join identify boundary signs and add partial sums and forgotten totals from the two children. Edges were introduced once and only forgotten variables contribute to the global totals, so no contribution is doubled. For identical resulting state keep the greatest paid value.
- At the empty root enforce total sign zero and add the product of the two shore totals; this is the dense complete bipartite term intentionally left out of G.

The totals are three integers of polynomial range by the capacity compression. Each table thus has 2^O_J(sqrt(K))·poly(input size) entries, and even direct pairwise join processing keeps that exponent. Backtracking chooses an actual net sign at each type and realizes it via the sorted menu on the original sites. The removed logarithm is specifically the cost of carrying all net signs at once; each bag now pays for the size of the corresponding neighbor sums.

The fixed-minor hypothesis is used for weighted decomposition, not merely for the earlier density-based compression. This does not claim the same running time for every depth-one-sparse class, and does not solve the unrestricted Erdős #600 gap.

## Archive transfers

- [Two-step staircase boundary](https://github.com/eliottcassidy2000/math/blob/78a309d161e4f795b34392e8a9392a82bec66063/05-knowledge/results/shannon_staircase_two_leg_boundary_power_diagonal_20261212.md): count the common corner once. Here explicit edge introductions make the join count disjoint even when a type is live in both children.
- [Fourth resultant log-jet](https://github.com/eliottcassidy2000/math/blob/78a309d161e4f795b34392e8a9392a82bec66063/01-canon/theorems/THM-3013-symbolic-fourth-resultant-log-jet-P4.md): keep the small coefficient register before specializing the later response. Here the partial neighbor sum, rather than the as-yet unchosen type label, carries that register.
- [Definition-first metagraph sequence registry](https://github.com/eliottcassidy2000/math/blob/78a309d161e4f795b34392e8a9392a82bec66063/05-knowledge/results/metagraph_aspect_sequences_20261111/analyze.py): group by the information that a later operation actually needs. Type menus are evaluated only at their last occurrence, while the global shore totals retain the dense interaction separately.
