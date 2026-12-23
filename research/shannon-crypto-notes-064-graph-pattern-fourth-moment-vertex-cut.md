# Independent graph-pattern trace sums: exact fourth moment reads vertex cuts

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000064-key-agreement-from-planted-clique/README.md. Transfer only the abstract pattern count over independent random edge matrices. This is standalone graph/tensor probability, no planted-signal procedure, security claim or attack.

Let G=(V,E) finite simple graph without isolated vertices. For each edge give an independent N×N array of independent mean-zero Rademacher signs (orient the two endpoints once). Count
    Z_G=Σ_{labeling i:V→[N]} Π_{uv∈E} X_uv(i_u,i_v).
Variance is N^v, v=|V|, since distinct assignments yield a distinct physical variable on some incident edge. Write W=Z_G/N^(v/2).

## Exact fourth moment theorem
    E W^4 = Σ_{S⊂V} ((N−1)/N)^|S| (1/N)^(v−|S|) 3^c(G[S]).
Here c counts connected components, c(empty)=0. This is the component partition function of independent site retention with retention probability 1−1/N.

Proof. Expand into four replicas. At each incident vertex, all label values across replicas must occur with even multiplicity, since every edge variable must appear even times. A vertex is either all equal (N choices) or two distinct paired labels, with three pair partitions of four named replicas and N(N−1) choices for each partition. For an edge between two paired vertices, the two pairings must agree: differing partitions intersect in singletons and give four different independent signs, so contribution zero. Edges incident to an all-equal vertex impose no condition. Hence the paired vertices form S, and each connected component of G[S] chooses its one common pairing in three ways. Weight product and normalization give formula.

For connected G, subtract 3:
    E W⁴−3 = −2 N^(−v) + Σ_{S: c(G[S])>=2} ((N−1)/N)^|S| N^(−|V\S|) (3^c−3).
If G is complete, the result is exactly 3−2/N^v; otherwise leading excess has order N^(−κ), κ the minimum size of a vertex set whose deletion disconnects G into at least two nonempty components. Leading coefficient Σ_{cut C size κ}(3^c(G−C)−3). Thus the first non-Gaussian moment correction measures a vertex-cut distribution, not just the number of pattern edges. For cycles C_l,l>=4 coefficient is 3l(l−3) at order N^(−2). For C5 it is30. For K3,3 coefficient48 at N^(−3) (two 3-cuts, three survivor components each). Petersen has exactly ten minimal vertex 3-cuts, each leaves two components, giving60/N³. For K5 the excess is exactly −2/N⁵. The named cut counts for C5, K3,3, Petersen were verified by exhausting all subsets (32,64,1024 masks). These are precise graph structural distinctions, not embeddings between the graphs.

## All even moments
For 2r replicas replace the three pairings by all partitions of [2r] into even-size blocks. At vertex u choose partition π_u; weight (N)_(|π_u|) is the falling factorial assigning distinct values to blocks. Along an edge every intersection of a block from π_u with a block from π_v must have even cardinality. Sum the product of weights over compatible assignments and divide by N^(rv) for the normalized moment. This is exact for each r. For connected G the leading term comes from partitions with r blocks (all pairs); compatibility forces the pair partition identical along all edges. There are (2r−1)!!, so every fixed even moment tends to the Gaussian moment. Odd moments vanish because total replicas odd cannot all edge variables occur evenly. The first fourth-moment correction is the exact cut law above.

## Archive roots
- [binomial-obstruction-and-unit-coset-moment-lift.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-obstruction-and-unit-coset-moment-lift.md): a named rational moment constraint forces an exact divisibility budget; the present even partitions supply the exact combinatorial moment budget.
- [collatz-variable-length-wheel-neutral-point-moment-read.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-variable-length-wheel-neutral-point-moment-read.md): physical time moments require retaining order rather than just labels; here replica partitions are named and cannot be replaced by their size alone.
- [cycle-product-biclique-torus-tilings.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cycle-product-biclique-torus-tilings.md): cycle-product torus tilings count compatible rectangles; our edge patterns glue equal pairings on components, and the higher partition rule generalizes the compatibility test.

Peer connection: the doubled-tree private witness and named cut budgets concentrate information at graph separations. Here the exact fourth-moment coefficient directly counts minimal vertex separations for K5, K3,3 and Petersen, supplying a quantitative structural dictionary.
