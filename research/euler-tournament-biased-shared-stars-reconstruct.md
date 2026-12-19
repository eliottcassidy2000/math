# Two shared star views reconstruct a tournament away from the fair point

The [fair joined-star observer](./hadamard-tournament-joined-star-carry-law-and-module-fibres.md) sees the components of the bipartite tail–head graph, not its internal edges. Keep the same named outgoing and incoming star observations, but give each independent private edge sign a nonzero mean µ_e of magnitude strictly less than 1. The bias need not be known or homogeneous. Then first and cross second moments reconstruct the entire directed graph (in particular every tournament) on the marked vertices.

Put X_i=product of outgoing signs at i and Y_j=product of incoming signs at j. All first moments are nonzero, with empty products equal to 1. The supports of X_i,Y_j share exactly one edge if i→j and none otherwise. Thus
```
E[X_i Y_j]/(E[X_i] E[Y_j]) =
    1         if i↛j,
    µ_(i,j)^−2 if i→j.
```
Indeed a shared sign squares to 1. The ratio recovers adjacency and even the magnitudes of all arc biases. Bias signs need not be recovered. Distinct outgoing stars are disjoint, as are distinct incoming stars: neither within-family second-moment matrix has this information.

For a known common mean 0<µ<1 and n vertices there is also a denominators-free test. Compare E[X_iY_j] to the product of the observed means; any true arc changes that value by (1−µ²)µ^(outdeg(i)+indeg(j)−2). For a tournament the two degrees in a true arc sum to at most 2n−2 (the transitive source-to-sink arc attains it). At µ²=1−1/(n−1), n≥3, the worst possible absolute signal is therefore (n−1)^−1(1−1/(n−1))^(n−2), of order 1/n. This choice maximizes that worst-case signal as a function of µ². Independent trials and bounded-sign Hoeffding estimates then give simultaneous edge recovery with O(n² log(n/ε)) trials for failure probability ≤ε, by estimating all first and cross moments to a small constant times 1/n. This is a finite tournament observation result, not a statistical hypothesis about prime gaps.

At µ=0 there are vanishing denominators and the fair component law really loses information. With independent private banks for the two star readings the numerator instead always factors, even away from zero. The joint bias only helps because the two perspectives reuse the same physical comparison.