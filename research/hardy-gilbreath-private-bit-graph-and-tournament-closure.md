# A private carry bit reads independent sets, or marked tournament closures

This extends [Shannon's Fibonacci endpoint count for overlapping length-three windows](https://github.com/eliottcassidy2000/math/blob/a5fd0fa9764638926e8f03b59c6dde604a9bf06e/research/shannon-gilbreath-pascal-carry-fibonacci-components.md). The graph and tournament models below are synthetic marked-carry constructions. Only the actual path with the specified starts is the original one-dimensional carry packet.

## The undirected read

Put independent fair bits X on the vertices of any finite simple graph G, and give each edge uv a private independent fair bit Y_uv. Define A as the XOR of X_u Y_uv X_v over the edges. Conditional on the selected vertex set U={v:X_v=1}, averaging over the private bits kills the signed expectation (−1)^A if U contains any edge, and gives one otherwise. Thus

    E[(-1)^A] = number of independent sets of G / 2^|V|,
    Prob(A=1) = (1−E[(-1)^A])/2.

For a path with eight edges this gives 89 endpoint selections out of 512, exactly the length-three carry case. Closing the path to a ring replaces the Fibonacci count with F_(n−1)+F_(n+1) for n vertices: distinguish whether one specified vertex is absent or present. On the Petersen graph the independent set counts by size are 1,10,30,30,5, giving bias 76/1024=19/256, hence probability 237/512. This is the independent-bit model, not the probability of a prime-gap event.

If each edge has s−2 private fair bits rather than one (s≥3), multiply all those bits into its monomial. Then the same conditioning gives the exact weighted sum 2^(−|V|) sum_U q^e(U), where q=1−2^(3−s) and e(U) is the number of graph edges within U. Length three gives q=0, so only independent sets contribute. For a path, the formula is a two-state transfer with matrix entries 1 except the 11 entry q, and with the usual 1/2 factor for each new fair vertex bit. For a cycle, the expectation is the trace of the n-th power of that matrix divided by 2^n.

## A direction mark changes which sets survive

For an oriented edge u→v, change only its terminal mark. Use X_u Y_uv (1−X_v). Now the signed average survives exactly when U has no edge to its complement, i.e. when U is closed upward along directed paths. In a tournament, collapse strongly connected components. Between two different components all arcs have the same direction, and the resulting acyclic tournament is totally ordered. Therefore the surviving sets are exactly final segments of components, including the empty and full sets. For a tournament with c components on n vertices,

    E[(-1)^A] = (c+1)/2^n.

The orientation-insensitive undirected read of the same complete graph always gives (n+1)/2^n. Thus the arrow mark replaces independent sets by reachability closures. It retains the number of strong components but not their internal orientations. This is an explicit information loss in a tournament-tiling observer, not a transfer of Gilbreath carry statistics to primes.

At four vertices the transitive types give 352 odd outcomes among 1024 bit assignments (24 labeled tournaments); triangle-plus-source/sink gives 416 (16 labeled tournaments); the strongly connected types give 448 (24 labeled tournaments). Exhaustive enumeration checked every arrow orientation and all assignments to its four shared bits and six private bits. For the Petersen calculation all 1024 vertex subsets were enumerated; the private-bit average above is exact.
