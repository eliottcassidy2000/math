# Ferrers bulk rigidity with the boundary avoidance probability retained

In the two-scale refresh problem, the boundary shield and the long matching have different jobs. Here is a quantitative certificate for this separation. It gives an additive penalty for lost edge length and **packed endpoint conflicts**, and it uses the actual probability of avoiding the boundary set rather than paying a fixed cost for suppressing all of its endpoints. This complements [the exact shield constant](riemann_ferrers_exact_square_log_transport_constant_20261210.md) and the peer [crossover and overlap results](https://github.com/eliottcassidy2000/math/commit/749b8614c207ce092eb862a0e655a8d09221e650).

Use a fixed field order q and mark probability π=1−1/q. Write

    v = 1−π²,   a = −log v,
    b = log(1+π³(1−π)/v²),        0<b<a.

Let a deterministic erase set of K=o(√n) entries be partitioned arbitrarily into a boundary subgraph B and a free subgraph F, of size k=|F|. The usual case assigns an edge to B if it meets a designated early row or late column. Regard rows and columns as *separate* vertex classes, even if their numerical indices coincide. Put

    D = Σ_((r,c)∈F) [1−(c−r)/n].

This is the total missed-cut length in units of n. Let P be the maximum number of pairs of distinct edges in F, such that the two edges in each pair share an endpoint, and no edge is used in two pairs. Pairs may share vertices with other pairs. Finally let β_B be the probability of avoiding B when **all** row marks and all column marks of its vertices are independent Bernoulli(π), without choosing a pivot, and put A_B=−log β_B.

If the design achieves correlation at most q^(−H)/n, then it necessarily satisfies

    a D + b(P−D)_+
       ≤ a[k−(log n)/a] + A_B − H log q + o_q(1).           (1)

In particular the same right side bounds (a−b)D+bP. Thus for any fixed δ>0 one can extract a free matching of lengths at least (1−δ)n by deleting at most

    O_q((1+1/δ)[a(k−log n/a)+A_B−H log q+o(1)]).

The extraction can simply remove all edges in a maximal conflict pairing and then any short edges. A negative limiting right side in (1) is impossible. The error is uniform for K=o(√n) in the asymptotic sense; no concentration of endpoints is assumed.

A cruder but purely combinatorial replacement is A_B≤τ(B)log q, where τ(B) is the minimum vertex-cover size of B: require its cover marks to be absent. The familiar all-early/all-late suppression uses τ(B)≤2H for H boundary slots per side. Here the exact event can be substantially less expensive. Conversely A_B≥a·ν(B) for a maximum matching of B, because avoidance implies avoiding a collection of independent edges. These two bounds retain the actual structure of the chosen boundary graph.

## Proof

Use the [trimmed spectral measure](shannon_ferrers_trimmed_spectrum_and_triangular_noise_shield_20261210.md). It is exact on rectangles with at least two kept rows and nonempty tail columns. Discard pivots within M=ceil(4[K+log_q n+1]) of either endpoint and any pivot which is a column of an erased edge; this discards O(K+log n) pivots. At an accepted pivot i, all erased entries seen in the rectangle are ordinary independent-row/column contacts, since the forced column is clean. The crossing graph consists of those edges with r≤i<c. Write k_i for the number of crossing free edges. Fix a conflict packing of size P and let P_i count its pairs with both edges crossing.

Avoiding the crossing part of B is a decreasing event in the row and column keep bits, with probability at least β_B since some constraints have been removed. A crossing isolated contact is avoided with probability v. For two edges sharing one endpoint the joint probability is 1−2π²+π³=v²+π³(1−π). These probabilities refer to groups of edges, not disjoint vertex sets. [Harris positive association](https://doi.org/10.1017/S0305004100034241) multiplies their lower bounds even when groups share vertices, and gives at pivot i

    Pr(avoidance) ≥ β_B v^(k_i) exp(bP_i).

The probability of fewer than two kept rows or no random tail column is O_q(n q^(−M)); subtract it to stay on the exact multirow portion. Since β_B≥q^(−K) and v≥1/q, the displayed lower bound is at least q^(−O(K)), uniformly on accepted pivots, and the subtraction is a factor 1−o(1). More precisely, the elementary bound β_B≥q^(−|B|) gives a product lower bound q^(−K), and the chosen M makes the relative error negligible.

Jensen's inequality for the exponential over accepted pivots gives correlation at least

    (1−o(1)) β_B exp(−a · avg k_i + b · avg P_i).

The normalization V_n=n+O_q(1), and the mass omitted by omitting pivots is immaterial to a lower bound, with accepted fraction 1−o(1). Over all pivots the mean of k_i is exactly k−D. The mean of P_i is at least (P−D)_+: for each packed pair, missing one or both edges costs at most the sum of its two missed-cut fractions, and no edge is counted twice. Restricting these means to accepted pivots changes either by O(K(K+log n)/n)=o(1). Compare to q^(−H)/n and take logarithms to get (1). Finally b<a because two distinct contacts have strictly smaller joint avoidance probability than one of them. Deleting at most D/δ short edges and at most 2P in a maximal conflict packing leaves the asserted long matching.

## Checks and next step

Exact rational enumeration over every boundary/free assignment on 2×2 and 3×3 bipartite banks, for q=2,3,5, checked 59,292 instances of the grouped avoidance inequality (including groups sharing vertices). No finite fit is used in (1). The boundary price A_B is a Bernoulli avoidance probability on the full shield, whereas the recent [finite-width penalty](https://github.com/eliottcassidy2000/math/commit/a07713565b6521745332e684daead9f2c9ab7515) prices the number of shield edges. A useful next test is to evaluate A_B to additive o(H) for the canonical dilute optimum and determine how freely microscopic variants can change it without changing the leading transport profile.
