# Boundary forests: an exact depth tariff and a two-pass recursion

In [Kaczynski's graphic formula](https://github.com/eliottcassidy2000/math/blob/83e8d0d23d3a3e9aeafce7fd9994f8dafe110a14/research/frobenius-witt-graphic-forest-factor-uniform-euler-upper.md), the critical projected clade factor P is a weighted forest count, with edge activity equal to the clade depth. The tree structure gives a linear-size arithmetic circuit for the polynomial and **all** its marginal gains. It also gives the sharp independent-of-neighbor cutoff for optimizing the surrogate P(l) q^(−Σ γ_C l_C). It does not optimize the exact local integral, which is only comparable to that surrogate.

## Open the cyclic boundary at the root

The bottom-up two-state gluing was also obtained independently in [Cauchy's contemporaneous source note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/69052f76d3fd24bd752e50308636aed789ff4e5a/sources/split-witt-clade-forest-two-state-gluing.md); the new step here is the downward context and exact tariff. Keep the two outer boundaries distinct temporarily. Each clade C is a contiguous interval. Inside it, its immediate children (include singleton leaves so they partition the interval) form a **series** chain of networks. Its own boundary chord has activity w and is in **parallel** with that chain. An absent chord has w=0. Empty leaf intervals have counts (A,B)=(1,0), where A counts forests with the two terminals disconnected and B counts forests with the terminals connected. For child pairs (A_i,B_i), set S=∏(A_i+B_i), T=∏B_i. Then

    A = S−T,    B = T + w(S−T).

A chain joins its ends exactly when all child networks do. The chord can only be added to a chain forest where the ends were disconnected. At the root take w=0 and keep **A**, because identifying the two distinct outer boundaries turns a path between them into a cycle and preserves acyclicity otherwise. This also handles the case of parallel chords after closing the root. For example, disjoint triple children that fill the bank give ∏(1+c_i)−∏c_i; for a nested family the whole child pair, not just its total, must be propagated. This is series-parallel connectivity tracking, not a claim that the final cycles have independent probabilities.

## One downward message per node

Outside a clade, write the final count as aA+bB (holding all outside activities fixed) and put R=b/a. Here a>0 and 0≤R≤1; at the root R=0. Write p_i=B_i/(A_i+B_i), p=∏p_i, the connection probability for the child chain. The connection probability at this node after its parallel chord is

    1 − (1−p)/(1+w(1−p)).

Expanding aA+bB as a combination of a child's A_j and B_j gives the exact downward recurrence

    R_j = 1 − [1−R/(1+Rw)] ∏_(i≠j) p_i .

This also proves the range of R_j. Products excluding one child can be computed with prefix/suffix products, including zero children without any division by their probabilities. Thus both passes take O(number of tree nodes) arithmetic operations.

The gain from increasing the clade's own depth w by one is exactly

    P(w+1)/P(w) = 1 + m/(1+wm),    m = R(1−p)/(1−p+Rp).

Derive it by dividing aA+bB by aS, giving 1−p+Rp+Rw(1−p). All finite p are below 1 where this expression is used, so its constant term is positive. Increases elsewhere in the tree cannot make this gain larger: descendants increase p, while outside increases can only decrease R, by the displayed recursion (it is increasing in parent R, decreasing in the parent chord's w and in the sibling probabilities). The expression for m increases in R and decreases in p. This is the exact diminishing-return version for this marked laminar family; the more general series-parallel negative-correlation setting is treated in [Erickson's first-author account](https://alejandroerickson.com/2013/11/28/016-negative-correlation-properties-for-graphs.html).

## Exact conditional depth optimum and a uniform clip

For a charged chord with fixed outside and inside-child activities, let α=q^γ−1>0. The normalized forest surrogate gains on the step w→w+1 iff m/(1+wm)>α. If m=0, keep w=0. Otherwise a smallest maximizing nonnegative integer depth at this coordinate is

    max(0, ceil(1/α−1/m)).

Ties are resolved at the smaller depth. Since m≤1, any vector of depths can be clipped, without decreasing the surrogate, at the coordinatewise caps max(0, ceil(1/(q^γ−1))−1). For a chord that is a bridge in the available boundary graph, m=1, proving the outside-independent clip sharp. A proper isolated triple with other residue-singletons gives such a bridge. In particular if q^γ≥2, that clade never needs positive depth to maximize the surrogate with its other coordinates fixed. Large positive depth elsewhere cannot reverse this test. The cap is for the forest surrogate at fixed topology and charge, not for normalized slopes exactly, and not a substitute for [cross-ratio height decay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1e78f8b9cccd0df6146fb6d465a6cce532a8f6eb/sources/frobenius-witt-residual-product-cross-ratio-northcott.md) or cross-prime gluing.

I checked the two passes against independent subset enumeration and single-depth increments on 225 binary laminar trees (243 marginal checks). The exact proof uses just the series and parallel composition, so it covers arbitrary branching and zero activities. The representation echoes the [Erdős–Straus forest ledger](https://github.com/eliottcassidy2000/math/commit/be02b40cb52fdac480cc058ba9a3626d61ee5779) but here connectivity at two **named** boundaries is the sufficient interface: replacing both states with their sum loses the root closure constraint.
