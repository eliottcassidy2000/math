# Degree two is the tractable side of compact exact-score decisions

**Theorem.** Exact-score balanced unit resizing is fixed-parameter tractable in the fiber alphabet size t on actual compact cap-one bases of maximum degree at most two, even with binary sizes. Together with the [degree-four outerplanar cycle-wire reduction](https://github.com/eliottcassidy2000/math/blob/a7fd313a5456b652d5939b9e43e592ea9d55ae8e/research/erdos600_exact_score_degree_four_cycle_wires_alphabet_k_plus_two_20261214.md), this is a degree boundary for the decision problem: degrees in a cap-one base are even, so there is no intervening maximum-degree-three case. This does not settle counting or sampling the exact slice.

More generally the decision problem is FPT jointly in t, the base maximum degree Δ, and a bound s on the order of an eligible component. The eligible graph is induced by the movable fibers, not the entire base; fixed-site connectors may make the underlying cap-one base connected.

## Named signatures, grouped by type

Start with the [alphabet score formula](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md). The exact increment for signs x is
```
Σ_(eligible v) (Σ_i λ_i a_i(v)) x_v + Σ_(eligible uv) x_u x_v.
```
Here λ_i are the distinct original sizes and a_i(v) counts all base neighbors of size λ_i. Preserve at each eligible vertex its own size index, its allowed unit moves, and the t named counts a_i(v). Each count is an integer in [0,Δ]. Any local legality filter on a cap-one lift can be included in the allowed moves: each old edge sees the fiber of its unique base page, so an edge-cap test is a size test on one vertex, not a coupling between choices. Fiber positivity is also a vertex test.

Take the canonical labeled graph type of each eligible component on at most s vertices, with these vertex marks. The number of possible types is a function of t,Δ,s alone, since the actual sizes themselves are global constants and only their indices enter labels. Canonicalization can try all s! orderings. For every type τ, enumerate its ≤3^s choices of local signs, and for each write the pair (β,γ) for balance and exact score increment. Keep one representative assignment for each pair within each type if only decision/witness is needed. Fixed-neighbor contributions have already been incorporated into the labels; the quadratic part couples no distinct eligible components.

## One integer count per type and response

Let m_τ count components of type τ. For each distinct response r of that type use a nonnegative integer n_(τ,r), and impose
```
Σ_r n_(τ,r) = m_τ for every τ;
Σ_(τ,r) β_(τ,r) n_(τ,r)=0;
Σ_(τ,r) γ_(τ,r) n_(τ,r)=requested exact score.
```
The number of integer variables is bounded by a function of t,Δ,s; score coefficients may still be exponentially large but have polynomial bit length. [Lenstra's fixed-variable integer programming algorithm](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf) gives FPT decision in these parameters, and a feasible vector can be lifted to named components by assigning the specified counts of their representative local choices. Conversely every actual move gives a feasible count vector. This is not the earlier register convolution with polynomial numerical range raised to the t-th power.

In a cap-one graph each neighborhood is a perfect matching. Under maximum degree two every nontrivial connected component is a triangle (each edge has its page, and all three vertices of that page then exhaust their degrees). Hence the eligible order bound s≤3 holds automatically. The recipe proves FPT in t alone at this degree. At degree four, the hard cycle wires have unbounded eligible component order; bounded degree controls the marked local choices but does not control the length of an arithmetic wire.

Counting feasible count vectors alone would not count physical sign assignments: distributing a response among named components has multinomial weights and a response may have multiple local witnesses. No FPT counting claim is implied. The result distinguishes the degree transition for exact scores on compact lifts, not the Erdős #600 extremal gap.
