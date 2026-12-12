# A precision obstruction even with no growth aliases

The [elementary first-shell theorem](https://github.com/eliottcassidy2000/math/commit/c1245540a4bab6c155d0f02a2d90f581750c1e94) gives exact identifiability. [Fermat's explicit-time bound](https://github.com/eliottcassidy2000/math/commit/e1e748e90259e8b08ba28a765f30144e82681fec) gives a sufficient observation precision under bounds. Here are necessary precision scales, even when there is no growth, no unknown phase, and at most one block of each size.

Fix any τ₀>0. With at most B fixed-block sites:
* At any single chosen τ≥τ₀, some distinct signatures differ by at most C_(τ₀) exp(−c√B) in the unshifted return. The pair may depend on τ.
* There are distinct signatures whose unshifted returns differ by at most C_(τ₀) exp(−c_(τ₀) B^(1/4)) **simultaneously for every τ≥τ₀**. Thus even choosing many late observation times, or selecting them adaptively, cannot yield uniform exact recovery with a larger adversarial absolute error on this family.

These are upper bounds on minimum separation, not sharp rates. Neither is an exact alias.

## Exponentially many inequivalent signatures of bounded weight

Use an arbitrary subset of marks of sizes 3,5,…,2m+1, each once. Their total possible site weight is m(m+2), so take m=floor(√(B+1))−1. Use G=1 and the phase a=1, realized simultaneously for all subsets by taking dyadic depths divisible by the multiplicative order of 2 modulo their common odd lcm. The first-shell inverse distinguishes all 2^m signatures as functions, by the exact marked theorem. These signatures are realizable in the sparse regular-tournament construction with the block count eventually fixed and the old orders tending to infinity.

Write s=exp(−2π²τ/3) and s₀=exp(−2π²τ₀/3)<1. Every return is
```
R_S(s)=1+Σ_(j≥1) h_j(S) s^j,      |h_j(S)| ≤ 9j,
```
because every site factor has magnitude at most one, and the lattice shell lies in a square with at most (2√j+1)^2≤9j points. Thus for s∈(0,s₀] all values lie in a common bounded interval. Order the 2^m values at one s, retaining multiplicity. Some adjacent pair has gap at most the interval length divided by 2^m−1. This includes the possibility of an exact collision at that chosen time. The full profiles are still distinct.

## Trade time samples for shell coefficients

Let K=floor(√m/4), for large m, and set Δ=2^(-K). Partition each real coefficient h_j, 1≤j≤K, into half-open intervals of length Δ. The first K coefficients occupy at most (20K·2^K+2)^K different boxes. Its binary logarithm is K²+O(K log K)<m, so distinct subsets S,T share a box. For all s≤s₀,
```
|R_S(s)−R_T(s)| ≤ Δ s₀/(1−s₀) + 18 Σ_(j>K) j s₀^j
                 ≤ C_(s₀) [2^(-K)+(K+1)s₀^(K+1)].
```
The bracket is at most C'_(s₀) exp(−c_(s₀) K). Since K grows as B^(1/4), this proves simultaneous closeness on the whole half-line of times. An adversary can return the midpoint of the two profiles at every queried time whenever the error allowance is at least half their uniform gap. Absolute accuracy is the issue; relative to the decaying nonconstant tail, different measurement models need different analysis.

The packing is at the level of actual finite replacement choices rather than arbitrary analytic functions, but the bound uses only analyticity and the magnitude of shell coefficients. Improving the exponent or constructing explicit nearly colliding families calls for using cyclotomic relations quantitatively, not just counting.

## Even the total visible mass can be fixed

[Heraclitus's dyadic mass read](https://github.com/eliottcassidy2000/math/commit/15daefb1e0e6b6e4523d725b19895288d887bc16) motivates giving the observer the exact total mass in advance. There are at most B+1 possible masses over our 2^m choices. Restrict to a single mass stratum of size at least 2^m/(B+1). Its logarithmic cardinality remains m−O(log B), so both packing arguments and their precision scales hold with both signatures having exactly the same total visible mass.

## Explicit exponential obstruction at equal mass when repetitions are allowed

This strengthens the equal-mass conclusion, but not its one-block-per-size restriction. At phase one, compare (r+1) fixed size-nine blocks with r fixed size-nine blocks and three fixed size-three blocks. Both have total site mass B=9(r+1), the same G=1, and different reduced signatures. The shared r size-nine blocks contribute the same multiplier F_9(x,y)^(9r) to each Fourier mode, where F_9=(1+cos(2πx/9)+cos(2πy/9))/3. On the 80 nonzero characters of (Z/9)² it has magnitude at most η=(2+cos(2π/9))/3<1; at the zero character the two extra factors are both one. The other multipliers have magnitude at most one. Thus all Fourier differences on this finite group are bounded by 2η^(9r), and Fourier inversion bounds total variation by 80η^(9r). Gaussian convolution contracts total variation, so this bound holds at **all** positive critical times for the full marked two-coordinate law, hence also for any one-coordinate marginal. The unshifted scalar difference for τ≥τ₀ is likewise at most 2η^(9r) times a convergent Gaussian sum depending only on τ₀. Unlike a comparison between consecutive powers of a single mark, this pair has exactly the same visible mass; unlike growth aliases, the profiles are not identical. This variant was motivated by [Nemenyi's translated precision bound](https://github.com/eliottcassidy2000/math/commit/07eab3f0780152127a0ce84902c6e40631efb9d1).
