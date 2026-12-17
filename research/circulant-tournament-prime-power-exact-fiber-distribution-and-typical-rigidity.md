# Exact fiber-size distribution at odd prime powers

The [shell-connectivity theorem](https://github.com/eliottcassidy2000/math/blob/a0607c4defc0c617871be94254c64f5e62fe746c/research/circulant-tournament-all-prime-power-fibers-shell-connectivity.md) computes each labelled cyclic simplex metric fiber at size p^e from a graph on its e valuation shells. Here are an exact finite count of the entire fiber-size distribution at every depth and a uniform-in-depth rarity bound for ambiguity beyond converse. The earlier [prime-cube census](https://github.com/eliottcassidy2000/math/blob/a7bd8ca4ed21c3035fe4ac301634b1c908043f4c/research/circulant-tournament-prime-cube-exact-simplex-metric-fibers.md) is its first nontrivial example.

## A partition counter using two polynomial operations

Fix a proposed partition π of {1,…,e}. Ask only for **no cross edges** between its parts; we will then recover exact components. For shell j, use one tree with a root coset modulo p^j and p children at each deeper level, down to singletons at e. Its generating polynomial indexes the number of plus signs. At a leaf use F(z)=1+z. At parents of level k−1, combine the p children as follows:
```
if j and k are in the same part of π:           F(z)^p
if j and k are in different parts of π:          Σ_t [z^t]F(z) ^p · z^(pt)
```
In the second line the coefficient means the p-th power of the scalar coefficient [z^t]F, not the coefficient of F^p. Work upward from the leaves. Cross-edge absence is exactly equality of child means at **every** such parent, and child lengths are fixed, so in that line all child plus counts must be the same. The child shapes and constraints are identical at a given depth. At the root evaluate at z=1, raise to power (p−1)/2 for the independently chosen opposite root-coset pairs on shell j, and multiply across shells. Call the product W(π). The negative partner word is forced by antisymmetry, and equality of child means in a tree is invariant under that sign reversal.

Let T(π) count charts having exactly π as component partition. Then W(π)=Σ_{σ refining π} T(σ). Subtract previous values in refinement order (or use partition-lattice Möbius inversion) to get each T(π). The number of size-2^c metric fibers is Σ_{|π|=c} T(π)/2^c. This reuses the exact complete-graph partition theme from the [modular M3c read law](https://github.com/eliottcassidy2000/math/blob/cab5a83c30939166673d951f287eb3d8d1180f71/research/m3c-modular-mixed-precision-edge-read-component-filtration.md), but the partition here describes orientation ambiguity in a metric, not the number of additive readouts.

## Quantitative typical rigidity

Choose a cyclic sign chart uniformly, with independent fair signs on the opposite residue pairs. For j<k, there are (p−1)p^(k−j−1)/2 independent parent-coset pairs on shell j at level k−1. In one such parent the child plus counts are p independent Binomial(L,1/2) variables, L=p^(e−k)≥1. Their chance of agreeing is at most 2^(−(p−1)): condition on one value and use the maximum single binomial atom ≤1/2. Thus
```
Pr(j—k absent) ≤ 2^[−(p−1)² p^(k−j−1)/2].
```
Use the following spanning tree on the shell indices: connect 1 with e; for every other index j≤(e+1)/2 use the edge j—e, and for j>(e+1)/2 use 1—j. The minimum separation of its edges is at least floor((e−1)/2). A union bound gives
```
Pr(metric fiber larger than a converse pair)
 ≤ (e−1) · 2^[−(p−1)² p^max(0,floor((e−1)/2)−1)/2]  (e≥2).
```
In particular for fixed p this is exp(−Ω_p(√n)) as e grows. It is an upper bound, not an asymptotic equivalent or a claim that every graph edge is usually present. The two distant hub marks are what avoid assuming adjacent shell links are typically present.

The transfer is about labelled cyclic simplices. It yields neither a global tournament isomorphism census nor a physical Mondrian port or a prime-run estimate.
