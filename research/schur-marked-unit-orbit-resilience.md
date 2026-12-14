# Marked-orbit resilience beyond the staggered Schur template

[Fermat's marked phase template](https://github.com/eliottcassidy2000/math/commit/ccd11a1579b89181bfccb11c4d50ac3a2e36f77a) can lose a triple solely because the prescribed absorptions split the relative phase into short runs. Here we ask the complementary question in the **full prime unit-orbit Schur hypergraph**: after a prescribed set of labels is already used, how many internal triples can the remaining labels always realize? This is a residual packing theorem; it does not claim an external absorption can be arranged at any chosen labels.

## Exact thresholds

At p=127 every survivor set of size at least **five** reaches its counting bound floor(size/3), with sharp threshold. There are exactly 204 exceptional three-sets and 27 exceptional four-sets; each exceptional set has no Schur edge. At p=337 and p=601 every set of at least **four** reaches the bound, with respectively 16 and 56 exceptional triples. At p=31 and p=73 every three-set of distinct orbits is an edge, so arbitrary deletion preserves the counting bound at every size.

For removals in opposite pairs, p=127 guarantees the bound from **three surviving pairs**. Exactly nine of the 36 possibilities with two surviving pairs fail: label pairs by i and i+9, using cosets of 3^i in the order-18 quotient. The two pair indices differ by ±4 modulo 9 precisely in the failures. This bad-partner graph is a nine-cycle rather than a contiguous run in the original phase order. At p=337 and p=601 all opposite-pair survivor sets reach the bound, because their size is even and those of size at least four were already covered.

## Finite proof

Let H=<2> in F_p^× and k=[F_p^×:H]. Use a generator g of the quotient. Every oriented relation with unit entries can be divided by its output to take the form x+(1−x)=1. Conversely each x not 0 or 1 gives an edge with quotient labels (0,ind(x),ind(1−x)) provided the labels differ, and multiplying by g^j gives each translate. This lists exactly the complete Schur hypergraph, not just three-consecutive-column templates.

The [replay](../04-computation/schur_marked_unit_orbit_resilience.js) checks the following bounded data. Columns 3–5 count edge-free survivors; column 6 counts survivors without a partition into two triples.

| p | quotient size | edges | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|---:|
|31|6|20|0|0|0|0|
|73|8|56|0|0|0|0|
|127|18|612|204|27|0|0|
|337|16|544|16|0|0|0|
|601|24|1968|56|0|0|0|

No larger search is needed: for size ≥6, choose any six surviving labels, use their two disjoint triples, and recurse. The residual four- and five-set cases are as recorded, and a residual zero, one or two already meets its bound. The same code tests all opposite-pair four-sets at 127. Every check is over ordinary integer cosets and subsets of at most six elements.

## Analytic dense-coset regime

For any odd prime p, a sufficient condition for **every** three labels to be a Schur edge is
```
p − 2 − 3(k−1) − (k−1)(k−2)√p > 0.
```
To see this, prescribe quotient labels for x and 1−x using the order-k multiplicative character and expand the two coset indicators; extend even the trivial character by zero at zero. In the sum multiplied by k², the trivial-trivial term is p−2. There are 3(k−1) terms of magnitude one (one exponent trivial or the nontrivial characters inverse). The other (k−1)(k−2) terms have magnitude √p, by the elementary Gauss-sum identity for Jacobi sums. The phases from the desired coset labels have modulus one. This lower bound guarantees a normalized solution for **any** requested labels, not merely a single good transversal. The inequality is sufficient only; several complete hypergraphs occur well below it.

The [marked phase formula](https://github.com/eliottcassidy2000/math/commit/ccd11a1579b89181bfccb11c4d50ac3a2e36f77a) distinguishes surviving labels from admissible local triples; the [cubic-character criterion](https://github.com/eliottcassidy2000/math/commit/7495657d60df768162344eba9afed57157344ebf) gives the normalized character witness; [punctured Gilbreath controls](https://github.com/eliottcassidy2000/math/commit/209cc86c8e724119d1d63720e50cad367fbb0c2f) motivate checking every adversarial survivor pattern rather than a representative deletion. No assertion is made about external-route realizability, prime gaps or global descent.
