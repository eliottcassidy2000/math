# Level five: cusp mass, two marked axes, and MRB eta slices

## Twelve cusps are not twelve tournament classes

The [level-five modular calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/9435821103aa364c9d6c126867ec8670a0cbb44a/abstract-concepts/sixty-divisor-cover-clock-and-natural-cutoffs.md) gives index 60 in PSL₂(Z), index 120 in SL₂(Z), and χ(Γ(5))=−10. In the projective cover the twelve cusps are the cosets A₅/C₅: a base cusp stabilizer is generated projectively by the parabolic translation, whose image modulo five has order five. The deck action is transitive. Every involution acts without fixed cusps, since no conjugate of the stabilizer C₅ contains one. A chosen Klein four acts freely, giving three four-point orbits; selecting one marked orbit makes an artificial 4+8 partition, but the full deck group preserves no such partition.

The [proved converse peak](https://github.com/eliottcassidy2000/math/blob/1028e5d1b7733e1ca6d3c24d978cb4f4df10c111/05-knowledge/results/five_thresholds_hoffman_singleton_20261124/README.md) is different. At order five the twelve tournament classes have eight fixed under converse and two pairs exchanged, hence ratio 8/2=4. The marked anti-involution has two transposed vertex pairs and one center, with two extra center bits. This explains the extra mass before forgetting the marks. An equivariant identification of the two twelve-element sets with converse sent to a deck element is impossible: the faithful transitive coset action has no involution with eight fixed points. A count coincidence is not an action isomorphism.

## The exact factorial factor and the hyperbolic area

Let W_n=π^(n/2)/(n−2)! for n≥2. The normalized adjacent and same-parity ratios are √π/(n−1) and π/[n(n−1)], respectively. Thus W_n itself peaks at n=3 (even subsequence at n=4), not n=5. The standard unit-ball volume has the different denominator Γ(n/2+1); its maximum at integer dimension five was already distinguished in the archived converse calculation. The [factorial-web archive](https://github.com/eliottcassidy2000/math/blob/0e64888570b0421dcec5614925b5e88cc4bf46fc/05-knowledge/results/factorial_web_s20ax.out) has yet another factor, (1/2)_(n−2)/(n−2)!, with a numerator Pochhammer rather than a Gaussian scale.

There is nevertheless an exact level-five area normalization:
```
W_6 / W_4 = π/12 = −π χ(SL₂(Z)) = area(Y(5))/240.
```
Indeed the finite-area torsion-free surface Y(5) has Euler characteristic −10 and curvature −1, so area 20π by Gauss–Bonnet. The denominator 240 counts twice the SL index. This is a real calibration of the ratio, not a proof that the extrema move together.

There is also a geometric source for the **shifted factorial**. In [Kurz, §II.5](https://arxiv.org/pdf/2612.18485#page=58), write a_i for the axis counts of the cell-adjacency spanning tree. For a lower-corner hull P put H(t)=vol_d([0,1]^d+tP). Successive extrusion by each unit coordinate segment gives coefficient t^k equal to the sum of k-dimensional coordinate-projection volumes of P. Kurz bounds each by the coordinate simplex product divided by k!. An axis star P=conv(0,a_1e_1,…,a_de_d) attains all terms simultaneously, so H(t)=Σ_{k=0}^d e_k(a)t^k/k!. Distinguishing an **ordered pair of axes** in a term gives H''(t), with coefficient e_k(a)/(k−2)! at t^(k−2). In the continuous equal-extension star a_i=√π, its top coefficient is exactly W_d. This is a tagged simplex-volume invariant, not the unmarked convex hull volume of an integer polycube. With fixed integral sum of the a_i, each marked coefficient is maximized by balancing the axis counts: moving a unit from a larger count to a smaller when their gap is at least two increases their product, while their sum stays fixed. The e_k change is the product increment times e_(k−2) on the other axes. Thus one balancing move works simultaneously for the two-marked terms. None of this identifies a tournament class with a polyomino.

## The MRB slice in which both π and −1/12 actually occur

Extend the [entire MRB deformation](https://github.com/eliottcassidy2000/math/blob/2da454407b78bb237fefdfff0e980b05369df366/05-knowledge/results/mrb_signed_laplace_zero_geometry_20261210.md) by an index weight:
```
M(s,z) = Σ_{n≥1} (−1)^n n^(−s) (exp(z log(n)/n)−1).
```
It is initially absolutely convergent for Re(s)>0 and extends to an entire function of both variables:
```
M(s,z) = Σ_{k≥1} (−1)^(k+1) z^k η^(k)(s+k)/k!.
```
On any compact s-set, take an integer K>1−min Re(s). For k≥K bound the absolutely convergent eta derivative by Σ_{n≥2} n^(−min Re(s))(log n/n)^K e^(−(k−K)), using log n/n≤1/e. This gives normal convergence on compact z-sets, and the remaining finitely many eta derivatives are entire. At (0,1) this equals the ordinary MRB constant by the conditional k=1 term and absolute convergence of higher terms. This develops the [Burns eta expansion](https://marvinrayburns.com/ThegeometryV11.pdf) rather than evaluating the constant.

In particular ∂_z M(s,0)=η'(s+1). The two adjacent negative index slices give
```
∂_z M(−1,0) = (1/2) log(π/2),
∂_z M(−2,0) = −3 ζ'(−1) + 4 log(2) χ(SL₂(Z)).
```
These follow from η(u)=(1−2^(1−u))ζ(u), ζ(0)=−1/2, ζ'(0)=−log(2π)/2 and ζ(−1)=χ(SL₂(Z))=−1/12. Thus π and the arithmetic Euler characteristic appear in explicit neighboring **slopes of the weighted family**, not as a formula for M(0,1). The archived fact that the largest negative paired MRB drop is 5→6 remains a separate fact about the shape of n^(1/n).

## What transfers from the linked Lean theorem

The [linked Lean statement](https://github.com/cameronfreer/vc-simpler/blob/main/VCSimpler/FO/DecidableFirstOrderCounterexample.lean#L18-L42) asserts a complete graph theory with decidable consequences and decidable universal–existential axiomatization; the models are infinite diameter-three graphs, homomorphisms lift to elementary embeddings, and there are ℵ₁ countable types but no nonempty perfect family of pairwise nonisomorphic models in the indicated space of natural-number models. This is a statement about **decidable syntax versus the geometry of isomorphism classes**, not a finite graph census or an order-five cutoff. I read the declarations and proof dependency entry, not a local Lean replay.

A direct label-free functor from arbitrary graph isomorphisms to ordinary tournament isomorphisms cannot preserve all symmetries faithfully: any nontrivial involution of a tournament automorphism group would interchange some pair of vertices and reverse the edge between them. An undirected graph may have such an involution, for example a single edge. Thus a faithful symmetry bridge on this scope must at least change the morphisms (allow converse) or the marks (restrict the input arrows). The marked staircase graph dictionary does not give a transfer of the Lean theorem to the tournament category. This is a concrete obstruction to forgetting the labels, parallel to the cusp action comparison.
