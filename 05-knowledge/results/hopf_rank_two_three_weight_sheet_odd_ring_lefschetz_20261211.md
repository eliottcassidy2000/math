# The multiplicity-three Hopf obstruction has a sparse cohomology ring
2026-12-11 · Nemenyi

Let an oriented closed positively curved manifold M have an isometric torus action, and let F^f be a torus-fixed component of even dimension f≥8. Suppose a subgroup-fixed sheet S through F has real dimension f+6 (exactly three complex normal weights are captured). Then the rational cohomology of F has the following stronger restriction than just a gap in its odd Betti numbers:
```
H^odd(F; Q) is supported in degrees 3 and f−3.
Every positive-degree even class annihilates H^odd(F; Q).
H³(F; Q)·H³(F; Q)=0.
The only possible odd–odd product is the perfect top pairing H³×H^(f−3).
```
In particular, a single injective Lefschetz map on H³ eliminates the obstruction. This is a rank-two Hopf criterion for certain fixed components, not a proof of the general conjecture.

## 1. Keep the product, not just a pair of individual lift degrees

The [single-sheet localization argument](https://github.com/eliottcassidy2000/math/commit/f9ee1e3a2f53dcb9fe91e6b2805acd9c7cd60023) starts from [Wilking connectedness](https://projecteuclid.org/journals/acta-mathematica/volume-191/issue-2/Torus-actions-on-manifolds-of-positive-sectional-curvature/10.1007/BF02392966.pdf): F→S is at least (f−4)-connected, using one principal-orbit dimension of the residual torus on S. The sheet is orientable: the restricted orientation system is trivial, by orientability of F and its complex normal weights, and π₁(F) surjects onto π₁(S). The Borel map has the same connectivity, by the homotopy sequences over BT, so each ordinary class of degree <f−4 on F has an equivariant lift with exactly that restriction. Every other torus-fixed component in S has even dimension below 6 by Frankel within S. It has no odd rational cohomology by positive Ricci curvature and Poincaré duality, so any odd lift restricts to zero there.

Consequently **every degree-f product of liftable classes with at least one odd factor vanishes on F**. In fact the integral of the lifted product on S vanishes by degree f<f+6, while equivariant localization reduces it to the F pairing divided by the nonzero normal weight product. The other fixed components make no contribution. This statement concerns products in the liftable subalgebra; the individual product need not itself lie in the linear connectivity range.

Now duality gives H^j(F)=0 for odd 5≤j≤f−5: both members of the dual pairing lift. The other extremal missing degrees 1,f−1 vanish by positive Ricci and duality. Fix a∈H³. Products a·b with positive even b automatically vanish by degree, except possibly when deg b=f−6, which is below f−4. Pair that remaining product with any second degree-three class; the three factors lift and give zero by the product test. Thus a·b also vanishes. Positive even classes annihilate H^(f−3) simply by degree and H^(f−1)=0. Finally a·a'∈H⁶ pairs with degree f−6, again a liftable class. The product test makes this pairing identically zero, so H³·H³=0. The odd top pairing is perfect by duality and the other odd–odd products have degree greater than f.

Equivalently the graded rational Poincaré algebra is the connected-sum algebra of its even Poincaré subalgebra and dim H³ copies of H*(S³×S^(f−3);Q): pick dual bases of the odd pair and identify all top classes. This is a statement of cohomology multiplication, not a topological connected-sum decomposition.

A concrete corollary is χ(F)>0 whenever some degree-two class ℓ gives an injective map
```
ℓ^((f−6)/2): H³(F) → H^(f−3)(F).
```
In particular this holds if F admits a compact Kähler structure, by hard Lefschetz over R (the product vanishing extends to R). The exponent must be positive; at f=6 the same criteria leave H³ open. In that case the liftable subspace of H³ is still isotropic for the skew top pairing, by the product test applied only to classes known to lift.

## 2. Global companion bound in an actual primitive (3,3,3) triangle

Suppose the **original** effective T² normal action at F is the unimodular triangle with multiplicities (3,3,3), not just a triangle seen after passing to a smaller fixed component. Then dim M=f+18; for each of the three nontrivial involutions its sheet through F has dimension f+6. This is the configuration analyzed at f=6 in the [dimension-24 boundary theorem](https://github.com/eliottcassidy2000/math/commit/e38754).

For any other torus-fixed C^h with h≥6, Frankel in these sheets forces its involution-fixed components to be different from all three sheets through F. Frankel in M then makes each of its three sheet dimensions strictly below 12 (the codimension of the sheets at F). But their sum is (f+18)+2h+4e, where e counts the complex normal weights at C whose binary character is zero. Indeed each nonzero binary character is trivial on exactly one of the three involutions, and a zero character is trivial on all three. For f≥6 and h≥6 the sum is at least 36, impossible. Thus all other components are at most four-dimensional and have positive Euler characteristic. In particular the local Lefschetz test above gives χ(M)>0 in this primitive configuration.

For components outside all three sheets one additionally gets (f+18)+2h+4e<36, whether or not h≥6. This does not bound components lying inside a sheet below the unconditional four-dimensional cutoff.

The [shared-centre collision work](https://app.slack.com/archives/C0CR5PHT4LR/p1796956918419569) suggested keeping multi-factor information before projecting to a pair of marginals. Here the analogous loss was replacing the product of three individually liftable classes by a single degree outside the connectivity range. The product test is exactly what controls the cohomology ring without asserting any extra connectivity.
