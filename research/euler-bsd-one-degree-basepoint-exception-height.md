# A height budget for the primes lost to the one-degree chart

The [one-extra-degree repair](https://github.com/eliottcassidy2000/math/blob/5fcaee825effcccf95bfc5e933ba5f2d9fcaaa96/research/bsd-translation-common-bundle-one-degree-two-charts.md) introduces a rational basepoint B_S=Λ+[d]S. It is distinct from a nonrational marked point over Q but may meet it at finitely many good reduction primes. This note gives a quantitative budget for that loss. It is specific to basepoint collision and does not bound other bad models, normalize a section family, or establish the global BSD comparison.

Fix a short integral Weierstrass model, a nonrational point P defined over a number field F of degree D, and a rational point B. At any prime of good reduction, translating by B commutes with reduction. Thus P and B meet at a place above p exactly when R=P−B reduces to O there. The affine x-coordinate of R then has strictly negative normalized valuation, necessarily an even integer: in the chart at O the local parameter t=−x/y has positive valuation and x=t^(−2) times a unit. In particular v(x(R))≤−2 for every such place, with v a uniformizer valuation. Conversely an x-coordinate with negative valuation reduces to O on the good integral model.

Put H=D h(x(R)), using the absolute logarithmic Weil height. The finite-place denominator part of the height bounds Σ_(v finite) f_v max(0,−v(x(R))) log p by H. Therefore over good rational collision primes,
```
Σ log p ≤ H/2.
```
More precisely each named place of residue degree f costs at least f log p in the same half-budget. This simultaneously accounts for conjugate marks if all embeddings are considered: any collision of an embedded P above a rational prime corresponds to a place of its original field with the same residue degree. For a finite list of points or translated charts, sum their budgets to bound the union. Equivalently the logarithm of the radical of the collision-prime product is at most half the total denominator-height budget.

## Reciprocal-prime loss

With M=Σ log p bounded over all collision primes, for any T≥2 a deterministic split gives
```
Σ_collision (log p)/p ≤ Σ_(p≤T) (log p)/p + M/T.
```
Take T=max(2,M). The classical [Mertens estimate](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/) makes the total at most log(max(2,M))+O(1). More useful for a tail starting at T is the exact M/T bound. Thus a *fixed* rational chart can simply move the prime set beyond its weighted collision budget without changing the divergent coefficient. If the chart itself varies, this displays the necessary uniformity: one must control the marked difference height before interchanging that limit with the prime set. A prime admitted by the determinant cutoff but lost by such a collision is not refunded by merely recognizing the characteristic-zero basepoint.

For the degree-(d+1) bundle with sum Λ, substitute B=Λ+[d]S for the original mark, or replace R by P−Λ−[d+1]S for the transported mark P−S. In both cases the relevant height is a **difference** height, not a sum over separately pooled heights. Choosing Λ after a list of chart shifts can matter even when their marginal heights are identical. These are exact local arithmetic constraints on the single-chart model, not a proof that the arithmetically augmented section family satisfies the manuscript's slope inequality.
