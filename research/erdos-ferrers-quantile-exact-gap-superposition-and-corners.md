# Exact Ferrers gap superposition, including all moving jumps

The [one-cut approximation](gauss-ferrers-quantile-uniform-second-correction.md) and [weak expansion](erdos-ferrers-quantile-jump-layer-averaged-measure.md) use different ways of controlling dense small jumps. A layer-cake reversal gives an **exact pointwise sum** of elementary terms, one per removed Cantor gap. No disjointness assumption is needed, and the sum also determines exactly where the scaled cost is nondifferentiable.

Put A(v)=1+2·3^(-n)v and δ=(3/8)^n. Use the wrap-safe quantile q(u)=Q(u/3) on [0,3], so q(v)=Q(v)/8 in the base phase v∈(1/3,1). The scaled residual after the triangular and J terms is

    S(v)=4 A(v) ∫_0^∞ [q(v+3δ A(v)z)−z/2]_+ dz.

On the strip relevant to this formula the argument stays in [0,3] (one can extend q by the final constant outside it; active z is at most 2 sup q). For each jump c of q write q_−=q(c−), q_+=q(c+), and

    b_c(v) = (c−v)_+ / [3δ A(v)].

Then the exact sum is

    S(v)= A(v) Σ_c { (2q_+−b_c(v))_+² − (2q_−−b_c(v))_+² }.

For the frozen-slope excess M(v)=S(v)−4 A(v) q(v)^2, retain only terms with c>v. Thus the correction has a sum over a single right-hand window whose length is proportional to δ, while the freeze accounts exactly for *all* c≤v. This includes the wrap c=1 when v approaches it from below.

## Proof

For a height y let c(y)=inf{u:q(u)>y}, using either endpoint at ties, which have no effect on the height integral. Layer cake and Fubini give

    S(v)=4A(v) ∫_0^(sup q) [2y−(c(y)−v)_+/(3δ A(v))]_+ dy.

Indeed for fixed y the possible z must be no larger than 2y and must carry the phase to the right of c(y). The Cantor value set has zero length, so almost every y lies in a gap (q_−,q_+) with c(y)=c fixed. Integrating the clipped line in y gives the exact formula. Completed gaps sum their differences of squares to 4 q(v)^2, since the uncovered range is null.

## Exact corners

For fixed n the scaled S is Lipschitz. It is differentiable at every phase where q is continuous, and at each quantile jump c in the phase domain its derivative has the exact downward jump

    S'(c+)−S'(c−) = −4 (q_+−q_−)/(3δ).

In the base phase the equivalent expression is −(Q(c+)−Q(c−))/(6δ). To see this, differentiate the single gap term away from v=c. Its other clipping points are differentiable because a squared positive part is C¹. At c the derivatives of A cancel in the difference, and b_c'(c−)=−1/(3δA(c)) while b_c'(c+)=0. The absolute derivative of each term is bounded locally by C(1+δ^(−1))(q_+−q_−); this follows from the Lipschitz dependence of both positive-part primitives and their first derivatives on the gap height. All gap widths sum to sup q. Consequently the series of derivatives converges uniformly off the jump locations and dominated one-sided limits justify the exact formula even with other jumps accumulating there. At a phase which is not a jump, every summand is differentiable there and the summable Lipschitz bound allows termwise differentiation.

If one uses only gaps from the first m ternary levels in the correction, the omitted contribution is nonnegative and is O((1+δ·3^m)·8^(−m)) uniformly at small δ. The active window intersects O(1+δ·3^m) length-3^(1−m) phase cylinders, and the sum of all omitted gap widths inside each is O(8^(−m)); each gap term is bounded by a constant times its width. This bound is a fallback pointwise certificate rather than a replacement for the sharper second-correction truncation. The exact corners concern the synthetic cost only.

## The entire curvature measure

There is no singular-continuous curvature. Writing b=(c−v)/(3δA(v)) on v<c, the gap c contributes precisely

    [2 A(c)²/(9δ² A(v)^3)] · 1_{v<c, 2q_−<b<2q_+} dv
     − [4(q_+−q_−)/(3δ)] δ_c

to the second distributional derivative of S; δ_c is a unit point mass. In particular all the continuous curvature is nonnegative and every negative corner is at a named jump. Endpoint inclusion in the density is immaterial.

For v<c each squared positive part in the gap term has the form [l(v)]_+²/A(v), where l=2q_± A(v)−(c−v)/(3δ) is affine. Inside its active range its second derivative is 2(l' A−l A')²/A³; the affine determinant equals A(c)/(3δ), independent of the chosen endpoint q_±. Thus the two active ranges cancel wherever they overlap, leaving exactly the stated strip. For v>c the whole term is affine and has zero curvature. The jumps of its first derivative supply precisely the negative atoms already computed. Finally each strip has length O(δ(q_+−q_−)) on the phase domain, because db/dv=−A(c)/(3δ A(v)^2). Its positive mass is O((q_+−q_−)/δ), and so is the atom's absolute mass. Summation is therefore valid in locally finite total variation, including where infinitely many strips accumulate. This gives pointwise data complementary to the weak powers D^j(Q^(j+2)).
