# The complete masked-matrix reliability curve recovers the block law

**Status: PROVED within the marked two-error rate model.** Use unit equilateral placement, half-perimeter Δ=3/2, common inner width j, and locally disjoint paired output blocks of positive sizes (u_i,v_i). Put m=jΣu_iv_i, p_i=j u_i v_i/m. For the [reliability curve](https://github.com/eliottcassidy2000/math/blob/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2/research/marked_block_matrix_two_error_reliability_curve_20261213.md) R(η), the full function η≥0 and the norm scale m determine the **unordered multiset of p_i**, and hence of the block areas. They do not determine the ordered registration or the shape of a block from its area. This uses the scoped preprint-based two-error rate, not a new network upper bound.

## Rényi envelope and exact inverse

Write C=log₂ m and c=Δ−1. Then the local weights in the rate formula are C+log₂ p_i. Introducing a multiplier λ≥0 for the constraint D₂(f||p)≤2η gives, by optimizing the strictly concave entropy term on the simplex,
```
R(η) = inf_(λ≥0) [2λη+F(λ)],
F(λ) = C+(Δ+λ) log₂ Σ_i p_i^q = C+c H_q(p),
q = (1+λ)/(Δ+λ).
```
For the endpoint η=0 allow the limit λ→∞. The orders covered are exactly 2/3≤q≤1 (q=1 by continuity). For finite λ the optimizing law is p_i^q/Σp_i^q. Choose η equal to half its divergence to p. It is feasible and attains the Lagrange bound, so for each finite λ
```
F(λ) = sup_(η≥0) [R(η)−2λη].
```
This also covers λ=0 (at saturation) and uniform p (choose η=0). The full curve and known C therefore give all power sums Σp_i^q on a nondegenerate interval. Two finite exponential sums coinciding on an interval coincide everywhere. As q→+∞, the largest probability and its multiplicity can be extracted, removed, and the argument repeated. Thus the multiset is unique. This is an exact inverse, not a numerically stable reconstruction from a few noisy samples.

Even the norm-scale ambiguity is explicit: if scales m₁,m₂ are allowed to differ, equal curves are equivalent to
```
Σ p_(1,i)^q = K^(1−q) Σ p_(2,i)^q,    K=(m₂/m₁)^(1/c).
```
In that case each distinct value on side two is divided by K on side one and its multiplicity multiplied by K, necessarily an integer. Conversely these changes and the corresponding scale change give equal curves. For instance four equal area-one blocks with inner width one and a single area-four block with inner width two both give the constant curve 3, with squared norms 4 and 8 respectively. Thus the norm mark in the inverse is necessary.

## No precision crossing for the moment-matched width product order

For symmetric paired widths, p_i=x_i²/S with common S=Σx_i². Suppose two lists each have k≥3 positive widths, agree in the first k−1 width power sums, but have different products. Then **the smaller product gives the strictly higher reliability curve at every η≥0**. In particular the order between (1,4,4) and (2,2,5) never reverses.

To see this, use the [constant-term root interpolation](https://github.com/eliottcassidy2000/math/commit/2c87e2b38434ec9c0b7ebf31a90f0a5046028cee): between the two feasible products, all roots are positive and simple in the interior and other elementary coefficients are fixed. For every 1<β<2 the derivative of Σx_i^β with respect to the product is (−1)^(k+1) times the divided difference of f' for f(x)=x^β. Its sign is negative since f^(k) has sign (−1)^(k−2). Hence all orders q in [2/3,1) give strictly greater H_q to the smaller product; the same strict Shannon order at q=1 is the cited derivative calculation. Because the closed order interval is compact, the entropy difference there has a positive minimum. Multiplying that minimum by c lower-bounds the gap between the two envelopes for every η. The wider Rényi crossings of the finite-difference examples occur outside the interior of this interval and do not create reliability crossings here.

The inverse distinguishes block areas that identical cut ranks can miss. It neither identifies independently unmarked tournament products nor recovers an analytic descent certificate.

A [concurrent three-block proof](https://github.com/eliottcassidy2000/math/commit/48f40c4117ce82fcc3dc4c5be3d77b7944861232) gives the same no-crossing statement for k=3. The inverse above is independent of the moment hypothesis.

## Polynomial dominance also orders the whole curve

Let the width lists have equal cardinality, sums and square sums, and let Q_i(t)=∏_(x in list i)(t+x). The [Shannon comparison by Q dominance](https://github.com/eliottcassidy2000/math/commit/6c812dae480ebdc1a4e36e88fb9a17d3e583ba57) extends to the complete reliability curve. If Q₁(t)≥Q₂(t) for t>0, with the polynomials different, then R₁(η)<R₂(η) for every η≥0. In particular the five-block example (2,2,9,9,14) vs (1,4,6,12,13) in that comparison has no precision crossing either.

For 1<β<2, put I_β=∫₀^∞ t^(β−1)[log(1+1/t)−1/t] dt. It is finite and strictly negative: at zero the integrand is bounded by an integrable multiple of t^(β−2), and at infinity it is O(t^(β−3)). Scaling t by x gives I_β x^β for a single width x. Subtracting the two lists cancels the linear terms by equal sums, and the factors of t in the logarithms by equal cardinality:
```
I_β (Σ x_(1,i)^β − Σ x_(2,i)^β)
  = ∫₀^∞ t^(β−1) log(Q₁(t)/Q₂(t)) dt > 0.
```
Thus the power sum is strictly smaller for list one on the entire dual interval. Strictness at Shannon order is the cited integral comparison, using also equal square sums. Compactness and the same envelope argument give the uniform strict gap.
