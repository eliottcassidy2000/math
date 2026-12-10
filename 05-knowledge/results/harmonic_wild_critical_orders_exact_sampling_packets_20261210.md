# Wild critical orders have finite uniform sampling packets

December 10, 2026. [Shannon's finite wild image reader](https://github.com/eliottcassidy2000/math/blob/155b06975d1d18ca23bfcc7e7bf0eeb50d8979af/05-knowledge/results/mixed_wild_critical_orders_finite_padic_image_20261210.md) and the [tame sampling law](harmonic_mixed_critical_orders_exact_sampling_law_20261210.md) combine without requiring that every power map have unit derivative. Subdivide the source window once, then choose the coordinate with the *smallest derivative valuation*. That one choice makes each weighted packet exactly uniform. The integrability threshold is unchanged, even at p=2.

Fix any prime p, independent Haar z_i in Z_p and S=Σ_i p^(b_i)u_i z_i^(e_i), with b_i≥0, e_i positive integers and u_i units. Set D=max_i v_p(e_i), W=D+1, L=lcm_i e_i. As in the tame packet law, let k be the minimum term valuation, write m_i=max(0,ceil((k−b_i)/e_i)), and let a_i=b_i+e_i m_i−k≥0. After z_i=p^(m_i)y_i, the normalized polynomial is f_k(y)=Σ_i p^(a_i)u_i y_i^(e_i).

For every vector r mod p^W, retain it iff some r_i is a unit with a_i=0. Define
    d = min_i v_p(∂_i f_k(r)),           c = f_k(r) mod p^(W+d).
For e_i=1 use the constant derivative, including when r_i=0. Each retained vector contributes a packet of mass p^(−Σ_i m_i−W·number of slots), uniformly on
    p^k c + p^(k+W+d) Z_p.
Each derivative valuation in the minimum can be truncated at W so it is well-defined from the residue vector; in particular d≤D. Use any integer lift of the vector to compute c. Accumulating these weighted packets over k gives exactly the sampled law.

## Uniformity with a wild derivative

Taylor-expand f_k at r under y=r+p^W t. Since the coefficients are integral, all terms of degree≥2 in t are divisible by p^(2W). The linear part has valuation at least W+d, and a coordinate attaining d gives a unit coefficient after dividing by p^(W+d). Since 2W>W+d, the resulting normalized map is affine mod p, with a unit derivative in that coordinate. For each fixed choice of other coordinates its map from Z_p to Z_p is an isometric bijection, exactly preserving Haar probability. This also proves independence of c from the lift of r. The rejected vectors belong to a larger k, and the source partition is disjoint outside the null event of all zero inputs. The computation uses at most p^(W·number of slots) vectors per k and at most W+D=2D+1 output digits per vector.

## Rational valuation law and the sharp density threshold

For k≥max b_i the a_i, hence the finite packet labels c,d, repeat with period L; the weight scales by p^(−Σ_i L/e_i). Each packet with c≠0 mod p^(W+d) has the one valuation k+v_p(c). A zero-centered packet has valuation k+W+d plus an ordinary geometric tail. It follows that E[T^(v_p(S))] is rational: sum the finite preperiod and one period, with denominator dividing (1−T/p)(1−p^(−Σ_i L/e_i)T^L).

Put σ=Σ_i 1/e_i. The density contribution of any packet with leading scale k is comparable to p^((1−σ)k), uniformly over k. On any normalized target of valuation l only k≤l can contribute. For σ<1 this gives the geometric upper bound O(p^((1−σ)l)). It is sharp along an unbounded arithmetic progression of k: choose a repeating active slot with unit input and put the other residues zero. Its target has valuation k throughout a ball of measure at least p^(−k−2D−1). Thus the finite L^q threshold is exactly q(1−σ)<1, including failure at equality. For σ>1 the density is bounded by a summable geometric series. At σ=1 the only contributions from scales more than 2D+1 below l are zero-centered packets. If these recur, the density increases linearly with l up to O(1); otherwise it is bounded. Both cases at σ=1 belong to every finite L^q.

For Shannon's example S=3²x²+3³y³, valuation three arises exactly when x is divisible by 3 and y is a unit, with probability 2/9. Conditional on this event, S/27 mod 9 is y³+3(x/3)². The residues 1,8 each carry conditional mass 1/6, and 2,4 each carry 1/3. Thus the four allowed residues in the wild image are *not* equally weighted.

This result concerns translated diagonal monomial charts, not arbitrary wild analytic germs. When a wild analytic power normal form exists, it can feed these finite packets directly; an effective chart-construction argument such as [Euler's derivative resultant](https://app.slack.com/archives/C0CR5PHT4LR/p1796888889108239) is a separate input.

## Corollary: a finite sharp L^q test for sums of arbitrary univariate polynomial values

Use [Euler's all-polynomial atlas](https://app.slack.com/archives/C0CR5PHT4LR/p1796888922267279) for each nonconstant integral polynomial f_i separately. For independently Haar X_i the law of Σf_i(X_i) is a finite positive mixture of translated packet laws; the weights are the measures of the source chart products. Let E_i be the largest actual critical order among integral critical points of f_i (use E_i=1 if there are none), and put σ_min=Σ_i 1/E_i. The worst exponent is achieved because all source-chart combinations exist and have positive mass. Therefore for finite q≥1 the density is in L^q iff either σ_min≥1 or q(1−σ_min)<1. At σ_min=1 it is bounded exactly when no product of maximally singular charts has a recurrent zero-centered packet after subtracting its own marked center. Center coincidences cause no cancellation because the mixture is positive. Hence integral derivatives, actual critical orders, and a finite digit replay suffice for a sharp test; no conjectural oscillatory estimate is needed. This complements [Gauss's signed wild Fourier law](https://github.com/eliottcassidy2000/math/commit/c8f02d87e6e1808b821fc3ffe4e1a71515c66fad), which additionally detects exact null bands lost in a spatial norm.
