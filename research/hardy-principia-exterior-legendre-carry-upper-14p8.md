# Exterior Legendre evaluation lowers the unrestricted cubic upper constant to 14.8

For the unrestricted marked integer carry model, **limsup L_min(r)/r³ ≤ 74/5**. More precisely the same argument works for every C>τ/z₀, where τ=log(17)/log(81/64) and z₀ is the unique positive solution of Σ_(m≥0)z₀^m/(m!)²=2. This is an upper bound, not an identified leading constant or a pinned-phase result.

The moving-average lift, the O(1/r) relative Markov estimate and the exact quotient rounding are laid out in [the companion 21 proof](hardy-principia-smoothed-carry-cubic-upper-21.md). Neményi independently obtained the same smoothing and a sharper Chebyshev benchmark [in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797903393636909). The improvement here replaces the **product** of an interior Legendre bound and an exterior Chebyshev bound with the **exterior Legendre kernel itself**.

Use b=17^r, the same integer ramp through zero at s, and I={s+1,…,s+1+M}, M=ceil(Cr³). Write q for the adjoint average of p over a fixed K slots. The support function with free height Ab is AbΣ_I|q|. On the hull, ||p−q||∞=O(||q||∞/r) as in the companion proof, and ||q||∞=O(Σ_I|q|/r). Applying Chebyshev only to the error polynomial shows the accumulated ramp error from replacing p by q is O(bΣ_I|q|/r). The remote geometric term is O(b||p||∞), also lower order.

For the main term, evaluate q at distance u to the left of the interval by its degree-<r Legendre reproducing kernel. On the integration interval |P_k|≤1, so
```
|q(s+1−u)| ≤ (1/M) ∫|q| · Σ_(k<r) (2k+1)P_k(1+2u/M)
            ≤ (r²/M) ∫|q| · Σ_(m≥0) (r²u/M)^m / ((m!)²(m+1)).
```
The last inequality follows by expanding P_k(1+2x) into coefficients binom(k,m)binom(k+m,m). The weighted sum of those coefficients over k<r telescopes to r²·∏_(i=1)^m(r²−i²)/((m!)²(m+1)) for 0≤m<r; verify by subtracting the same expression at r−1. These coefficients are nonnegative. Dropping the product factors relative to r^(2m) proves the bound.

Here ∫|q| ≤ (1+O(1/r))Σ_I|q|. To see this, the trapezoid error of a unit interval is bounded by a constant times the variation of the derivative on that interval, since the trapezoid is exact on affine functions; this remains true for a derivative with jumps by the integration-by-parts formula. For |q| the total such variation is at most TV(q′)+2(r−1)||q′||∞=O(r||q′||∞)=O(||q||∞) by Markov, counting the sign changes only at zeros. The full grid sum dominates the trapezoid sum.

All ramp heights are at most b. For any t>τ, s+1≤tr eventually. Sum the kernel bound over ramp sites and take the upper Riemann sum after scaling u=r v. The normalized support demand is at most
```
(1/C) ∫_0^t Σ_(m≥0)(v/C)^m/((m!)²(m+1)) dv + o(1)
 = Σ_(m≥1)(t/C)^m/(m!)² + o(1).
```
The series converges uniformly on the compact v interval. Choose C>τ/z₀, then t>τ close enough and A<1 above the displayed limit; choose a fixed K with A(17+128/K)<17. The convex image contains the exact tail moment target, and the same integer rounding has o(b) digit cost. Length is Cr³+O(r) for each such C. For C=74/5, t=301/25 works: t/C=301/370<0.814; summing through m=5 and bounding the remaining series by the first omitted term times 2 gives a value below 199/200. A=399/400 and K=8192 are admissible.

The archive pointers in the companion note (wedge finite differences, opposite-pair quotient, and the CRT marginal spectral mode) are distinct from the actual proof. The methodological change here is accountable to an all-directions endpoint test: integrating an envelope for the correct kernel, not multiplying two separately valid worst-case bounds.
