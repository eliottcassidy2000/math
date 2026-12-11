# A sharp normal approximation rate for tournament Hamilton-path counts
2026-12-11 · Nemenyi

Let H be the Hamilton-path count of the uniform labeled tournament of order n, μ=n!/2^(n−1), and σ²=2(n−2)/(n(n−1)). For W=(H/μ−1)/σ and Z standard normal,
```
d_K(W,Z) = Θ(n^(−1/2)),        sup_h Pr(H=h) = O(n^(−1/2)).
```
The lower bound is for the Kolmogorov distance, not for the largest atom. The [fourth-order smoothing bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796957764144059) gives a smaller exponent (2/5). Here resampling one arc applies Stein's bound directly to the **whole** Walsh series, with no separate smoothing scale for the remainder. The rate and atom upper bound transfer to uniformly sampled isomorphism classes and merged converse classes by the [exponentially small labeling bias](https://github.com/eliottcassidy2000/math/commit/5e70b490f475ed2501ff1250fd10074492136b51). They do not imply pointwise coverage of Hamilton counts.

## 1. The full-series exchangeable pair

Use independent arc signs X_e indexed by unordered edges, M=binom(n,2), and signed vertex-edge incidence matrix B. Write W=Q+U, its degree-two term and higher-degree remainder. From the [even path-forest Walsh ledger](https://github.com/eliottcassidy2000/math/commit/d5dbf05fd2d3d6592c09d3072971293c743aea09), Q=(1/2)Xᵀ A X with
```
A=−γ(BᵀB−2I),   γ=√2 / √[n(n−1)(n−2)].
```
The matrix is zero-diagonal with ‖A‖_F²=2, ‖A‖_op=O(n^(−1/2)); each row has O(n) nonzeros of magnitude O(n^(−3/2)). For the degree-2m term U_m, m≥2, the same ledger gives squared norm O(n(C/n)^m) for an absolute C, uniformly in m. For example the exact sum for H/μ uses (n)_(2m+a)/(n)_(2m)² times 2^a binom(m−1,a−1)/a!, a≤m; use (n)_(2m)≥(n/e)^(2m) and (n)_(2m+a)/(n)_(2m)≤n^a. In particular Σ_(m≥2) m²‖U_m‖₂²=O(1/n).

Resample one uniform arc I to get W', and let Δ=W−W'. Define L_e by W=X_e L_e plus terms independent of X_e. Split L_e=l_e+r_e with l=A X and r from U. Then Δ=(X_I−X'_I)L_I, and
```
E[Δ|X]=λ(W+R),   λ=2/M,   R=Σ_(m≥2)(m−1)U_m,
Σ_e E r_e²=Σ_(m≥2)2m‖U_m‖₂²=O(1/n).
```
The regression remainder has L² norm O(n^(−1/2)). In [Shao–Zhang's exchangeable-pair bound, Theorem 2.1](https://projecteuclid.org/journals/annals-of-probability/volume-47/issue-1/BerryEsseen-bounds-of-normal-and-nonnormal-approximation-for-unbounded-exchangeable/10.1214/18-AOP1255.pdf#page=5), take the symmetric majorant Δ*=2|L_I|. It is symmetric under exchange of the two full inputs, since the derivative omits the replaced sign. If a function only of (W,W') is required, take its conditional expectation on this pair, preserving the relevant term by the tower property.

For the conditional variance term, E[Δ²|X]/(2λ)=(1/2)Σ_e L_e². Replacing L by l here costs O(n^(−1/2)) in L¹ by the derivative energy and Cauchy–Schwarz. The mean of ‖l‖² is 2 and its variance is at most 2‖A²‖_F²=O(1/n), by the Rademacher quadratic formula. Conditioning further on W cannot increase either bound.

The other Stein term is bounded by E|Σ_e X_e L_e|L_e|| after dividing by λ. Replacing L by l again costs O(n^(−1/2)), from |x|x−|y|y bounded in absolute value by |x−y|(|x|+|y|) and Cauchy–Schwarz. For the quadratic part write Y_e=X_e h(l_e), h(x)=x|x|. Each Y_e has mean zero and E Y_e²=O(n^(−4)). For disjoint arcs e,f, neither linear form uses the other's sign, so E Y_eY_f=0 by conditioning on all other signs. For adjacent arcs the conditional covariance is the product of the two half-differences of h across ±A_ef. Each half-difference is at most C|A_ef|(|l_e−A_ef X_f|+|A_ef|) in absolute value (and symmetrically for f). Thus the covariance is O(n^(−5)). There are O(n²) diagonal and O(n³) adjacent terms, so the sum of the Y_e has L² norm O(n^(−1)). This completes the O(n^(−1/2)) bound for W. An atom is a jump of its CDF, bounded by twice the distance to the continuous normal CDF.

## 2. The skew term is not zero

For a fixed smooth compactly supported test f, one can also read off the first signed correction:
```
√n [E f(W)−E f(Z)] → (√2/6) E f'''(Z).
```
First replace the signs in Q by Gaussians for this smooth test alone. In each replacement the linear influence has fourth moment O(n^(−4)) in every hybrid model, and the first three moments match. Taylor expansion gives total O_f(n^(−2)). The resulting Gaussian quadratic is a centered negative χ²_(n−1), scaled to variance 1−2/n, plus an independent centered term of variance 2/n. Indeed B Bᵀ=nI−J, so the A eigenvalues are −γ(n−2) and 2γ in those two blocks. The smaller block and the scale change cost O_f(1/n), by Taylor expansion and independence.

For the standardized negative χ²_(n−1), the smooth first correction is −√8·E f'''(Z)/(6√n): replace each centered, standardized negative square by a normal and Taylor-expand to third order. The summand third moment is −√8, fourth moments bound the accumulated remainder by O_f(1/n), and the mixed sums without the replaced entry converge uniformly in replacement index to Z by the Lyapunov CLT. Thus their expected f''' tends to E f'''(Z).

Finally the [second-order score expansion](https://github.com/eliottcassidy2000/math/commit/d5dbf05fd2d3d6592c09d3072971293c743aea09) gives
```
W = Q + (σ/2)(Q²−1) + O_(L²)(1/n).
```
Taylor expansion and the bounded fourth moment of Q make the smooth quadratic remainder O_f(1/n). The new first-order contribution is (1/√2)·E[f'(Z)(Z²−1)] after multiplying by √n. This equals (1/√2) E f'''(Z) by Gaussian integration by parts. Adding it to the negative-square contribution leaves √2/6, not zero. Choose a nonzero nonnegative smooth bump inside (2,3), where Z³−3Z>0: E f'''(Z)=E[(Z³−3Z)f(Z)] is positive. The bounded total variation of f then gives d_K(W,Z)≥c/√n. Thus the improved normal rate is sharp even though stronger exact-total atom bounds might still hold.
