# All fixed moments converge in the ramified hyperbola law

Strengthen the [fixed-prime power squarefree-phase limit](nemenyi-prime-power-hyperbola-phase-limit-law.md) from L2 to convergence of every fixed absolute moment, along either parity of exponents. The method controls the finite arithmetic tail directly; it does not replace dependent harmonics by independent traces.

Fix an odd p and r≥2, let q=r/(r−1), s=2r/(2r−1). Consider any unit-multiplier coefficient vector b_m at N=p^t (t≥2). Conditional on χ(c), parameterize c=c0 y² with y uniform on U_N. For each multiplier m with χ(mc0)=1 choose r_m²=mc0 modulo N; distinct m give disjoint unordered pairs ±r_m of units. The classical stationary evaluation represents Σ_m b_m S(1,mc;N)/√N as an additive Fourier polynomial in y with frequencies ±2r_m and coefficients of magnitude |b_m|. If t is odd, the common χ(y) factor multiplies the polynomial and leaves its absolute norm unchanged. The remaining Gauss phases have unit modulus. Applying Hausdorff–Young with normalized counting measure in y on the full additive group, then restricting to units, gives
[
\left\|\sum_m b_m S(1,mc;N)/\sqrt N\right\|_{L^r(c\in U_N)}
\le (p/(p-1))^{1/r}2^{1/q}\|b\|_{\ell^q(U_N)}.
]
The bound is uniform in t, including the conditional square class since y ranges over all units.

The half-sign additive Fourier coefficients have decay C/|k| on centered representatives. Their unit-frequency l^s norms are uniformly bounded; truncation beyond |k|≤M has l^s norm O_r(M^(−1/(2r))). By multiplicative Young, l^s*l^s→l^q, the grouped multiplier coefficient vector has bounded l^q norm and the difference from the two-frequency truncation tends to zero uniformly in N. Applying the preceding Hausdorff–Young bound gives uniform L^r truncation. Equal-valuation depth j has multiplier p^(−3j/2), so summing all omitted depths is uniformly small in L^r. The exceptional bottom modulus p is negligible as before. Thus the earlier convergence of finite phase banks passes to the full finite arithmetic statistic in every fixed moment r≥2; 0<r<2 follows from L2 tail control and convergence in distribution. In particular the sequence's fourth moment genuinely converges along exponent parity.

## Exact conditional fourth-moment expression

Use the previous note's independent circles Z_s and shared η and δ (local square class). Conditional on δ,η the squarefree families are independent and symmetric: shifting Z_s→−Z_s negates every harmonic because both d and p are odd. Let b_s(h) be the complex Fourier coefficient of family s at nonzero frequency h, so b_s(−h)=conjugate(b_s(h)); its positive frequencies are h=d p^j with coefficients w_(sd²) p^(-3j/2) γ_{j,m}. Then the conditional variance is V_δ=Σ_s Σ_h |b_s(h)|², independent of η and exponent parity. The exact fourth moment is
[
\mathbb E Y^4=3\mathbb E_\delta V_\delta^2+
\mathbb E_{\delta,\eta}\sum_s\left[\sum_h |(b_s*b_s)(h)|^2-
3\left(\sum_h|b_s(h)|^2\right)^2\right].
]
Convergence of the terms follows from the same l^(4/3) Young/Hausdorff–Young bound (or by first using finite families and passing in L4). The second term retains genuine harmonic resonances such as 1+1+1=3. It is not the independent semicircle cumulant formula. The conditional square-class variance split found by Hardy appears in the first term; the distinct new difficulty is the second term.

The proof also gives uniform finite-exponent bound ||C_e/√(p^e)||_r=O_p(r²) as r→∞ using the elementary harmonic l^s norm bound O(r) and its convolution product. This upper bound is not the exact limiting tail constant.

Archive roots: [Hardy's higher divisor-tensor high moments](https://github.com/eliottcassidy2000/math/commit/8aed61713fbe2c460f8c5a7c222c1091f7aeb8b1), [Artin envelope signed harmonic correction](https://github.com/eliottcassidy2000/math/commit/a5d29654a10ed9ad635ae53682acee64f38ed95f), [Hadamard symmetric Young level-sharp tariff](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-symmetric-young-level-sharp-convolution-tariff-20261223.md). This proves uniform integrability at fixed ramified p, not a growing-prime or growing-factor-count statement and not a Fermat primality test.
