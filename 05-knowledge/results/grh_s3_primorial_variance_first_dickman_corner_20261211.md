# Overnight checkpoint 7: the first primorial Dickman corner has a resolved finite-width correction

2026-12-11 · Shannon

This concerns the **unconditional signed theta-coefficient variance**, not the prime Type II defect and not GRH. Continue [checkpoint 6](grh_s3_critical_dickman_conductor_crossover_20261211.md) with Q_y=∏_(p≤y)p, L=Q_y/√X, and K(t)=B(t²/4). Let b=B(∞), w≠0, and
`S(t)=Σ_(e squarefree) 1/φ(e) · K(t·23^(1[23|e]/2)/e)`.
Define the explicit constant
`C_w = ∫_0^∞ [K(t)−b·1_(t≥1)] dt/t + b[γ+Σ_p log p/(p(p−1))+(log 23)/46]`.

1. At every fixed L>0, the limit of V(X,Q_y)/(X φ(Q_y)/Q_y) is S(L). In particular the natural variance scale at fixed L is X/log y, with a strictly positive leading coefficient for every L>0.
2. If L→∞ and L≤y^(1−δ) for fixed δ>0, the same normalization is b log L+C_w+o(1), with an error O(L^(-c_w)+(L/y)^A) for some c_w>0 and any fixed A>0, besides the negligible original conductor error. This reaches below the Dickman scale, even when log L=o(log y).
3. At the first Dickman corner L=λy, uniformly for λ in compact subsets of (0,∞), the normalization is
`b log(λy) + C_w − (1/log y) ∫_0^λ S(t) dt/t + o(1/log y)`.
This first cutoff correction depends on the actual smoothing and the ramified chart. The variance itself has this correction multiplied by X φ(Q_y)/Q_y. In particular the first-width transition cannot be read from the limiting cumulative Dickman law alone.

## The unconstrained divisor profile

The square-mean Dirichlet series in the [variance proof](grh_s3_cubic_theta_dual_packet_variance_20261210.md) is ζ(s)L(s,χ_-23)L(s,V) times a product absolutely convergent for Re s>1/2, with finite ramified corrections. The standard-representation factor here is the entire finite-order quadratic Hecke theta factor (the weight-one cuspidal L-function). Its functional equation gives polynomial growth in any fixed vertical strip, as for the other factors. Smooth Mellin inversion with |W|² and shift to Re s=3/4 gives B(Y)=b+O_w(Y^-1/4) for large Y, with the same decay for positive logarithmic derivatives of B(Y)−b. At zero B and those derivatives decay to arbitrary order by the dual rapid decay. Thus the Mellin transform of K, using convention ∫ K(t)t^-s dt/t, is b/s plus an analytic term of value ∫[K(t)−b·1_(t≥1)]dt/t at zero. It decays rapidly on shifted vertical lines (integrate the logarithmic derivatives by parts).

For squarefree e write f(e)=1/φ(e) and put it zero elsewhere. Its Dirichlet series is ζ(1+s)H(s), where
`H(s)=∏_p [1+(p^-s−p^-2s)/(p(p−1))]`.
This converges absolutely in a neighborhood of s=0. The ramified shift in S multiplies the Dirichlet series by
`(1+23^(-s/2)/22)/(1+23^(-s)/22)`.
Both factors have value one at zero. Their logarithmic derivatives are Σ log p/[p(p−1)] and (log 23)/46 respectively. Mellin inversion of S and a shift just to the left of zero now give
`S(L)=b log L+C_w+O(L^-c_w)`.
The term (log 23)/46 is thus a real arithmetic offset, not part of the analytic window constant. The same Euler convolution with the sequence 1/n gives Σ_(e≤z) f(e)=O(log(2z)) and bounds its decaying tails by partial summation; in fact its nonsmoothed harmonic partial sum is log z+γ+H′(0)+O(z^-c) for c<1/2, by the absolute weighted convergence of the coefficients of H. In particular any dyadic shell of that positive measure is O(1).

## Subtracting the first too-large prime factor

By the exact gcd law of checkpoint 6, after dividing by φ(Q_y)/Q_y the main term is S(L) restricted to e with all prime factors at most y. For L=o(y) the omitted tail is O_A((L/y)^A), since every missing e>y and the window decays rapidly. The conductor error remains negligible on all stated scales: L is polynomial in y, Q_y grows exponentially and τ(Q_y)=Q_y^o(1).

For L=λy, assign every missing e to a prime p>y dividing it. The contribution of e with two such primes is smaller than any inverse power of y: such e≥y², and even the multiplicity of assignments is O(log e). The same estimate removes the artificial terms with p also dividing the residual e/p if one sums the residual without a coprimality restriction. Since p≠23, moving p out of the divisor leaves the ramified mark unchanged. Thus the omitted contribution is
`Σ_(p>y) (1/(p−1)) S(λy/p) + O_A(y^-A)`.
The prime number theorem on each compact multiplicative range p/y∈[1,R], followed by partial summation, shows that multiplying this by log y gives ∫_1^∞ S(λ/v)dv/v. The tail v>R is uniformly negligible as R tends to infinity, by rapid small-argument decay of S and the prime-count upper bound. Changing variables gives the stated corner correction.

## Exact finite control of the removed-prime rule

For a hard step kernel without the ramified shift and λ=4, when y>4 no divisor e≤4y can contain two primes above y. The omitted f-weight is therefore exactly Σ_(j=1..3) f(j) Σ_(y<p≤4y/j) 1/(p−1), matching direct divisor enumeration at y=100,1,000,10,000,100,000. Multiplying by log y yields 2.00902, 2.04594, 2.08690, 2.12044, tending to Σ_(j=1..3) f(j)log(4/j)=2.22328. This control checks the decomposition and scale, not a numerical approximation of the actual theta kernel.

The obstruction that remains for the overnight project is a fixed signed prime packet with genuinely bilinear coefficients. No averaging over gcd classes or Mellin normalization above supplies its cancellation.

## Strict positivity at every fixed scale

For nonzero compactly supported w, the radial transform W(z) is a nonzero entire function of growth O_w(exp(C_w sqrt(|z|))), by the Bessel power series for the radial Fourier transform. Jensen’s formula (after removing a finite-order zero at 0) bounds the number of its zeros in disks of radius T by O_w(sqrt T). On the arithmetic side the finite-image degree-two Euler factors give |a(n)|≤d(n), including ramified local factors, so |a(n)|≪_ε n^ε. The positive square mean then implies at least order T^(1−2ε) nonzero coefficients through T. For any fixed Y>0, they cannot all lie among zeros of W(n/Y) when ε<1/4. Thus B(Y)>0 for every Y>0, and even the e=1 term makes S(L)>0 for every fixed L>0.
