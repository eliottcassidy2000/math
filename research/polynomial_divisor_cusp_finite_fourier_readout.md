# Finite Fourier reads of the clipped divisor cusp phase

In the [clipped first-moment model](https://github.com/eliottcassidy2000/math/blob/f3fe2cbfa168b07aad4b34551466573fff61fd92/research/polynomial_divisor_clipped_budget_log_two_phase_20261214.md), write b=log 2, F(x)=bP(bx) on the unit circle, μ=Σ_m w_m δ_(−log(m)/b), with odd positive m and addresses read mod 1. The jump equation is LF=−μ, where L=b^(−2)∂²+(2τ−1)b^(−1)∂−τ(1−τ). Its Fourier multiplier ℓ(n)=(2πin/b+τ)(2πin/b−(1−τ)) has modulus comparable to 1+n².

**Results.** The best degree-N trigonometric uniform approximation to F has error Θ(1/N). The phase is in periodic Sobolev H^s exactly for s<3/2, and the weighted spectral mean reads the collision probability Σw_m² of the address law. Finally, Fourier data through frequency N recover every **named** cusp weight with m≤T with error O(Nε+T^4/N²+Σ_(m>T)w_m), given uniform function error at most ε. These are properties of the clipped phase, not rates for actual divisor counts.

## Spectral mean and Sobolev threshold

Since F̂(n)=−μ̂(n)/ℓ(n), multiplication by n^4 in squared Fourier magnitude asymptotically gives (b/(2π))^4 |μ̂(n)|². Expand |μ̂(n)|² as a sum over ordered atom pairs and take the Cesàro average over n=1,…,N. A geometric sum tends to zero for every distinct pair, and bounded convergence for the product probability measure leaves just the same-address terms. Thus the exact weighted spectral mean is (b/(2π))^4 Σw_m²>0. The coefficient bound |F̂(n)|≪n^(−2) gives the upper regularity. At s=3/2 every sufficiently high dyadic frequency shell contributes at least a fixed positive constant to Σn³|F̂(n)|², by the positive Cesàro mean; hence the endpoint and all higher orders fail.

## Best uniform approximation from one atom

Use Fejér's kernel K_N with coefficients (1−|n|/N)_+, integral 1, and peak N. The Fourier coefficient upper bound already gives uniform approximation error O(1/N). For the lower bound, set B_N=(2K_(4N)−3K_(2N)+K_N)/N. The constant and every mode |n|≤N cancel; the peak is 3, the sup norm is bounded, and B_N tends to zero at every fixed nonzero circle distance. At a fixed cusp x_m, bounded convergence gives (B_N*μ)(x_m)→3w_m. For every degree-N trigonometric polynomial Q, B_N*LQ=0. The trigonometric Bernstein inequality in L1 and ||B_N||_1≤6/N give ||LB_N||_1=O(N). Convolving F−Q with LB_N therefore forces ||F−Q||∞≳w_m/N for large N. The atom need not have any cusp-free neighborhood.

## Stable finite read at known addresses

Given noisy F̃ with ||F̃−F||∞≤ε, take w̃_m=−[(LK_N/N)*F̃](x_m). This uses only modes through N−1. Bernstein's inequality and ||K_N/N||_1=1/N give a noise cost O(Nε). At the exact signal this reads Σ_j w_j K_N(x_m−x_j)/N; the own atom contributes exactly w_m. By the [rational spacing lemma](https://github.com/eliottcassidy2000/math/blob/8217dced209d4fb9d24fd2383f8a4e30165e671c/research/ramanujan_polynomial_divisor_phase_exact_cusp_remainders_20261214.md), distinct addresses with j,m≤T are separated on the circle by ≫T^(−2). The sine formula gives K_N(d)/N≤min(1,O(1/(N²d²))), so these other low addresses cost O(T^4/N²). Higher addresses cost at most their total mass. This is simultaneous recovery at known addresses, not exact recovery of arbitrary unknown spike locations.

## Structural draws

- [Octave averaging](https://github.com/eliottcassidy2000/abstract-structures/blob/a3ba295f62985dcb47f8f73fd544f707c89fc0e5/abstract-concepts/polynomial-divisor-budget-octave-average.md) keeps just mode zero and deliberately loses address information.
- [Frobenius cusp-size read](https://github.com/eliottcassidy2000/math/blob/cd74f255b15b55ce3d63b98ce805677b9709779c/research/polynomial_divisor_cusp_sizes_recover_frobenius_root_counts_20261214.md) interprets individual weights; this note prices those reads at finite bandwidth.
- [Farey/Ostrowski ladder](https://github.com/eliottcassidy2000/math/blob/6f7189d61f45a0ffbe0c64a30985dabff84237ea/07-reflections/the-M-spectrum-is-a-farey-tree-and-the-crux-is-the-top-ostrowski-rung-macmini-S65cont54.md) supplies the contrasting idea of exact rational addresses surviving a smooth approximation.
