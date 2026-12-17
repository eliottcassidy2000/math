# All Dedekind GRH on polynomially sparse tournament boards

The [single-pair compiler and mean criterion](https://github.com/eliottcassidy2000/math/blob/7a2ad46496622d57f3c2559e2043d46a3751a3f9/research/heraclitus-dedekind-grh-single-pair-tournament-fixed-linear-threshold.md) use bounded gaps in arithmetic height X. The same read can be thinned to **fourth powers with no change in its first-order smoothing**. In general, for fixed r≥1 and 1≤k≤2(r+1), sample only X=m^k. Assign field K_i by i=1+v₂(m). Use r-fold integrated prime-ideal error and the same one-score-pair compiler on 2⌊2√X⌋+7 vertices. All Dedekind GRH is equivalent to the ordinary, unmarked triangle deficit being at most X for all sufficiently large sampled X. On unclipped boards it is also equivalent to Σ_(3≤m≤M) Δ̃_(m^k)/m^k=O(M). These are equivalences, not proofs that the inequalities pass.

## Forward direction and normalization

Put F_r(x)=(1/r!) Σ_n Λ_K(n)(x−n)_+^r and E_r=F_r/x^r−x/(r+1)!. At r=1 these are the parent note's error and its numerator. Use that note's certified rounding toward zero within 2 for E_r(X)/A_K, and cap the resulting displacement at ⌊2√X⌋ when using the fixed threshold. The score-pair identity gives deficit d².

The [first-integral estimate of Grenié–Molteni](https://arxiv.org/pdf/1312.4465#page=3) under GRH yields |F_1(x)−x²/2|≤A_K x^(3/2), with the coarse field constant in the parent note; on 0≤x<3 the same coarse bound follows directly. The higher error is the (r−1)-fold integral of this error. Bounding u^(3/2) by x^(3/2) gives |E_r(x)|≤A_K√x/(r−1)! for r≥2. This gives both the exact clipped threshold and the unclipped mean bound.

## The positive divided-difference sandwich

For fixed K_i, its m values have constant spacing 2^i. The corresponding X gaps are comparable to H=x^(1−1/k) around real x. For x not itself a sample, form two degree-r interpolants of F_r:

- use the nearest r+1 samples strictly left of x;
- use the nearest r samples left of x and the nearest one right of x.

Every (r+1)-st divided difference of F_r is nonnegative: each truncated power has nonnegative (r+1)-st distributional derivative, and smoothing it with a positive mollifier gives the ordinary divided-difference mean-value theorem before taking limits on these fixed distinct nodes. The interpolation error has the sign of the product ∏(x−X_j). The two products have opposite signs, so the interpolants bound F_r from below and above. The Lagrange coefficients are bounded since all nearby gaps are comparable. Interpolating x^(r+1)/(r+1)! separately, its error is exactly that product divided by (r+1)!. Normalizing gives

    |E_r(x)| ≪_(K_i,r,k) Σ_nearby samples |E_r(X_j)| + H^(r+1)/x^r.

The second term is O(√x) throughout k≤2(r+1). For r=1 the new interpolation cost is quadratic in the gap rather than linear. Clipping is inactive when the fixed threshold passes because ⌊2√X⌋>√X for X≥3. The sampled errors then obey the required bound, hence so do all real heights.

## The unclipped mean

Square the sandwich on each interpolation interval. Its dx/x weight is O_K(1/m), and each sample occurs in O_r(1) neighboring intervals. For the unclipped d0 this yields

    ∫_1^Y |E_r(x)|² dx/x
      ≪_(K_i,r,k) Y + Σ_(m≲Y^(1/k) assigned to i) m^(k−1) d0(m^k)²/m^k
      = O_(K_i,r,k)(Y).

Here the largest weight is O(Y^((k−1)/k)), and the hypothesis bounds the normalized cumulative sum by O(Y^(1/k)); its nonnegative terms may be restricted to each field. The rounding error contributes only O_K(log Y).

Finally, either the pointwise estimate or the mean estimate (by dyadic Cauchy–Schwarz) continues the Mellin transform holomorphically to Re s>1/2. For Re s>1 it equals

    ∫_1^∞ E_r(x)x^(−s−1) dx
      = (−ζ'_K/ζ_K)(s) / [s(s+1)⋯(s+r)] − 1/[(r+1)!(s−1)].

The kernel cannot suppress an off-line zero. The functional equation gives GRH.

## Sharpness for interpolation from sample values and positivity alone

Between successive samples at spacing H_j, add to the main polynomial a compact smooth bump of height c H_j^(r+1), scaled to fit within that interval. Use a fixed profile and choose c so small that the (r+1)-st derivative remains positive. All sample values stay exact, but the normalized peak error is of order H_j^(r+1)/X_j^r. For k>2(r+1) this exceeds √X by a power. Thus the sampling exponent cannot improve using only positivity and sample values. This is a continuous countermodel to the interpolation inference, not an arithmetic construction or a claim about actual primes.

The [Ferrers pure-conductor test](https://github.com/eliottcassidy2000/math/blob/34db960fc41ec66e7158f1d1f6e42bc805ab6da1/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md) thins residues, not heights. The [uncapped split-class log mean](https://github.com/eliottcassidy2000/math/blob/41d02a446d29eeb4346ecdfaefe0ef1046e1c0c0/research/dirichlet-grh-logarithmic-triangle-deficit-mean.md) uses a different prime register, while the [exact geodesic recursive write](https://github.com/eliottcassidy2000/math/blob/c94ee0d9e106e6f3da72c87dd993953536fcdcca/research/golden-geodesic-recursive-petersen-register-minimum-lifts.md) gives a separate example of accounting for the spacing rather than only preserving the register.
