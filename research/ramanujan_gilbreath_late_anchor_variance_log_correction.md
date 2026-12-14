# The first nonzero packing correction is a trimmed exponential variance

The [common-power rank calculation](https://github.com/eliottcassidy2000/math/blob/e0535080acf988d266681d4ca862f616d5630ce8/research/ramanujan_gilbreath_anchor_cubic_log_correction_cancels.md) eliminated a first-order packing term. The next one is positive in the saving, and can be evaluated without choosing a particular complete mix.

For any fixed arity r≥3 let x=P^(1/r), ℓ=log x and h the eligible prime count up to x (fixed wheel). Use c_r and L_r of the [fixed-arity product theorem](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_gilbreath_late_anchor_exact_cubic_constant_mixability.md). Let σ_r² be the variance of −log U for U uniform on [c_r,1−(r−1)c_r]. Then the maximum number of disjoint r-factor product-<P groups is
`(L_r/r)h · [1+σ_r²/(2ℓ²)+O_r(ℓ^−3)]`.
For the full late bank the saving is therefore
`m/2−B = h · [0.420717186171650… + 0.065213641598745…/(log x)² + O((log x)^−3)]`,
with x=P^(1/3). As before h is the actual eligible cubic prime count, not x/log x.

## Replace the empirical primes by a smooth rank map

Use (I(s)=\int_{e^2}^s dt/\log t) and let (u_x(ρ)) be defined by I(xu_x(ρ))=ρI(x). Fix rank length Λ in a compact neighborhood of L_r. Uniformly up to this bounded rank, p_i/x differs from u_x(i/h) by O_N(ℓ^−N) for each fixed N, by the classical PNT remainder; the inverse normalized integral has bounded derivative in u since \(\log(xu)≤\ell+O(1)\). For uniformity at tiny values, both normalized counts can first be bounded by monotonicity below x/ℓ^(N+2), where they are O(ℓ^−(N+2)). The finite wheel contributes O(1/h). Repeated integration by parts in I gives, for bounded s,
`log(I(x exp(s))/I(x)) = s−s/ℓ+(s²/2−s)/ℓ²+O(ℓ^−3)`.
Consequently if b=log ρ stays bounded,
`log u_x(ρ) = (1+1/ℓ+2/ℓ²)b−b²/(2ℓ²)+O(ℓ^−3)`.
The expansions are differentiable uniformly on compact interior intervals.

## Perturb the optimal lower sum, not an arbitrary coupling

If the normalized rank is uniform on [0,Λ], the log variable Y=−log u_x(rank) has a decreasing density: up to normalization it is exp(−y)/(ℓ−y), and xu_x≥e² keeps ℓ−y≥2. One may translate this bounded law before applying the [Wang–Peng–Yang theorem](https://sas.uwaterloo.ca/~wang/papers/2013Wang-Peng-Yang-FS.pdf#page=9); translation just shifts the sum. Its quantile at t is −log u_x(Λ(1−t)). Let d=log Λ, q(t)=−log(1−t), and A_ℓ=1+1/ℓ+2/ℓ². On a neighborhood of the middle quantile band the quantile is
`A_ℓ(q(t)−d)+(d−q(t))²/(2ℓ²)+O(ℓ^−3)`.

The theorem computes the largest almost-sure lower sum as r times the mean quantile over t∈[(r−1)c,1−c], with c determined by the first crossing of its band-average equation. The crossing for the unperturbed exponential is c_r, simple and interior. The crossing is invariant under an affine change of the quantile, so the perturbed c differs by O(ℓ^−2) uniformly in d near log L_r. To justify the first crossing rather than just a local root: the quantile is increasing and convex, so H(t)=(r−1)quantile((r−1)t)+quantile(1−t) is strictly convex. The crossing function is ∫_c^(1/r)(H(t)−H(c))dt; its derivative is −(1/r−c)H'(c). Hence it first increases, then decreases to zero, and the local interior crossing near c_r is the first one. The derivative of the trimmed mean with respect to c vanishes at c_r for the unperturbed quantile: its numerator derivative is −H(c), while the crossing says H(c_r) equals r times that mean. Thus moving the endpoints by O(ℓ^−2) affects the affine part only at O(ℓ^−4), and the quadratic part likewise at O(ℓ^−4).

Put d₀=log L_r, the unperturbed trimmed mean. The exact optimal lower-sum threshold divided by r is therefore
`A_ℓ(d₀−d) + [σ_r²+(d−d₀)²]/(2ℓ²) + O(ℓ^−3)`.
A feasible product coupling corresponds to a nonnegative sum threshold. Taking (d=d₀+σ_r²/(2ℓ²)\pm Cℓ^{-3}) with a sufficiently large constant gives opposite signs and margins of order ℓ^−3. The [rank-jitter upper transfer and mesh lower transfer](https://github.com/eliottcassidy2000/math/blob/e0535080acf988d266681d4ca862f616d5630ce8/research/ramanujan_gilbreath_anchor_cubic_log_correction_cancels.md) now use the smooth marginal and mesh of size ceil(ℓ⁴). Uniform empirical error is smaller than the strict margin, floor losses are polylogarithmic, and we can reserve O(h/ℓ³) rank points to absorb bin floors. This gives the stated fixed-arity expansion. The same o(h/ℓ³) deletion of bins with four or more factors, and pairing of leftovers, give the mixed late-bank formula at r=3.

Numerical audit: c₃≈0.09454157778810413 and σ₃²≈0.310011778659017. Integrate log² u using the antiderivative (u[(\log u)^2-2\log u+2]) to evaluate it. This is a late-bank packing result, not a correction for the universal distinct-incidence bank or a theorem about the fold's chosen marks.
