# The half-power prime-deletion endpoint has a logarithmic resonance

The [fixed-power zero decoder](https://github.com/eliottcassidy2000/math/blob/82a3dbb2c8ccd4235e7ac3936137daa7fc98aedd/05-knowledge/results/ramanujan_power_thinned_prime_bank_shifted_zero_decoder_20261212.md) leaves the half-power endpoint open. Under GRH it can be reached with a logarithmic cushion. Delete at the fixed cumulative-floor rate epsilon w(a)(log p)^k/sqrt(p), with any integer k≥2, and compare the ordinary and thinned integer optima at the same prime cutoff as before. This deletes only O(sqrt(x)(log x)^(k−1)) primes. A central ordinate turns into a known logarithmic ramp, while each nonzero ordinate survives with denominator iγ(1+iγ).

## Conditional reconstruction at the endpoint

Fix q, δ=1/phi(q), weights w(a)>0, and define
```
b_γ = −δ Σ_χ m_χ(γ) Σ_a w(a) conjugate(χ(a)),      γ ≠ 0,
b_0 = −δ Σ_χ m_χ(0) Σ_a w(a) conjugate(χ(a))
      − (δ/2) Σ_a w(a) R_q(a).
```
These are the formal amplitudes of the ordinary marked prime error; the second term is its square bias. Retain ordinary costs p+1 and use the two drifting baselines of the matched-cutoff decoder with h(x)=(log x)^k/sqrt(x). For u=log x the unnormalized comparison satisfies
```
(D_0−D_thin)/epsilon =
 b_0 [u^(k+1)/(k+1) − u^k]
 + u^k Σ_(γ≠0) b_γ exp(iγu)/[iγ(1+iγ)]
 + o(u^k).
```
Thus the raw leading coefficient recovers b_0; subtract its full displayed ramp and the known square bias, then use Fourier averages to recover every b_γ. Class weights independent over the character-value field allow the same exact character-by-character decoding. This conclusion needs GRH and fixed q, not any independence or uniform spacing of ordinates.

## The ordinary Taylor error cancels between banks

Let E_B=θ_B−T_B, W_B=∫E_B g', g=x/log x, F_B'=gη_B, T_B'=η_B. At common x put R_B=d_B(x)−F_B(x) and y_B=F_B^(-1)(d_B(x))−x. The exact identity is
```
T_B(x+y_B)−T_B(x) = R_B/g(x) + J_B,
J_B=∫_0^(y_B) [(1−g(x+t)/g(x))η_B(x+t)]dt.
```
For both banks |y_B|=O(sqrt(x) log²x). By Abel summation the deleted prime error is polylogarithmic under GRH: h E is O(u^(k+2)) and ∫h' E is O(u^(k+3)); a floor changes cumulative log weight by O(log x). The corresponding W difference divided by g is polylogarithmic. Subtracting the two cost equations R_B=∫_0^(y_B) g(x+t)η_B(x+t)dt therefore gives |y_0−y_thin| bounded by a power of log x: R difference divided by g is polylogarithmic by partial summation and η_0−η_thin=O(x^(-1/2)u^k) throughout the integration interval. The J difference now tends to zero. On the shared interval use the bound O(|t|/x) for the first factor and O(x^(-1/2)u^k) for the density difference. The unmatched interval has polylogarithmic length and first factor O(x^(-1/2)log²x). Signed integration intervals cause no change to the bounds.

The π_B terms divided by g also cancel up to o(1): the deleted count is O(sqrt(x)u^(k−1)) by the prime number theorem and Abel summation. Finally the bounded floor discrepancy changes W/g by O(u), so the exact integer comparison equals epsilon W_h/g+O(u), with W_h the unrounded weighted error of the marked progression mixture. This improves on the O(log^4 x) bound for two errors treated independently and is enough for k≥2.

## The resonant mode and the other modes

Write A=∫E for the integrated marked progression error. Its explicit formula is a uniformly absolutely summable sum of modes B_γ x^(3/2+iγ), with B_γ=b_γ/[(1/2+iγ)(3/2+iγ)], and remainder O_q(x^(4/3)log²x), by [the optimized residue-bank spectrum](https://github.com/eliottcassidy2000/math/blob/656e717c52df44e2dfee43056e0443bd5567e813/05-knowledge/results/ramanujan_prime_frame_envelope_recovers_dirichlet_zero_spectrum_20261212.md). Constants from lower endpoints in the following transforms contribute at most O(1) after dividing by g. For each mode, one can take its smooth derivative as the associated E; the integrated transfer remains legitimate because
```
A_h(x)=h(x)A(x)+∫_2^x A(t)[−2h'(t)+(x−t)h''(t)]dt+O(x).
```
The explicit-formula error contributes O(x) to A_h: the only term with an extra factor x integrates t^(−7/6) times a fixed log polynomial, which converges. It hence contributes O(1) to W_h/g by integration by parts.

For the γ=0 model the derivative of the underlying prime error has amplitude b_0 x^(−1/2), so E_h(x)=b_0 u^(k+1)/(k+1)+O(1). Its W_h/g is b_0[u^(k+1)/(k+1)−u^k]+O(u^(k−1)+1). To see this, integrate g' by parts once, then use ∫_2^x (log t)^(k−1)dt=x u^(k−1)+O(x u^(k−2)) for the resulting integral of g(t)(log t)^k/t. No Fourier coefficient at zero is lost: it is the ramp coefficient, not an oscillatory read.

For γ≠0 calculate from the A_h formula. Set L(t)=(log t)^k. The three leading terms of A_h/x, divided by B_γ exp(iγu)u^k, are 1, 1/[4(1+iγ)] and 3/[4iγ]. Indeed x^(3/2)h'=−L/2+dL/dlog x and x^(5/2)h''=3L/4−2dL/dlog x+d²L/(dlog x)². In the integral terms substitute s=log t and integrate exp(iγs) or exp((1+iγ)s) against these polynomials. The error after restoring the prefactors is O_q(|B_γ|(u^(k−1)+1)), uniformly in nonzero γ: the ordinate set for finitely many fixed characters has a positive distance from zero once zero itself is excluded. The leading rational expression is
```
1 + 1/[4(1+iγ)] + 3/[4iγ]
= (1/2+iγ)(3/2+iγ)/[iγ(1+iγ)].
```
Sum the errors absolutely. For these oscillatory terms, W_h/g differs from A_h/x by O_q(u^(k−1)+1), because A_h=O_q(xu^k) and g''=O(1/(x log²x)). This gives the displayed endpoint formula. The mechanism differs from [Fermat's single-bank two-window construction](https://github.com/eliottcassidy2000/math/commit/7ca6738c3dd86aaa732bfbd11fa77e4160b5b5f0): here the comparison matches cutoffs and uses a separate ordinary bank to resolve a signal only polylogarithmic in x.

This does not cover the pure p^(−1/2) deletion rate, for which the deterministic O(log x) floor error can obscure the resonant read. It is not a proof of GRH or of a one-sided envelope.

## Replay

The rational oscillatory factor is checked symbolically by multiplying through by the denominator: (z)(1+z)+z/4+3(1+z)/4 = z²+2z+3/4. The finite rounding replay from the sparse decoder continues to apply; no numerical zero list is needed.
