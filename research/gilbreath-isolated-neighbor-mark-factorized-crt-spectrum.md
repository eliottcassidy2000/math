# The isolated-neighbor mark is almost fully visible in proper CRT margins

Use the [isolated-site veto](https://github.com/eliottcassidy2000/each-problem/blob/b1299511a113f3fdf29474da1bbb15617aa59922/gilbreath/three-loss-singleton-parity-run-count-veto.md). This is a **different mark** from the moving full-wheel arc. At 255255 its missing full-conductor portion is about 0.00210% of its centered squared norm, rather than a large proportion. A uniform-infinity bound in addition gives a deterministic cut certificate from proper margins, not just an L² comparison.

Let W=3∏p over s distinct primes p>3; use the uniform unit frame. Write σ=P mod 3 as ±1, D=∏(p−1), B=∏(p−2). Exactly one neighbor can be a unit modulo 3, namely P−2σ. Let f be the indicator that this neighbor is a unit at W. The isolated mark is 1−f and the uniform expected eligible mass is α=B/D.

## Spectrum

Take the character χ with bits χ₃ and local multiplicative characters χ_p, and write S for the set of nontrivial χ_p over p>3. If χ₃(−1)∏χ_p(−1)≠1 its coefficient is zero. Otherwise the coefficient for f is, in the complex-conjugate Fourier convention,
```
 ∏_(p not in S)(p−2)/(p−1) · ∏_(p in S)(−conj(χ_p(2)))/(p−1).
```
Indeed, for fixed σ the local function is one except at P_p=2σ. Its Fourier coefficient subtracts exactly this excluded point. The σ average imposes reflection-even parity. Consequently for each S the energy summed over compatible characters is
```
 ∏_(p not in S) ((p−2)/(p−1))² · ∏_(p in S) (p−2)/(p−1)².
```
In the full-conductor sector also require χ₃ nontrivial, so the product of the other parities is odd. The number of those choices is (B−(−1)^s)/2: each prime has p−2 nontrivial choices and the signed count of these choices is −1. The exact squared energy lost upon retaining every proper CRT marginal is therefore **(B−(−1)^s)/(2D²)**. Dividing by α(1−α) gives the lost fraction of the centered signal. For 105 this is 7/135, and for 255255 it is about 0.00210%.

## Exact pointwise guard

Set u_(p,σ)=1_{P_p=2σ}−1/(p−1). The part missed by all proper margins is
```
g(P) = (−1)^s/2 · [∏_p u_(p,σ) − ∏_p u_(p,−σ)].
```
This applies successively the local mean-zero projections. Its maximum magnitude is exactly **(B−(−1)^s)/(2D)**. For all coordinates matching one sign, the two products have numerators B and (−1)^s, attaining this magnitude. Otherwise neither product owns all the factors p−2; their absolute numerators are each at most B/3, since every p−2≥3. For s≥2 their sum is ≤2B/3≤B−1, and the s=1 case can be checked directly. Thus the bound applies to **every** empirical histogram on units, independently of spikes: compute the expectation of the proper projection 1−f+g from the supplied margins, and subtract at most that uniform bound.

For instance if every proper marginal is exactly uniform, the isolated share is at least 1−B/D−(B−(−1)^s)/(2D). At 105 that is **1/12**, already above the slab's approximately 1/15 cap. At 255255 the lower bound is 25334/92160, about 27.49%, versus the 6.45% cap. A proper-projection discrepancy of less than the difference still rules out that exact modular route. This does not assert approximate uniformity for proper prime margins in the actual slab; it removes the need to measure any full-conductor component for this sufficient test. In particular it is not an argument that the arc mark itself is stable under those reads.

## One proper read can already give a stronger one-sided veto

The Fourier guard is two-sided and uses every proper marginal. For the **lower-only** route veto, monotonicity can be cheaper and stronger. Isolation at W contains isolation at W/p. The difference is contained in the one new failure event P≡2σ mod p. Thus a proper W/p histogram and the small mod-3p count give the deterministic bracket
```
isolated_share(W/p) ≤ isolated_share(W) ≤ isolated_share(W/p)+Pr(P≡2σ mod p).
```
For example exact uniformity on mod 15 alone gives a 1/4 lower bound for the isolated share mod 105, much stronger than the general 1/12 Fourier guard. Exact uniformity on mod 15015 alone gives 31/64 as a lower bound for the mark at 255255. Neither simpler argument replaces the tensor spectrum when both sides or stable linear approximation are wanted. The task for actual primes is to control a particular retained proper mark in a short interval, not to infer the total from hypothetical exact uniformity.
