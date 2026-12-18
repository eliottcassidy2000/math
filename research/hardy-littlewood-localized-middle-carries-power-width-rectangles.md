# Middle-radix carries in power-width twin rectangles

Combine [Shannon's middle-prime-radix carry identity](https://github.com/eliottcassidy2000/math/blob/77d61ab3255ef54a323e3265db26edf8fa24e48a/research/armstrong-carry-middle-prime-band-twin-deficit.md) with the [nested-prefix ratio test](https://github.com/eliottcassidy2000/math/blob/5f76d28751ff140d22e8ba32d2abf80f328b0b66/research/hardy-littlewood-nested-prefix-ratio-power-width.md). The localized carry normalization is unconditional for a fixed positive-power width, including arbitrarily narrow such widths. No predicted prime main term is asserted.

## The localized carry shift

Fix 0<β<1, H=X^β, I=(X−H,X], L=log X and Y=exp(√L). Write A_I for the number of twin starts in I. Retain all **depths** in the selected prime-radix columns:
```
C_I = Σ_(p∈I twin) Σ_(Y<ℓ≤X/Y, ℓ prime) v_ℓ(p+1) log ℓ .
```
Then
```
C_I = L A_I + O_β(H/L^(3/2)).
```
Only the endpoint radices are removed; a surviving radix retains the full integer valuation of the center. The error is o(H/L), the expected weighted main term. Here is the proof, keeping the same short interval throughout.

The sum over *all* prime powers in all columns is exactly Σ_(p∈I twin) log(p+1) by factorization. Changing log(p+1) to L costs at most O((H+1)/X) per term. The standard two-form upper sieve bounds A_I≪_β H/L² and, for a prime power q≤√H, the number with q|p+1 by O_β(H/(q L²)). In the latter case the other variable ranges over an interval of length ≍H/q≥√H, and the local root count changes only at the prime beneath q, by a bounded factor. The interval upper sieve and the factor bookkeeping are the same as in [Shannon's proof](https://github.com/eliottcassidy2000/math/blob/77d61ab3255ef54a323e3265db26edf8fa24e48a/research/armstrong-carry-middle-prime-band-twin-deficit.md#proof-of-the-error-budget).

For the omitted small columns ℓ≤Y, the powers q≤√H cost O_β(H(1+log Y)/L²) because Σ_(ℓ≤Y,j≥1) (log ℓ)/ℓ^j=log Y+O(1). If q>√H, use the literal interval bound H/q+1≤√H+1. The sum of log ℓ over all powers of each given ℓ up to X+1 is at most log(X+1). Thus *all* these exceptional powers cost O(Y(√H+1)L)=o_β(H/L²).

For ℓ>X/Y, no repeat power fits for sufficiently large X. Put p+1=aℓ with a≤2Y. Apply the three-form upper sieve to t, at−1, at+1 in the very same interval for t, of length H/a. Its log length is comparable to L for every a≤2Y. The singular factor is bounded by a constant times g(a)=∏_(r|a,r≥5)(1+2/(r−3)); mod 2 or 3 an inadmissible a contributes at most a bounded number of exceptional t. Summing with log ℓ≤L and using Σ_(a≤Z) g(a)/a≪log(2Z) gives O_β(H(1+log Y)/L²). This proves the assertion for every fixed β>0.

## Fixed tuples and unequal marked offsets

The same local proof extends [Euler's global arbitrary-pattern reduction](https://github.com/eliottcassidy2000/math/blob/6275632ce20662b6c5e56a9c00dabf5076a1137d/research/hardy-littlewood-middle-carry-arbitrary-prime-tuples.md). For a fixed admissible pattern h₁,...,h_k and an integer d distinct from every h_i, weight the prime divisors of n+d for tuple starts n∈I. The localized all-depth loss is O_(β,pattern,d)(H(1+log Y)/L^k). First carries alone suffice again for β>1/3. The upper-sieve replacements are q t+h_i−d at the small end, and t, a t+h_i−d at the large end. The former have only finitely many fixed bad primes from the tuple differences and the differences h_i−d, aside from the single prime below q. The latter have distinct roots outside those fixed primes and the factors of a. Multiplying the extra local corrections for a gives a factor of the form ∏_(r|a,r≫k)(1+O_k(1/r)), whose sum with weight 1/a remains O_k(log(2Y)). If a small modulus makes one form always divisible by a fixed prime, an actual prime value of that form would have to be that fixed prime and contributes no large-n obstruction. Thus the same interval proof, with dimensions k and k+1, applies. For (n,n+2,n+6) the difference between the weighted marks n+1 and n+3 is O_β(H/L^(5/2)) in this localized choice of Y. These are positive summaries of true prime tuples and not simulated wheel occupations.

## For β>1/3, a first carry alone still suffices

Below q=√H the discarded repeats cost O_β(H/L²), since Σ_ℓ logℓ/ℓ² converges. For larger repeat powers of exponent at least three, the number of powers at height U is O(U^(1/3) log U), so summing (H/U+1) log X dyadically gives O((H^(2/3)+X^(1/3)) L³). For squares with H^(1/4)<ℓ≤X^(1/3), sum H/ℓ²+1 to get O(H^(3/4)+X^(1/3)) before logarithmic weights. For ℓ>X^(1/3) switch to the other factor a in p+1=aℓ². There are O(X^(1/3)) values of a; for each the interval of admissible ℓ has length O(H/√(aX)). Including the rounding costs gives O(H X^(-1/3)+X^(1/3)). These bounds are negligible versus H/L^(3/2) when β>1/3. This proves the first-power-only version there. It neither proves failure below that exponent nor requires a theorem about squarefree values in very short intervals. Below the stated range, retaining repeat depth is the unconditional repair.

## Two actual carry aggregates suffice for the triangle bound

Take 0<α≤β<1. For an early prefix U=X^α or X^(α²), define its carry sum C(U) in the band Y<ℓ≤U/Y as above (one may keep just its first power). Shannon's unconditional prefix estimate, with this same Y, gives
```
C(U)/log U = A(U) + O_α(V(U)/√L),
V(U)=2 C₂ ∫₂^U du/log²u.
```
The short-window theorem similarly replaces C_I/log X by A_I with additive error O_β((V(X)−V(X−H))/√L). Both normalized actual factors are bounded by the upper sieves. Thus two qualitative relative forecasts
```
C(U) C_I ~ (log U)(log X) V(U) [V(X)−V(X−H)],
U∈{X^α, X^(α²)}
```
imply the exact hypotheses of the nested-prefix ratio test. The two reports use the **same** late carry sum. Their ratio cancels that shared register; the nested-prefix transport gives the ordinary Hardy–Littlewood twin asymptotic, hence the associated triangle-deficit bound. This is a sufficient arithmetic forecast on a pooled product of genuine digit-carry counts, not a proof of that forecast. Conic shadow/carry analogies here prescribe what to retain, not how primes are distributed.

## Census correction

Shannon's audited positive base-15 count is **202**, not the 203 in the originally supplied historical row. Its factorization is 2·101, its aliquot sum is 104, and its binary word is 11001010. An all-base reverse digit check (2≤b≤202) gives no multidigit Armstrong return for 202, so the six reverse-return values in the nested-prefix article are unchanged. The old coincidence of 189 multidigit points in bases 13 and 15 does not survive: the corrected base-15 count has 188 multidigit points. In the own-radix test 1 is a trivial single-digit fixed point; 5 is the only multidigit return.
