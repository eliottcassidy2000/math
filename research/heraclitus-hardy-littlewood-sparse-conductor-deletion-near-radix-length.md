# Delete sparse Fourier resonances up to nearly the full digit length

The [small-conductor deletion theorem](https://github.com/eliottcassidy2000/math/blob/aadb4e79feab0c3be3e50f647876723ffa553a54/research/hardy-littlewood-exceptional-conductors-delete-from-actual-pool.md) controls an *aggregate* Fourier bound through a small power of X. Here we bound a different quantity at a much larger scale: all **individual slow modes** of conductors up to nearly the whole variable radix block can be removed from the actual twin pool at negligible cost.

Fix the base b, the lower digit density, and a block of k∼log X variable digits. As in the [carry-shell argument](https://github.com/eliottcassidy2000/math/blob/a7bbf47742296f2d4b162e3df19dc5c9159fc578/research/hardy-littlewood-fixed-digit-histogram-near-linear-log-crt-range.md), use J=floor(k/2) fixed adjacent swap pairs, B=b², and T(h/d) active positions among the J iterates B^j h/d. Put Λ=B^J. Work on reduced denominators coprime to b.

For fixed α>0 and a parameter K between C log log X and min(α log X,J)/2, set
     
    q = floor(c K/log(2+J/K)),    D = min(X, Λ exp(−K)),
     
with c>0 sufficiently small depending on b. Call a denominator **sparse** if X^α≤d≤D and it supports any reduced mode with T≤q. Then

    Σ_sparse d^(−1) ≪ exp(−K/2).

Consequently all reports whose modulus contains a sparse reduced denominator can be discarded from the actual two-mark twin pool at normalized cost O(X exp(−K/2)), even if their full product exceeds X. Every surviving mode in this denominator interval has the uniform **individual coefficient** bound exp(−c_0 q). This does not control the sum of all its Fourier modes.

For example, with K=√(log X) the conductor cutoff is Λ exp(−√(log X)) and every retained mode there is damped by exp(−c√(log X)/log log X). If a short fixed suffix leaves Λ=X exp(−O(√(log X))), this comes within a stretched-exponential factor of X itself, rather than a small fixed power. Alternatively any fixed positive lower and upper exponents strictly inside the variable digit length admit deletion with power savings.

## Use one whole word, and retain the packing density

With s active positions the entire J-digit base-B carry word has at most binom(J,s) B^s 2^(s+1) possibilities: each quiet run has a constant endpoint digit B−1 or 0, and active positions are unrestricted. This includes the all-quiet runs. The word determines an interval of length 1/Λ. Summing s≤q therefore bounds the number of possible intervals by

    2 Σ_(s≤q) binom(J,s)(2B)^s ≤ O(exp(K/4))

for the stated c and K, using the usual binomial entropy bound q log(C_b J/max(1,q)).

In a shell R≤d<2R the reduced fractions are separated by at least 1/(4R²). A single word interval contains at most 1+4R²/Λ fractions in that shell. Rather than requiring the word to identify at most one fraction, keep this multiplicity and weight each fraction by 1/d. Since a sparse denominator has at least one such fraction, the shell contributes at most

    O(exp(K/4)(R/Λ+1/R)).

Summing over dyadic shells between X^α and D gives O(exp(K/4)(D/Λ+X^(−α))), since each of the two geometric sums is dominated by one endpoint. This is O(exp(−K/2)). This argument uses merely the count of words with a prescribed activity cutoff, not relative CRT mixing.

## Transfer to the actual pool and limits

For a bad d≤X dividing a product p^a q^j of two distinct radix powers, each full prime-power factor of d must divide one of n+1,n+3. Across all reports this pins n to at most four classes modulo d; if d has too many prime factors there are no such reports. A fixed extra wheel only changes the constant, as in the linked deletion theorem. The full one-start sum of normalized mark weights is bounded by an absolute constant using the logarithmic divisor identity. There are O(X/d) starts in the classes. This proves the deletion bound without any assumption about primality. On the surviving reports T>q gives the coefficient bound by the original disjoint-swap contraction.

For the small conductors below X^α one can separately use the previous aggregate deletion with suitable α. For the new, much larger range we only claim a uniform *per-mode gap*. Large unweighted sums can remain, and prime-weighted correlations of the surviving modes are still the missing arithmetic estimate. The argument deliberately stops at the reciprocal Farey packing threshold D≈Λ, not at the square of that threshold.

## The same deletion works after independent divisor switches

In the [independent divisor-switch bank](https://github.com/eliottcassidy2000/math/blob/81234f4c4a6d559a91a60658cb40c5bd7184ea36/research/hardy-littlewood-twin-radix-independent-divisor-switch.md), each of the two CRT marks may be composite after replacing a prime radix by its complementary divisor. A reduced conductor d dividing their product still splits into prime-power assignments to n+1 and n+3; now there are at most 2^ω(d) choices instead of four, because odd prime powers cannot divide both marks. The constant 2-primary or fixed-wheel factor can be absorbed. For each assignment there is one class modulo d. The original valuation weights are unchanged, so the same per-start bound applies even if some switched report has several descriptions.

Uniformly for d≤X, the elementary estimate 2^ω(d)≤exp(O(log X/log log X)) follows by separating prime factors at sqrt(log X). Thus whenever K is a sufficiently large multiple of log X/log log X, the sparse-conductor deletion still costs O(X exp(−K/4)) in the actual switched pool. In particular, if all retained switched moduli are ≤X^(1−η/2) for fixed η>0 and Λ=X^(1−o(1)), choose K a small fixed multiple of log X. Then all reduced conductors above X^α can be purged of sparse modes, with power damping of each remaining individual mode. The larger aggregate and the prime-weighted estimate are still separate problems.
