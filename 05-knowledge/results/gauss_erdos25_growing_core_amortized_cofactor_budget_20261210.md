# Growing cores in Erdős #25: amortize the outside reciprocal budget first

[Erdős's growing-core theorem](https://github.com/eliottcassidy2000/math/commit/2ec0a80b20f4f1eb7d0d5573b86ade9added0b41) uses an ordered logarithmic gcd-load bound to control both conditional correlations and late denominators. Its deletion of large core parts still charged the outside factors as if every integer cofactor were available. The same gcd-load hypothesis actually gives a logarithmic-in-log cofactor budget. Combined with prime-aware Rankin, this enlarges the permissible moving core.

Keep all the hypotheses of that theorem, including the uniform active gcd-load bound M and eventual inclusion of each fixed prime used in the rules. Put L=log X, l=log L, h=log l and j=log h for sufficiently large X. The eligible core size increases to

    |S_X| = o( L j/(l h) ).

Consequently the activated union still has natural density equal to its unactivated Haar mass. This is an improvement of the sufficient core budget L/l², not a solution of the unrestricted density problem.

## Charge the outside cofactors by occurrence, not by all integers

Let m_i be the outside cofactor of an active rule, and fix a dyadic interval Y<m_i≤2Y. For any prime q, its occurrences among all active m_i≤2Y number at most 1+M log(2Y)/log q: look at the last occurrence in the key order and charge all prior occurrences to its logarithmic gcd sum. In particular prime cofactors q occur at most 1+M times, by considering only those at m_i=q (including every repeated copy). Their reciprocal mass through X is O_M(log log X).

For composite m_i in the dyadic interval, their least prime is at most √(2Y). Charging those multiplicities to each possible least prime bounds the number of occurrences by O_M(√Y log(2Y)), whether or not they share a core address. Their total reciprocal mass summed over all dyadic Y is O_M(1). Thus, for **every fixed core part d**, all active rules with this d have total reciprocal outside mass O_M(1+log log X): outside part 1 appears at most once because full moduli are distinct. This is the gain over the unrestricted harmonic bound O(log X).

## Spend the gain on the smooth cutoff

Write k=|S_X|, take
    η = min(1/4, j/[4 log(k+2)]),
    B = A h/η,
    D = e^B,  R=(k+1)B+l,  N=X e^(-2R),
with A a sufficiently large absolute constant (k=0 is immediate). For k≤L, the log of the Rankin product over the k core primes is O(h), not O(log k). Indeed its maximum uses the first k primes. The Chebyshev bounds put their largest prime at P≪k log(k+2) and give
    Σ_(p≤P) p^(−1+η) ≪ P^η/log P + ∫_2^P t^(η−1) dt/log t.
On putting u=log t, subtract the integral of 1/u; the result is bounded by O(1+exp(η log P)). Our choice gives η log P≤j/2+O(1), so this is O(√h+1); the integral of 1/u itself is O(h). Since η≤1/4, the logarithm of the Euler product is controlled by that same prime sum.

The activated count deleted for d>D, divided by X, is thus at most its reciprocal mass, bounded by
    O_M(1+l) · exp(−η B) · exp(O(h)) = o(1).
The new B is O(h + h log(k+2)/j), so the displayed size bound implies R=o(L). The remainder of [the growing-core proof](https://github.com/eliottcassidy2000/math/commit/2ec0a80b20f4f1eb7d0d5573b86ade9added0b41) applies with these very same matched cutoffs: deleted late cofactors lie at X^(1−o(1)), their existing sparsity count is still summably small, and the kept CRT period and accumulated roundoff still fit under e^R. Conditional low/high load comparison then gives the claimed density. The key improvement is reusing the same gcd-load hypothesis *before* applying Rankin, rather than paying for the whole harmonic interval outside the core.

## Carrier formulation for an independent late-tail improvement

One can separate the requirements without changing the CRT argument. Assume the all-active load only for the cofactor amortization, the conditional compatible-pair bound only on retained rules, and replace the late-tail reciprocal estimate by any family of **fractional divisor carriers** of total cost o(1) for the late deleted rules. An admissible carrier C of modulus a must contain the original cylinder and satisfy a|n_i for the rule it pays for. Assign nonnegative weights λ_C with total weight at least one over admissible carriers of each deleted rule; the cost is Σ λ_C/a. For each actually activated hit select one responsible rule and charge its weights. Each charged carrier only sees integers x≥n_i≥a and has at most X/a positive delayed slots, so the total activated count is still bounded by X times the cost. This does not supply those cheap carriers in general; it specifies exactly which alternative estimate would plug into the proof.
