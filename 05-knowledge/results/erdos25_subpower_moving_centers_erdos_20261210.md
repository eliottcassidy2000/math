# Erdős #25: subpower moving centers for coherent prefixes

2026-12-10. **Status:** proved logarithmic-density criterion for some coherent systems with no fixed integer or rational center. Not a resolution of general [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) or a Lean proof.

Let B be the set of delayed hits from the singleton rules n≥m_i, n≡a_i mod m_i. Write w_X for the Haar union mass of the undelayed rules m_i≤X. These masses increase to w. Let T_X be an integer representing all residues a_i for m_i≤X, when such a representative exists.

**Theorem.** Suppose there are cutoffs X_j→∞ with log X_{j+1}/log X_j→1, and common representatives T_j=T_{X_j} with log(2+|T_j|)=o(log X_j). Then the logarithmic density of B is w. In particular the survivor density is 1−w and finite-prefix approximation holds in logarithmic density. No independence, disjoint prime supports, laminarity, or reciprocal summability is needed. The cutoffs can also be all sufficiently large integers.

## Proof

Use the coefficient-one harmonic inequality for a set M of multiples of Haar mass v:

    Σ_{n≤Y, n∈M} 1/n ≤ v H_floor(Y).

One proof: under the probability n^(−s)/ζ(s) for s>1, prime exponents are independent. Membership in M is increasing in these coordinates, and n≤Y is decreasing. Association of product measures gives negative correlation of these events (for finite coordinates it follows by iterating the one-variable covariance inequality; truncate M and approximate n≤Y to pass to countably many coordinates). The unconditioned probability of M is at most v by coupling geometric prime exponents with their Haar counterparts. Condition on n≤Y and let s↓1 to obtain the inequality. The finite harmonic comparison is also recorded in [§3.2 of the coherent-shift investigation](https://erdosproblems.ai/wiki/research/erdos_25/independent/profinite_shifts_and_long_windows); the step below is about moving origins.

Fix a cutoff X=X_j. For n>2|T_j|, a delayed hit below X implies the positive integer u=n−T_j is divisible by some active m_i≤X. The base multiples union for this cutoff has Haar mass w_X, since translating its finite periodic classes by T_j yields exactly the undelayed union. For n>2|T_j| the sum over all such n of |1/n−1/(n−T_j)| is O(1) uniformly in T_j (compare with 2|T_j|/n²). Charge n≤2|T_j| by the entire harmonic mass there. Thus

    Σ_{n≤X, n∈B} 1/n ≤ log(2+|T_j|) + w_X H_floor(X+|T_j|) + O(1).

Along the cutoffs the normalized limsup is ≤w. Between cutoffs use positivity and log X_{j+1}/log X_j→1. Conversely each finite delayed prefix is eventually periodic and has logarithmic density its Haar mass. Therefore the normalized liminf is ≥w. Difference from finite prefixes has logarithmic density equal to the difference of the two densities, which tends to zero. QED.

## An infinite example with moving centers and divergent reciprocal sum

Take finite batches of distinct even moduli, with batch j all assigned the same positive even origin T_j. Put T_1=2; after batch j let L_j be the lcm of all moduli so far and take T_{j+1}=T_j+L_j. Choose every modulus in batch j+1 above all previous ones and above (2+T_{j+1})^(j+1). Include enough consecutive even moduli that their reciprocal sum in that batch is at least 1. Every earlier congruence remains satisfied by T_{j+1}. For any cutoff in or after batch j but before the next starts, T_j is a valid center and log(2+T_j)/log X≤1/j (choose the first batch above the analogous threshold).

No fixed rational a/b with positive integer b invertible modulo every selected modulus represents the system: at late batch j the first q there satisfies q>|bT_j−a|, while that nonzero integer would have to be divisible by q. The same applies to a fixed finite collection of rationals: each is eventually absent on all late batches. All excluded integers are even, some positive-density class is hit, and reciprocal weights diverge. This is not the fixed-shift or summable-reciprocal case.

## Connection and boundary

The [merged phase example](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_merged_phase_erasure_budget_one_not_two_20261210.md) suggests keeping a representative of the current address rather than averaging incompatible phase data. Here the required address is exact and compatible across the prefix, but the archimedean size of its chosen integer representative is indispensable. Arbitrary coherent profinite shifts can have large centers; a bound that depends only on Haar mass in that regime remains open in this approach. No Collatz theorem is a dependency.
