# The dyadic root stratification raises the two-arm cutoff to log₂ R

Sharpen the [Fibonacci and square-progression count](./hardy-square-sum-collatz-joins-fibonacci-square-congruence.md). Let N(R,L) count pairs of positive distinct endpoints in [1,R] with square sum and a common numerical landing in at most L total shortcuts. The signs may differ across arms, each held fixed within its arm. For every η>0,

    N(R,L) ≪_η (L+1)^3 [√R·2^((1/2+η)L) + 2^((1+η)L)].

In particular all but o(R) edges in any Hamilton path of the square-sum graph need more than (1−ε)log₂ R combined shortcut steps to meet, for every fixed ε>0. No height cap on the landing is needed. This is a short-join count, not a proof of convergence.

## Couple the dyadic saving to the number of compatible word pairs

Write M≥m for the two word lengths, and α=log₂ φ for the Fibonacci growth exponent. For fixed words, the admissible square totals run in a progression c mod D as in the linked proof. In particular D≥2^M, v₂(D)≥m, and D≤2^(L+1)3^L. Each total gives at most one pair. Also, each word of length l determines exactly one initial residue modulo 2^l; this is the bijection given by the two shortcut branches (extend a word by one bit by refining its cylinder into its two lifts).

Classify compatible word pairs by h=min(m,v₂(c)). The number in any given stratum is

    ≪ 2^M min(φ^m, 2^(m−h)).

For the first bound use the established Fibonacci compatibility estimate. For the second, fix the longer arm's word; its start is fixed mod 2^h. Divisibility of the total by 2^h forces the other start to be its negative mod 2^h. Thus at most 2^(m−h) shorter words remain. Importantly this uses the same word pair as the root test, not independent frequency assumptions.

When h<m, the square congruence has no solutions if h is odd. For even h, at 2 the roots run in at most four classes of period 2^(v₂(D)−h/2). That improves the old square-root modulus lower bound by a factor at least 2^((m−h)/2). For h=m use the previous uniform lower bound with no improvement; this gives the same expression. At the odd primes the linked root bound is unchanged. Thus the number of roots in each word pair is

    ≪_η 2^(ηL) [1+√R·2^(−M/2−(m−h)/2)].

In the square-root term the two estimates couple: with u=m−h, the exponent is M/2+min(αm,u)−u/2 ≤ M/2+αm/2 ≤ L/2. The constant term summed over all strata is bounded by 2^((1+η)L). Summing over lengths, the h strata, and the choices of rails proves the estimate. Set L=floor((1−ε)log₂ R) and take η small enough for both terms to be o(R). Unlike the preceding 0.837… bound, this uses the exact relation between rare high dyadic divisibility and the strength of the root congruence: a pair that loses the latter saving has already paid a word-count cost.
