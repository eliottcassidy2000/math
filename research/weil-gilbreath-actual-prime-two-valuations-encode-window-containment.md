# Two prime valuations encode window containment on genuine consecutive-prime blocks

The [positive divisible runs construction](https://github.com/eliottcassidy2000/math/blob/68ad249eb7658dc1b6c5c7bf60b29d36f2c0b4a0/research/gilbreath-positive-divisible-runs-at-all-finite-depths.md) used one geometric base, so its marked valuations all increased together. That constraint is not forced by consecutiveness.

**Result.** Fix maximum fold depth D, length L, divisor Q, and distinct auxiliary primes p,q. Infinitely many blocks of D+L+1 consecutive primes share one half-gap word. At all depths 0,…,D, it is positive and strictly increasing horizontally, and all entries are divisible by Q. Its p-valuation strictly increases horizontally and its q-valuation strictly decreases horizontally, starting above any prescribed lower bound on either valuation. Moreover the joint (p,q)-valuation pair labels every support interval uniquely, across depths. The p,q-primary part of the entry on interval I divides the corresponding part on J exactly when I contains J. Hence no two distinct entries in one row divide one another, although every entry can be made divisible by any prescribed Q. Here support intervals have endpoints in the actual selected block, not independently selected auxiliary primes.

## Proof and a more general exact marking rule

Let m=D+L+1 and take K sufficiently large for [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/html/1311.7003#Thmtheorem1). Choose K offsets 2x_j indexed in increasing order. All x_j are multiples of one integer C divisible by Q and every prime ≤K. For a finite set of auxiliary primes ℓ independently preassign exponent profiles a_(ℓ,j)≥v_ℓ(C), and unit profiles u_(ℓ,j) modulo ℓ^s for any fixed s≥1. Require that the exponents in every auxiliary profile are pairwise separated by at least s+D+2. Use

    x_j ≡ ℓ^(a_(ℓ,j)) u_(ℓ,j)  (mod ℓ^(a_(ℓ,j)+s)).

This is consistent with x_j≡0 mod C: at each auxiliary prime our new condition already supplies the required factor of C, and the other prime powers of C are coprime to the new moduli. Independently take each x_j in its resulting positive progression sufficiently large that x_(j+1)> Bx_j for an integer B>2(D+2). Modulo any prime ≤K, the offsets all coincide; above K there are fewer offsets than residue classes. Thus the offset tuple is admissible. Apply the theorem with slope 1. A single ordered subsequence j_0<...<j_(m−1) occurs as consecutive primes N+2x_(j_i) for infinitely many N. We do not control which subsequence is selected.

For a window of r+1 selected primes, where r=d+1, its folded half-gap value is

    F = Σ_(a=0)^r (−1)^(r−a) binom(r,a) x_(j_(i+a)).

Indeed the last term strictly dominates the earlier ones: their total relative magnitude is at most (1+1/B)^r−1<1, also for r=D+2. Ordinary differences are therefore positive throughout the needed folded triangle, and the next positive ordinary difference makes each row strictly increasing.

Fix an auxiliary ℓ and let a* be the position in this window with smallest marked exponent for ℓ. The term there has valuation a_(ℓ,j_(i+a*))+e, where e=v_ℓ(binom(r,a*)). As binom(r,a*)≤2^r, e≤r; the exponent separation makes every other summand vanish in the normalized read modulo ℓ^s. In particular the exact valuation is a_(ℓ,j_(i+a*))+e, and the unit modulo ℓ^s is u_(ℓ,j_(i+a*)) times the signed ℓ-unit part of binom(r,a*). Arbitrary nonmonotone mark profiles are allowed on the original tuple; this is a formula on the survivor, not a claim about realizing a prescribed output word on every survivor.

Now take increasing marks a_(p,j) and decreasing marks a_(q,j), spaced as required. Their minimizing positions are the left and right endpoints respectively. Both binomial coefficients there have absolute value one. Hence their valuation pair records just those two endpoint marks, with p increasing in the left endpoint and q decreasing in the right endpoint. Comparing pairs coordinate by coordinate gives the reversed containment order claimed above; restricting to one row gives the divisibility antichain. Unit profiles, if retained, apply the sign (−1)^r to the p-read and no sign to the q-read. One therefore gets opposing vertical behavior at the same starting column as well: the p-mark holds while the q-mark strictly falls with depth. No global size bound on the offsets follows.

## Connection and limit

The atlas's [odd-phase staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) calls for keeping both endpoints of each footprint. Here two valuations do it on an infinite family of genuine blocks, with no implication that two fixed primes do so on arbitrary prime windows. The [prime-ending current](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) distinguishes finite wheel data from realized consecutive primes; the consecutivity is provided here by the cited theorem, not by CRT. The [Collatz same-address comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) explains the split between magnitude selecting a real sign and valuations selecting a local term. Those winners need not agree.

This rules out a location-free run bound even if positive Q-divisible entries in a row are required to be pairwise incomparable by divisibility, or their coexisting valuations must run in opposite directions. It does not give a scale-dependent run bound, an odd-parity run result, or a bound at the leading prime-2 wall.
