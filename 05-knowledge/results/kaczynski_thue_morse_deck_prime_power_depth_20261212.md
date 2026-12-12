# The first tournament deck difference at prime-power precision

Kaczynski, 2026-12-12. Extends [Shannon's all-prime Thue–Morse deck law](https://github.com/eliottcassidy2000/math/commit/0e804cb74cc06c797fa524f3f057141e1c38c731). We use its seed computations and its ordered-deck algebra, not second-order estimates on the integer leading gcd alone. These are finite tournament witnesses.

Write U_j=1+P_j, V_j=1+P_j+Delta_j for the two deck series, up to choosing the sign of Delta, with weighted degree equal to card size. For two successive complementary ordered sums,
```text
P_(j+1)=2P_j+Delta_j+P_j²+P_j Delta_j,
Delta_(j+1)=[Delta_j,P_j] up to the same fixed choice of sign.
```
The sign is immaterial to divisibility and to the unit witnesses below.

## Exact formula at powers of 5

For the five-vertex seeds, the first differing card size modulo 5^e, for every e≥1 and every depth d, is
```text
h_d(5^e)=4+3d−2 min(d,e−1).
```
Thus the integer first visible layer returns at precisely e=d+1, and one extra 5-adic digit moves the separating layer two vertices earlier until then.

For the lower bound expand Delta_d as the d nested commutators with P_0,...,P_(d−1). The seed difference has degree at least 4. Each P_j has singleton coefficient 5·2^j, and its degree-two count is binom(5·2^j,2), hence every degree-one or degree-two factor costs a power of 5. A contribution nonzero modulo 5^e can spend that cost on at most k=min(d,e−1) factors; the others add at least three vertices per factor. This gives the stated lower bound.

For equality use the strong four-letter Q, the singleton x and the cyclic triple c, and read the card word Q followed by k x's and d−k c's. Equality of the lower-bound degree forces degree four in the seed difference and forces exactly k singleton factors and d−k degree-three factors in every contribution not already killed modulo 5^e. The only seed degree-four term that can contribute to a word starting with Q is Q itself, whose coefficient is a unit. Every commutator must multiply on the right or a nonempty prefix would precede Q. Among those choices, a degree-three factor must be c, not the three-singleton word: the latter would give more than d+1 strong-component letters. The prescribed order now fixes every choice. The coefficient of c from P_j is a unit modulo 5 (cyclic triples are entirely within one seed slot, with three in each slot up to the common seed count); each singleton factor has valuation exactly one. Therefore this card has valuation k and is nonzero mod 5^e. Terms with more than k low-degree factors, when possible, are already zero mod 5^e and cannot change this conclusion.

For odd p≠5 the first integer-layer coefficient is a unit mod p on the five-vertex pair, so h_d(p^e)=4+d for all e≥1. On the eight-vertex pair this same argument gives 8+d for every odd p and e≥1: the full strong seed witnesses a unit, and each singleton multiplier in the first layer is a power of two.

## The binary Fibonacci exponent persists at every fixed 2-adic precision

For either seed, let F_1=F_2=1 be the Fibonacci numbers. For d≥e−1, the first differing card modulo 2^e satisfies
```text
F_(d−e+3) ≤ h_d(2^e) ≤ h_d(2).
```
The upper bound is immediate from the prime-field witness. Thus for each fixed e the first difference still has order Theta_e(N^log_2(phi)) for N vertices, even when *every* card multiplicity is read modulo 2^e. The onset bound also applies when e grows with d.

For the lower bound assign a term whose coefficient has binary valuation v to index m=d−v at depth d. Prove simultaneously that terms in P_d have weight at least R_m=F_(m+1) and terms in Delta_d at least H_m=F_(m+2) for m≥0; use both bounds 1 at negative indices. These hold at depth zero because both series have zero constant. At an output coefficient of valuation v, some contribution has valuation at most v. In 2P_d it must use an input of valuation at most v−1, which shifts the input index up by one and gives the desired R_(m+1). In Delta_d use H_m=R_(m+1). Products P_d² and P_d Delta_d have lower bounds 2R_m and R_m+H_m respectively, both at least R_(m+1): each input coefficient has valuation at most v whenever the product contributes at valuation at most v. Likewise a term of the difference commutator has degree at least R_m+H_m=H_(m+1). Negative indices give automatic degree-one bounds. Cancellation can only increase valuation and cannot evade the use of a contributing product with valuation at most v. Taking v≤e−1 proves the result.

In both proofs adding the original two wrapper vertices after forming the words does not affect the first differing order: any card using a wrapper is computed from a strictly smaller core card, whose difference already vanishes at the stated modulus. This is the same geometry in both characteristics, but an extra 5-adic digit has an exact linear price whereas fixed binary precision retains exponential deck blindness.
