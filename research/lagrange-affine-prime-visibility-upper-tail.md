# At most two exceptional primes near the affine word-budget ceiling

[Hadamard's integer envelope](https://github.com/eliottcassidy2000/math/blob/0ca727dd00c8e56232ab866579401fe33798f311/research/hadamard-affine-word-radius-exact-integer-envelope.md) bounds the maximum whole value of P(3) for normalized integral P with P(2)=0 and cost 2d+k, where d=deg P and k=||P||₁. Visibility of p instead asks if p divides a nonzero P(3). The upper tail has an exact description.

* **Even budget 2D+6, D≥6.** Above 4·3^(D−3)+1 there is at most **one** visible prime. The only candidate is the odd member of (3^(D−1)±1)/2, and it is visible if and only if it is prime.
* **Odd budget 2D+7, D≥6.** Above 3^(D−1)+4 the only visible primes are whichever of 4·3^(D−2)±1 are prime.

## Proof

Use the inherited estimate |P(3)|≤k·3^d/9 and the contiguous-block argument for P=(X−2)Q. A single block with k≤6 has value at most 54, with k≤7 at most 189. With two blocks of combined cost at most seven, the only possibilities are two unit monomials (costs 3+3), or a unit monomial and an adjacent pair with equal signs (3+4). Disjoint supports in P ensure the budgets add; the low endpoint of Q is at zero. This is a two-piece staircase with a signed choice at each piece.

Also **P(3) and k have the same parity**, because P(3) ≡ ΣP_i ≡ Σ|P_i| mod 2. For even k, every odd prime divisor is at most |P(3)|/2.

On the even budget, at k≥8 even this last bound is at most 4·3^(D−3), with the maximum of the estimate at k=8. At k≥9 odd the full value bound is at most 3^(D−2). The bounds decrease in each parity as k increases by two, since d must drop. At k=7 the two-block maximum has the adjacent pair high, at Q-degrees D−3,D−2, and yields at most 4·3^(D−3)+1 (the low pair gives at most 3^(D−2)+4). The single-block bound is below the cutoff. At k≤6 two monomials have value 3^j±1, where j≤D−1. For j≤D−2 their prime divisors are too small, so only j=D−1 remains. A prime dividing either half but smaller than that half is at most half of the half. This is already below the cutoff, and the even half gives no candidate above it. Both extremal polynomials are admissible, proving the iff.

On the odd budget, for any even k an odd prime divisor is at most half of the exact integer envelope, below the stated cutoff. At k≥9 odd the weighted estimate is at most 3^(D−1), below the cutoff. For k≤7 the single block is too small, and two monomials are also too small. A low adjacent pair gives at most 3^(D−1)+4. A high adjacent pair below its highest position gives at most 4·3^(D−3)+1. The only two remaining magnitudes are 4·3^(D−2)±1, both attained by signed high pairs, and their proper divisors lie below the cutoff.

For example, the even budget 18 sees no primes above 109 (the candidate 121 is composite). The even budget 22 sees 1093, and no other prime above 973. The odd budget 19 sees no prime above 247 (323 and 325 are both composite). Primality of 1093 is checked by trial division up to 33.

This refines the marked visibility bound, not the stopping predicate or the explicit finite-table halting question. Compare the [two-rail exact test ledger](https://github.com/eliottcassidy2000/math/blob/90ff2d9e533bd4f553a4472cb12230219a066a7c/research/lagrange-two-rail-exact-word-test-polynomial-budget.md): the first visible word can read a composite multiple, but in this upper tail the size and parity bounds leave only the stated explicit prime candidates.
