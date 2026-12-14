# Tensor packing for arbitrarily many independent index-two prime towers

**Theorem.** Let p_1,…,p_d be odd primes for which h_i=ord_(p_i)(2)=(p_i−1)/2 is odd, v_(p_i)(2^h_i−1)=1, and the orders at different prime-power coordinates are pairwise coprime at all depths. Equivalently, for i≠j, gcd(h_i,h_j)=1 and p_i does not divide h_j. For g=∏ p_i^(a_i), put
```
O = ∏(1+2a_i) − 1.
```
Then exactly floor(O/3) disjoint Schur triples can be packed in the nonzero doubling orbits. The exact cap-three and cap-four route counts are both (m+1−O)/2+floor(O/3). This closes the [arbitrary-support finite box](https://github.com/eliottcassidy2000/math/commit/65338dc8fb711e5d4be4e2e502106f2bf8d331ec) in this independent index-two case for every dimension, without checking exponentially many corner certificates.

These are nonempty hypotheses in dimension three: 7,23,167 have orders 3,11,83, respectively; the least residues of 2 raised to those exponents modulo the respective squares are 8,461,17870, none 1. In this example, g=(7·23·167)^2 gives 124 orbits and exactly 41 triples. The theorem is uniform in dimension as a conditional implication on its explicit prime conditions; it does not assert arbitrarily large prime sets with those conditions.

## Product coordinates

At any prime coordinate, write 0 for order one, and two signs at every positive exponent (the two leading quadratic classes). Immediate growth identifies the local doubling quotient with these signs. Coprime orders make the simultaneous doubling orbit the product of the local orbits: any tuple of local phases is simultaneously reachable. This yields the product count including the all-zero word, which is removed. A triple of tuples with the third designated as output is an actual Schur triple whenever the coordinate triples are individually feasible: choose local representatives then apply CRT to the two inputs and the output.

Holding a coordinate fixed never obstructs the sum: x+x=2x keeps its orbit, including the 0 orbit. On a positive coordinate of the same level, any three signs are also feasible by the [local rule in the two-prime proof](https://github.com/eliottcassidy2000/math/commit/9bacd162a2ee58f34923a90031eb954596621afe). For distinct levels, two equal upper levels with opposite signs can supply any lower orbit, including zero.

## Remove full strips

For any coordinate and any fixed tuple of the others, group positive levels in threes. The two upper opposite-sign input pairs, one pair from each of the two upper levels, supply the two signs on the lowest level. All untouched coordinates are realizable by the fixed-coordinate rule. The removed strips are disjoint and their sizes divisible by three. This reduces a_i to r_i=a_i mod 3, preserving the goal up to the number of triples already placed.

## Tensor the residual board

Discard r_i=0 coordinates. If any r_i=1, hold all other coordinates fixed. In each fiber use the two nonzero signs at that coordinate as inputs to 0. Only the fiber with the other coordinates all zero cannot use its output: the global zero is excluded. Leave precisely the two nonzero vertices in that fiber unmatched. The residual board has size 2 mod 3, so this is optimal.

Now every surviving coordinate has r_i=2, hence has five symbols. Split the coordinates into pairs and possibly a singleton. For the first pair and each fixed tuple of other coordinates, use the oriented (2,2) corner from the [two-prime proof](https://github.com/eliottcassidy2000/math/commit/9bacd162a2ee58f34923a90031eb954596621afe): it tiles all 24 pair words except pair-zero using eight triples. Leave just the pair-zero slice and repeat on the remaining coordinate pairs. This never consumes the global zero. If no singleton remains, nothing remains except the excluded zero. If a singleton remains, its top opposite pair supplies either lower sign, leaving exactly one unmatched out of four. These deficits are respectively 0 and 1, exactly the residues of 5^d−1 mod 3. This proves sharpness, including when the initial residual support is empty.

The construction separates three ideas: the [fixed-support box](https://github.com/eliottcassidy2000/math/commit/65338dc8fb711e5d4be4e2e502106f2bf8d331ec) removes complete high blocks, the [atlas's valuation-strip transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/schur-index-two-valuation-strip-transfer.md) preserves orientation, and the [far-prime wheel product law](https://github.com/eliottcassidy2000/math/commit/fb7b9eb9e3119499bb378d93079ca203d03789d2) suggests fixing named untouched coordinates rather than multiplying scalar optima. The [replay](../04-computation/schur_tensor_independent_index_two_towers.js) checks all 363 residual vectors through dimension five; the argument above is dimension-free. This is a finite clock-packing result, not absolute descent.
