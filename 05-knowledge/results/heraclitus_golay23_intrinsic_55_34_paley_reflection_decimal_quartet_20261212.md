# An intrinsic 55|34 split of the binary Golay 89, and what survives the decimal quartet

Dec. 12, 2026. Joint session with the prime-89 workstream. Extends [the 23 Golay centroid fibers](heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md), [the reciprocal ternary syndrome model](gold_budget_golden_golay_20261019.md), and the archived [decimal quartet](decimal_prime_quartet_aliquot_circuit_20261209/README.md). These are exact dictionaries and obstruction tests, not a proof that prior finite objects of matching sizes are the same.

## The split and the converse

In each 89-syndrome centroid fiber, select the errors whose decoded support is a transitive triangle in Paley(23). There are **55**: a transitive triple has a unique source, which selects two of its eleven outneighbors; hence there are 23·binom(11,2) globally, divided uniformly among the 23 centers by translation. The other **34** are 22 cyclic triples, 11 pairs and one singleton. This is a canonical G_23-equivariant 55|34 split once the binary Golay support decoder is specified. Tournament reversal preserves it. No bijection preserving the structure of earlier Fibonacci wings is asserted.

Identify binary words with polynomials of degree ≤22. For ζ of order 23 in F_(2^11), the two syndrome maps are S_±(v)=Σv_i ζ^(±i), with cyclic kernels C_±. Since QR_23=⟨2⟩ and −1 is a nonsquare, square affine multipliers preserve the two kernels separately and nonsquares swap them, exactly the coset reversing all Paley arcs. The two distinct degree-eleven cyclotomic factors of Φ_23 exhaust it; a polynomial in both kernels is divisible by Φ_23 and hence gives precisely the binary repetition code.

Let d(z) be the unique weight-at-most-three S_+ leader, as in the previous exact decoder. On one syndrome module the converse is J(z)=S_−(d(z)). Its additivity defect on z,w is S_− of the carry d(z+w)+d(z)+d(w), which lies in C_+ and has weight at most nine. Thus the defect vanishes iff this carry is zero, because the nonzero repetition word has weight 23. Consequently J is linear on an F_2 subspace U iff d(U) is a linear code, all of whose words have weight at most three. A systematic generator of a dimension-r code has a word of weight at least r, so r≤3. Coordinate spans attain three.

There are exactly **37,191** dimension-three patches, in two types. Put a generator of d(U) in systematic form [I₃|A]. The sum of the three rows of A is zero (use the all-one message). Summing two rows has systematic weight two and therefore adds at most one other bit, so every row of A has weight ≤1. Either A=0, a span on three coordinates, or exactly two rows share a single unit column. The second type is the even-parity subcode on a named triple with one free distinct coordinate; the free coordinate is intrinsically unique. There are binom(23,3) choices of the triple in each case and 20 choices of extra coordinate in the second, giving 21·1771=37,191.

## The decimal and simple-group tests

The inherited relation 89≡−11 mod 100 also gives a unit with exact decimal return
```
ord_(10^k)(89) = 2^max(1,k−3) · 5^(k−1)   (k≥1).
```
Indeed v₂(89−1)=3 and v₂(89+1)=1, so the 2-power order is 2^max(0,k−3). Also 89≡−1 mod5 and v₅(89²−1)=1, so the 5-power order is 2·5^(k−1). Both follow by binomial lifting. No nontrivial group homomorphism from the binary Golay affine clock group G_23 (order 253=11·23) to (Z/10^k)^× exists: its image order would divide both 253 and 4·10^(k−1). Thus the decimal residue cannot be that clock in disguise at any precision.

Of p∈{101,103,107,109}, only PSL₂(109) can contain an element of order 11, by |PSL₂(p)|=p(p²−1)/2. It actually does: F_(109²)^× has a norm-one cyclic subgroup of order 110, realized by determinant-one multiplication on its two-dimensional F_109 vector space, and quotienting by ±I leaves order 55. This is the *nonsplit* projective torus. By contrast the Gaussian Pythagorean norm-one torus over F_p is formed in F_p[i], has order p−χ₄(p), and its four orders here are 100,104,108,108. None sees an order-11 clock. Thus the same p=109 supports the clock in one simple-group torus but not in the Pythagorean torus. Nor does the order argument produce a copy of all G_23: 23 does not divide |PSL₂(109)|. These comparisons type the marks rather than inferring an ordinal or Collatz theorem.
