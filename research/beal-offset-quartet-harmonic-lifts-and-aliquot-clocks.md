# Offset quartet: harmonic shadows, odd-table seams, and aliquot clocks

## 1. Four consecutive odd labels are never globally harmonic

In the stated order (p−2,p+2;p,p+4), the cross ratio is −1/3, independently of p. This is the same invariant marked by the [sphere archive's blowup directions](../05-knowledge/results/harmonic_sphere_corner_tetrahedron_20261207/README.md), but not the same value: the two cancellation directions plus the two axes there form a harmonic tuple.

For the elliptic double cover branched at the four offsets, [the Legendre j formula](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=67) gives
  j = 16·13³/9 = 35152/9,
  j−1728 = 140²/9.
At good primes ℓ (ℓ≠2,3), this quartet is harmonic exactly at 5 and 7, and equianharmonic exactly at 13. These are all good-prime jumps from the generic Klein four permutation group: D8 at 5,7, A4 at 13 (D8 means order eight). All four points are rational over F_ℓ, so each cross-ratio-preserving permutation is realized by a projectivity over that field.

The extra symmetries disappear at the very next digit, even though j≡1728 mod 25 and 49, and j≡0 mod 13³. For direct verification the six anharmonic values are (−1/3,4/3,−3,3/4,1/4,4); reduced mod 25,49,169 the lists are respectively (8,18,22,7,19,4), (16,34,46,13,37,4), and (56,114,166,43,127,4), with all entries distinct. Thus a coarse elliptic invariant can retain a special value after its extra *marked* symmetries have disappeared. This is the four-point counterpart of the seminar's [six-flag mod-25 calculation](https://github.com/eliottcassidy2000/math/blob/678b19680c14cadaef59352f62a94eee0ac9c8c2/research/beal-six-flags-level-five-stabilizer-and-lift.md), not the same family.

## 2. Odd multiplication tables retain a single possible CRT seam

Normalize the offsets affinely to (−1,1,0,2) by subtracting p and dividing by 2. On any odd modulus, 2 is a unit; the only possible collision of distinct flags is through the difference 3. At ℓ=3 the outer endpoints coincide, sending the homogeneous cross ratio [−1:3] to the defined pole [1:0], not to the undefined pair [0:0]. Reducing the *raw* integer marks at 2 forgets all distinctions; subtracting the common position and dividing by 2 first retains a 2+2 split.

If the four odd numbers are themselves table sizes (p odd, p≥5), only the outer sizes can have a nontrivial gcd: gcd(p−2,p+4)=gcd(p−2,6), equal to 3 when p≡2 mod3 and 1 otherwise. Every other pair is coprime. Thus solving for a common integer across four arbitrary table residues needs exactly one compatibility test, equality mod3 in that outer pair when it exists. Reading an odd-table Collatz step h↦3h/4 requires no denominator repair. It is invertible on the 3-free components, but kills one 3-adic digit per step on 3-primary components; one cannot reverse globally on the basis of the projective pole alone.

## 3. Aliquot realizes the order-36 group, but cannot explain 13/20 from that group

The [fixed-core aliquot receipt](heraclitus_aliquot_different_prime_towers_sharp_three_joins.md) gives s(q^(a+1)u)=q·s(q^a u)+σ(u) for a≥0, q∤u. If h_a=s(q^a u)+σ(u)/(q−1), then h_(a+1)=q h_a. For q=3, the moving rescaling 4^(−a)h_a makes the multiplier exactly 3/4 on any odd table. The scale is part of the coordinate: this is not equality of unmarked aliquot and Collatz orbits.

There is a second bridge using q=7, u=1. The register R_a=(7^a−1)/6 satisfies R_(a+1)=7R_a+1 and v₃(R_a−R_b)=v₃(a−b) for a≠b, by lifting the exponent in 7^|a−b|−1. Hence the exponent is a reversible address mod 3^r, and two independent copies give two translations in (Z/3^r)^2. Add the independently specified quarter-turn (a,b)↦(b,−a). The resulting permutation group is (Z/3^r)^2 ⋊ C4. At r=1 it is exactly the abstract group of order 36 in the [Beal cover calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/e16bab78b0f7f8b79c9792abb5c4ccf1afaf2e04/concepts/guarded-computation/beal-twelve-sheet-cover-jacobian-and-equation-numbers.md), not a claim that the cover equals an aliquot graph. At r=2 the group has order 324 and the reduction to order 36 does not split: every lift of a nonzero order-three translation is a translation of order nine.

This group cannot act on four marks with any of its translations visible. Any homomorphism to S4 has kernel on C3² invariant under the quarter-turn. That turn is irreducible on F3² (X²+1 has no root), so the kernel is either zero or everything; zero is impossible since 9 does not divide 24. In particular the A4 jump at 13 in the quartet is not the cubic clock of the Beal cover acting on those marks.

Finally, §4.2 of the [paper](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf) obtains 13/20 from 1/2+(3/4)(1−4/5). No uniform subset of the 36 states, or of any of the pure 3-adic groups above, can have that proportion: their orders have no factor 5. One can add a genuinely independent fifths clock in an aliquot example: q=61,u=1 gives R_a≡a mod20, with a full period of 20, and hence supports the disjoint counts 10 and 3. The count 3 still needs a specified window; this demonstrates the missing denominator, not a new derivation of the paper's analytic frequency or reason for the numerator 13.
