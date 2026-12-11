# Three marked cuff depths give an exact hexagonal height lattice

2026-12-11. A same-frame integral test for the [three-cuff Legendre comparison](kaczynski_three_cuff_legendre_roth_marked_height_tests_20261211.md) and [marked height bounds](https://github.com/eliottcassidy2000/math/commit/f327ecb1f7d2d5fcb6b1679962f89228db1b2786). The lattice is an explicit test case for the absolute-shtuka program, not a proposed solution of abc, effective Roth or the remaining analytic gluing.

Let a,b,c be pairwise coprime positive integers specifying marked prime-power depth on the three cuffs A,B,C with A+B=C. The single integral frame is
```
L(a,b,c) = {(A,B) in Z² : a|A, b|B, c|(A+B)}.
```
Its index and determinant are exactly abc. Use the real height H(A,B)=max(|A|,|B|,|A+B|). Then any two linearly independent integral lifts v,v' in this **same** lattice satisfy
```
H(v) H(v') ≥ |det(v,v')| ≥ abc.
```
So all marked lifts strictly below sqrt(abc) lie in at most one rational line. For primitive pairs, that leaves only a sign pair at most. If λ_1, λ_2 are the successive minima in the same height norm, then
```
abc ≤ λ_1 λ_2 ≤ 4abc/3.
```
The lower part is exact in this lattice class (take a=b=1, v=(1,−1), v'=(0,c)). This lower example concerns the lattice minima, not exact primitive nonzero cuff triples.

## Derivation

The three divisibility constraints are independent by CRT; their additive quotient is the product of cyclic groups of orders a,b,c. The kernel therefore has the claimed index. The normalized real unit ball is the hexagon with vertices (1,0),(1,−1),(0,−1),(−1,0),(−1,1),(0,1), of area 3. The determinant bound of one on two vectors in this hexagon follows by bilinearity and checking its six vertices. For vectors in L a nonzero determinant is a multiple of its index. This proves the sharp same-frame lower bound; Minkowski's second theorem in dimension two with area 3 gives the upper bound. It is the product of two minima that is controlled automatically, not the short marked lift or the largest minimum separately.

## Exact depths and primitive lifts in a fixed marked lattice

Require, at each prime p|abc, that the assigned cuff have *exactly* its specified valuation and the other two cuffs be units; at every unmarked prime require only that A and B are not both divisible by p. Thus the lattice depth is not read merely as support. For fixed a,b,c, the number of oriented nonzero primitive lifts of H≤T satisfying these exact conditions is
```
(3T²/(abc)) · product_(p|abc)(1−1/p)² · product_(p∤abc)(1−1/p²)
 + O_(a,b,c)(T log(2T)).
```
At p|a, integral local coordinates on L are (A/p^e,B) and both must be units; similarly at p|b. At p|c use ((A+B)/p^e,A). Each unit-pair condition has relative density (1−1/p)² and is a union of cosets modulo pL locally. They combine into a fixed congruence subset of L by the Chinese remainder theorem. Away from these primes, primitivity is enforced by ordinary Möbius inversion on common divisors coprime to abc. Counting lattice points in scaled hexagons with those fixed cosets gives the area main term and a boundary error O(T/d+1) per common divisor d, summed through O(T), plus the convergent main-term tail. The three zero cuff lines affect at most O(T) points (or finitely many primitive points).

The formula retains exact local multiplicity and the infinity norm in the same object. But its error is fixed-mark and the determinant bound depends on the full prime powers, not merely their radicals. Neither gives the uniform arithmetic height inequality that an absolute comparison would need for abc or an effective approximation theorem.
