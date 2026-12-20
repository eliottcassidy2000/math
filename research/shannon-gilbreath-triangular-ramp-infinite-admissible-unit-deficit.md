# A triangular-ramp family gives unbounded admissible endpoint scores

Extend [Hadamard's depth-13 ramp](https://github.com/eliottcassidy2000/math/blob/1de80c2ce3500c01203315fc362706c20e51a673/research/hadamard-gilbreath-unit-deficit-prime-admissible-depth-thirteen.md). At every depth n=2^(s+1)−1, s≥2, there is an **all-prime-admissible** positive half-gap template of cap H with apex H−2 and smaller endpoint distance (n−3)/2. Its sides are the triangular-number staircases. This proves unbounded scores in the admissible-template model as the cap varies, not actual consecutive-prime realization.

Set L=2^s−1, R=2^s−2 and use the half-gap word
```
L,L−1,…,1, H,H−1,H, 1,2,…,R.
```
Choose H divisible by all odd primes ≤n+2, and take H>2L (multiplying the primorial by a constant is harmless). The gap word has n+1 terms. The smaller endpoint distance to {0,H} is R=(n−3)/2.

## Lucas test for the apex

The first difference row consists of ones except at two sites L−1 and L+2 (zero-based), where it is H−1. Subtracting one from this whole row does not change its next difference. This leaves a binary board with cap H−2 and two marked ones. Its depth-(n−1) XOR is precisely the XOR of the Lucas bits at L−1 and L+2 in row n−1. Here n−1=2^(s+1)−2 has all low bits one except bit zero. The index L−1 is even and fits its bitmask, while L+2 is odd and fails. Thus the original apex is H−2.

## One local quadratic count works for every ramp length

Use full gaps (twice the word), and mark position 0 immediately before the first H. The left offsets are −j(j+1) for 0≤j≤L. The right offsets are 6H−2+j(j+1) for 0≤j≤R. The two inner offsets are 2H and 4H−2.

At any odd prime p≤n+2, H=0 mod p, so the inner offsets are already in the left or right supports (0 and −2). To find one residue y absent from both ramps, it suffices that 1−4y and 9+4y are both **nonzero nonsquares** modulo p. Indeed 1−4[−j(j+1)]=(2j+1)^2, and 9+4[−2+j(j+1)]=(2j+1)^2. The two proposed nonsquares sum to 10.

For p≠5, if χ is the quadratic character, the number of pairs of nonzero nonsquares summing to 10 is exactly
```
[p−2 + 2χ(10) − χ(−1)]/4.
```
Expand the two indicators (1−χ)/2 excluding 0 and 10; the product character sum is −χ(−1) by completing the square. The expression is positive for p≥7, and equals one at p=3. At p=5 choose any nonzero nonsquare a and −a, since −1 is a square there. Thus every tested odd prime misses a residue. The offsets are all even so 2 misses the odd class, and any prime greater than n+2 misses a residue by cardinality. This proves full admissibility, independently of L and R except through the choice of H.

At fixed depth this can be made into a conditional consecutive-prime template by the usual CRT guards for the finite intervening offsets and Dickson's conjecture; the proof does not assert such a start exists. For clarity, the unit deficit is measured relative to the top positive-depth height H−1; the apex itself is two below the raw cap.

Archive lenses: [triangular and Gaussian–Farey coordinates](https://github.com/eliottcassidy2000/math/blob/5c11248f3481e8c17027a2a070953d6df2c995b1/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md) suggest squaring the two signed staircase coordinates; [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) separate the two marked high cells from the many initial gaps; and [compatible Kummer signs](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33) motivate keeping the two nonsquare tests on a single residue rather than multiplying their marginals.
