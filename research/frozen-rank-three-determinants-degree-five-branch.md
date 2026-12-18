# A degree-optimal, single-ramified-prime rank-three determinant obstruction

Apply [the rank-three all-positive determinant gates](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4cae2869c02fe3cb34ed6925f70b8152a6a8a3f1/sources/frozen-determinants-rank-three-intersective-obstruction.md) to
```
F(t)=(t³−t−1)(t²+23).
```
This substitutes a degree-five, one-ramified-prime arithmetic input for the earlier degree-six three-quadratic input. The degree-five minimum is the known univariate [Berend–Bilu threshold](https://www.bgu.ac.il/en/researcher/daniel-berend/publications/350603262/), not a rank or gate-count lower bound. The advantage here is that the only ramified prime is 23 and all other odd primes have a two-way Frobenius test for the active branch. Every finite-place input can itself be a unit.

**Exact local roots.** Write f(t)=t³−t−1, of discriminant −23. At an odd p other than 23, if f has a root mod p it is simple and lifts, with unit input as f(0)=−1. Otherwise f is irreducible modulo p, so Frobenius permutes the three roots cyclically. It therefore fixes their Vandermonde product, whose square is −23. This gives a nonzero root of t²+23 modulo p, hence a unit root in Z_p. More invariantly, away from 2 and 23, on an odd Frobenius class use the cubic (transposition fixes a root), on an even class use the quadratic. The compositum is just the cubic splitting field because the quadratic field is its sign subfield; by the discriminant criterion it is unramified away from 23. At 2, −23≡1 mod 8 is a square in Z_2; at 23 choose the simple cubic residue t=3 (f(3)=23, f'(3)=26). Over the reals take the positive cubic root between 1 and 2. There is no rational root, because the only possible rational roots of the monic cubic are ±1 and the quadratic is positive on R.

For any prescribed level M one can choose a common marked chart from exact lifts at its prime-power factors. The gate wires store integer polynomials in t, so CRT applies to the marked input and induces the same chart in every polynomial wire. The named determinant signs are all +1. One explicit arithmetic chain uses multiplication and constant shifts only:
```
s=t*t; u=s−1; v=t*u; w=v−1; q=s+23; z=w*q; require z=0.
```
The primitive linear constant tests and rank-three multiplication gates preserve the same marked variables. There is no global solution over Q even without the mark.

**Elementary degree explanation.** For an irreducible polynomial of degree d>1, its transitive Galois action has an element fixing no root: average fixed-point count is 1, while the identity fixes d>1. Chebotarev supplies an unramified prime without a root. Among reducible polynomials of degree at most 4 with no rational linear factor, the only remaining case is two irreducible quadratics, with repeated factors allowed. If their quadratic fields coincide, the nonidentity automorphism obstructs both. If different, the biquadratic compositum has an element acting nontrivially on both, again giving a prime with no root. Hence degree at least five. This comparison is a lattice-model example, not a bound on genuine marked absolute-shtuka sections. 
