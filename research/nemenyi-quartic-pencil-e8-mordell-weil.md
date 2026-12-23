# The quartic magic board realizes the E8 Mordell–Weil lattice

Follow-up to [the nine-point cubic pencil](nemenyi-quartic-moment-boards-elliptic-pencil.md). For the explicit rational Householder board there are twelve simple singular-fiber parameters and the generic elliptic curve over Q(t) has rank exactly eight; the eight exceptional sections plus one line section generate its E8 lattice. This is a function-field rank theorem for this pencil, not a rank claim for a particular specialization or BSD.

## Discriminant certificate

Use the rational cubic basis selected by fixing (A²B,A³) coefficients respectively to (1,0) and (0,1). Its reductions mod101 in the previous monomial order are
f=(74,4,34,0,50,97,0,71,1,0),
g=(65,69,68,0,44,99,4,93,0,1).
The pencil is f+t g. The ternary cubic discriminant has degree twelve in its coefficients (the resultant of three quadratic partial derivatives, degree four in each set of coefficients). Away from characteristics 2 and 3 the discriminant is the reduced irreducible singular-cubic hypersurface; its simple zeros along a smooth pencil correspond to irreducible nodal members. See Vakil's [rational elliptic fibration treatment](https://math.stanford.edu/~vakil/files/mathann.pdf) and Schütt–Shioda's [Elliptic Surfaces](https://arxiv.org/abs/0907.0298).

For the modular pencil compute the 18×15 degree-four Jacobian matrix as in the prior note, now linear in t. Three 15-row determinants, omitting (zero-based) row triples (0,1,6), (0,1,7), (0,2,6), have gcd
```
D(t) = 80+18t+42t²+80t³+4t⁴+29t⁵+55t⁶
       +13t⁷+85t⁸+65t⁹+45t¹⁰+27t¹¹+t¹²  (mod 101).
```
The determinants all have degree fifteen, their leading coefficients respectively 28,47,16; the first of these is nonzero so the infinity fiber g is smooth. Their gcd is squarefree: gcd(D,D')=1. The universal discriminant divides every full-rank minor because all minors vanish at every singular cubic, and the universal discriminant is reduced and irreducible. After specialization it has degree twelve (smooth infinity), so it is this monic gcd. Thus the reduction has twelve distinct discriminant roots over the algebraic closure, none at infinity. Squarefreeness of the characteristic-zero degree-twelve discriminant follows by reduction mod101. All twelve singular fibers of the rational pencil are type I1.

Replay: use the monomial and Jacobian-bank code of the previous note. To evaluate each minor at t=0,...,15, form the f+t g bank and compute its determinant by modular Gaussian elimination. Interpolate the resulting sixteen values over F101 and take monic gcd. The sequential gcd after two minors is
```
40,19,78,38,54,95,73,55,36,94,2,21,11,65,1
```
in ascending coefficient order; adding the third gives D above. Euclidean gcd with its derivative gives one.

## Rank and generators

Blow up the nine rational transverse basepoints of the pencil. The resulting rational elliptic surface has Picard rank ten; take the exceptional divisor of O as zero section. All singular fibers are irreducible, so Shioda–Tate gives geometric generic rank 10−2=8. The other eight exceptional divisors are rational, pairwise disjoint sections and disjoint from O. Their height pairing is the 8×8 matrix I+J (diagonal two, off-diagonal one), using χ=1 and no fiber correction. Its determinant is nine; thus they are independent and give rank eight over Q(t), not merely over the algebraic closure.

The full lattice over the algebraic closure is E8 by unimodularity of the blowup lattice and the standard rational elliptic surface height formula; equivalently see Schütt–Shioda. The eight marked sections generate its A8 sublattice of index three. To see the additional generator rationally, choose a line through any two nonzero-section basepoints i,j. No third basepoint can be on that line: otherwise every member's residual intersection with the line consists of these three basepoints, so restriction of the two cubic forms to that line is proportional and some member contains it, contradicting irreducibility of all singular fibers. Hence its strict transform H−E_i−E_j has fiber degree one and is a rational section. It is disjoint from O and has height two. Its height inner products with the eight marked sections are zero for i,j and one elsewhere. Since (I+J)^{-1}=I−J/9, its coordinates in their basis are −2/3 at i,j and +1/3 at the other six. It generates the order-three coset and hence the entire E8 lattice. No torsion survives because a nonzero section has height at least two in the absence of reducible fibers.

Three archive bridges: [March tournament E8/Leech forbidden H=7,21](https://github.com/eliottcassidy2000/math/commit/7207e482906555e51f7315f95ef5b63c5349bb62), [October A8³ Leech cusp swap](https://github.com/eliottcassidy2000/math/commit/eb1e0e8afd4d855c8b77d64cb96725d877bf2b03), [Paley rotational flip distance lattice lane](https://github.com/eliottcassidy2000/math/commit/f804c3e24dcb03116aa9d657312f14d21d4e61f4). The index-three A8→E8 completion is intrinsic to the geometric quartic carrier; it is not a numerological identification.
