# Opposite cubic moment curves cannot be repaired by bounded translates

For [Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192), the [finite-to-integer bridge](ramanujan_erdos1192_carry_equivalence_and_exact_parabola_coverage_20261212.md) makes it useful to cover F_p³ by three summands at energy O(p³). Opposite parabolas and one translation solve the corresponding quadratic model. **Proved here:** the analogous family formed by arbitrary translates of the two opposite cubic moment curves
```
C+ = {(t,t²,t³)},      C− = {(t,−t²,t³)}
```
cannot do this at order three. A bounded collection leaves a positive-density hole set even with all choices of signs and allowable repeated summands. Any full cover within this family needs Ω(p³(log p)²) square energy. This rules out a particular family, not all finite covers or the integer conjecture.

## An exact mixed fiber

Work over F_p, p>3. If (x,y,z) is a sum of two plus points with parameters u,w and one minus point with parameter v, put s=u+w, d=y−x². The first two equations determine v=x−s and uw=xs−(x²+y)/2. The third is
```
z=x³+(3/2)d s.
```
For d≠0 it fixes s. The two plus parameters exist exactly when the discriminant (s−2x)²+2d is a square, allowing zero. Multiplying by the square (3d/2)² gives the equivalent monic quadratic in z:
```
Q_M(z) = (z−x³−3xd)² + (9/2)d³ .
```
If d=0 the only third coordinate is z=x³ and it is realized, for instance by using one plus point at x and the other two points at zero. Thus the mixed image has exactly p²(p−1)/2+p sites: at fixed x and d≠0 the square-or-zero count is (p+χ(−2d))/2 by the elementary quadratic character sum, then sum over d. The two-minus case uses −y instead of y.

For a homogeneous plus sum use Newton identities on the three parameters. Their depressed cubic has coefficients −(y−x²/3)/2 and −(z−xy+2x³/9)/3. A split cubic has square discriminant, so membership implies that −3 times the monic quadratic
```
Q_H(z) = (z−xy+2x³/9)² − (1/6)(y−x²/3)³
```
is a square, allowing zero. The homogeneous minus case also replaces y with −y. We only use this necessary condition, not its converse. Translating a triple sum substitutes x−a,y−b,z−c for a suitable constant vector.

## All translated charts still leave a common hole

Fix K distinct translates of these two curves, with centers allowed to depend on p, and form their union U. There are at most J=binom(K+2,3) triple choices of curves with repetition, so at most J monic discriminant quadratics. Each is irreducible as a polynomial in z over F_p(x,y): its squared root separation is a nonzero scalar times the cube of a polynomial linear in y and thus has odd valuation at that irreducible divisor. If two monic quadratics are identical, their prefactors 1 or −3 have the same square class. Indeed a mixed and a homogeneous quadratic cannot coincide: the zero locus of the squared root separation has quadratic coefficient ±1 in x for the mixed form, and ±1/3 for the homogeneous form. Translations do not change it, and these sets of coefficients are disjoint in characteristic >3. Duplicate tests can therefore be discarded.

For all but O(J²p) choices of (x,y), the remaining specialized quadratics have no coincident roots, no common roots between two distinct polynomials, and all mixed d factors are nonzero. This is the finite-field polynomial zero bound applied to their discriminants, pairwise resultants, and the mixed d factors. They are nonzero polynomials of bounded degree uniformly in the translations, because of irreducibility and deduplication above.

At any such (x,y), demand χ(Q_i(z))=−χ(c_i) for every i, where c_i=1 or −3 is its prefactor. Expand the product of the J sign indicators, omitting the finitely many z at roots. Every nonempty subproduct is a squarefree polynomial of degree at most 2J, so [Weil's character-sum bound](https://doi.org/10.1073/pnas.34.5.204) supplies a uniform O(J√p) error after averaging the expansion. The number of z meeting all sign tests is at least p/2^J−O(J√p+J), and such z are outside 3U. In particular for bounded K the hole count is Ω_K(p³). The same argument works when J≤(1/2−ε)log₂p for any fixed ε>0 and p sufficiently large.

If 3U covers the whole group, it follows that K≥(3 log₂p)^(1/3)(1−o(1)). Any two distinct translates in the family intersect in at most two points: fix their equal first coordinate, and the second coordinate is then a quadratic or lower test; when it is identically zero the two translates either coincide or their third coordinates never agree. Taking just the first L≈(3 log₂p)^(1/3) distinct curves gives |U|≥Lp−2 binom(L,2). By Cauchy–Schwarz,
```
E₃(U) ≥ |U|⁶/p³ = Ω(p³(log p)²).
```
This is a lower bound on required energy for covers *within this translate family*. Each separate curve has critical energy O(p³), since Newton identities recover all three unordered parameters. It is covering, not the energy of a single curved piece, that fails to scale here.

An exact check enumerated all four sign mixes at primes 5,7,11,13,17,19, verified each necessary discriminant test and the mixed cardinality. The next model needs a way to make two charts induce opposite square requirements on the same branch divisor, or to avoid quadratic/discriminant tests altogether; offsets alone cannot do it here.
