# Quartic palette classes are a trace-zero cross-ratio line

Follow the [two-relator Pfaffian threshold](https://github.com/eliottcassidy2000/math/blob/e7a0fe793998611c88f445bc6a84540eb1f14688/research/shannon-palette-twins-two-relator-pfaffian-pencil-threshold.md). This derives an exact moduli coordinate and a worst-case read price; it is a finite group calculation.

## The projective cross-ratio of the four Frobenius points

Let p be odd and t∈F_(p^4) have degree four over F_p. Set a=t,b=t^p,c=t^(p²),d=t^(p³) and keep their cyclic order. Define
```
λ=((a−c)(b−d))/((a−d)(b−c)),  u=1−2/λ.
```
All four points are distinct, so λ is neither 0 nor 1 and is finite. Frobenius cyclically shifts the quadruple, giving λ^p=λ/(λ−1), hence u^p=−u. Thus u lies on the one-dimensional trace-zero line in F_(p²).

The cross-ratio is invariant under PGL₂(F_p). It is also complete on ordered degree-four points: if two such quadruples have equal cross-ratio, the unique projective map carrying the first three points to their counterparts carries the fourth too. Its Frobenius conjugate agrees on three points by cyclicity, so the map is defined over F_p (normalize a nonzero coefficient to 1). Consequently u separates the PGL₂ orbits. There are p^4−p² degree-four points and PGL₂(F_p) has order p(p²−1); the action is free, since a nonidentity fractional-linear transformation has a fixed-point equation of degree at most two. There are exactly p orbits, hence the injective u map onto the p-element trace-zero line is bijective.

For a quartic root *set* rather than a cyclic starting point, Frobenius changes u to −u. Therefore the joint PGL₂/Frobenius orbits are parametrized exactly by
```
u² ∈ {0} ∪ {nonsquares in F_p^*}.
```
Indeed nonzero trace-zero u satisfies u^(p−1)=−1, so u² is nonsquare in F_p. There are (p+1)/2 classes, including just one with u=0, equivalently λ=2. The other classes are pairs of ordered orbits.

## Group moduli and exact orbit sizes

Let G_T be the class-two palette construction with X=F_p^D, 4|D, T composed of identical irreducible quartic companion blocks. Its commutator pencil's degenerate parameters are the four conjugate eigenvalues, seen projectively. Any abstract group isomorphism induces linear maps on center and central quotient and necessarily gives a projective equivalence of this root set. Conversely if T'=(aI+bT)(cI+eT)^(-1) up to similarity, let C=cI+eT. Transform each first coordinate x in X⊕X* to Cx, leaving its dual f unchanged. The two pairings for T' then become c b0+e b1 and a b0+b b1 of the original T. This invertible center change and vector transformation gives a group isomorphism. Similarity is harmless after the paired dual basis change. Thus exactly (p+1)/2 groups occur at the fixed D in this specific quartic family.

Among the monic irreducible quartics, the harmonic (u=0) class has p(p²−1)/4 polynomials; each other class has p(p²−1)/2. This is the orbit count divided by the four choices of root.

## Sharp probability-oracle budget at eight generators

Restrict a probe to two central commutator-product relators on at most eight named generators; let its exact pass probability be observable. Every probe either is constant across all the quartic classes, or singles out exactly one class. To see this, use the Fourier pencil formula from the preceding proof. For generic pencil rank ≤6 the detecting Pfaffians have degree≤3, so all independent-coefficient Fourier terms agree across classes. For generic rank eight the degree-four Pfaffian is either irreducible (with one quartic root orbit) or has no degree-four root. The irreducible case has simple roots, and rank there is exactly six: if the rank were ≤4 every principal six-Pfaffian would vanish, forcing the derivative of the full Pfaffian to vanish too.

For the singled-out class the increment above the common baseline is
```
p^(−4)(p−1)j (p^(−6D)−p^(−8D)),
j=4 if u=0, j=2 otherwise.
```
Indeed the PGL₂ action at degree four is free, each projective transformation has p−1 GL₂ lifts, and precisely j roots lie in the *ordered* orbit of the selected t. Every class has a selecting probe, using the companion Pfaffian of a representative quartic. Therefore identifying an unknown class using exact probabilities takes precisely (p−1)/2 such probes in worst case, adaptively or not: the all-negative path can exclude only one class per test. This is an oracle result, not a sample-complexity result for estimating extremely small probability increments.

## Replay

Enumerated each monic irreducible quartic over p=3,5,7,11,13, testing divisibility by all monic polynomials of degrees one and two. Computed a,b,c,d in F_p[T]/(f), λ=N/D' in cross-ratio coordinates, then found the scalar u² by comparing (N−2D')² against kN². No failures:
```
p    number of classes    harmonic size    each other size
3      2                    6                 12
5      3                   30                 60
7      4                   84                168
11     6                  330                660
13     7                  546               1092
```
All nonzero keys were precisely the nonsquares. This gives a literal projective-line dictionary for the arithmetic information behind these palette aliases. It does not classify arbitrary groups of order p^(2D+2), settle a prime problem, or construct global absolute-shtuka descent.
