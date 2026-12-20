# All odd dihedral rotations: square the cross-ratio, then combine the missing Fourier marks

[Euler's ternary prime-power argument](https://github.com/eliottcassidy2000/math/blob/d20addf54a1716c9a498ee0bf01c99da5e5bd657/research/euler-bsd-dihedral-ternary-cross-ratio-trace-filter.md) excludes four bad reflection pencils in the prime-power setting. Here the same three-reflection ceiling holds for **every odd rotation order m**, including mixed-prime m whose action on the point can have no single primitive Fourier mode. The short cross-ratio argument works for every odd cyclotomic order; a commuting affine cube then couples the separate modes.

Let P=(x,y) be on a short Weierstrass cubic over Q and generate a dihedral Galois field K of order 2m, m odd. Write r for the rotation and s_a=r^a s for reflections. Each pencil of relative degree two supplies its own reflection. We show that four such pencils cannot exist. A relative-degree-three pencil, if any, is unique, since the rotation group contains the unique subgroup of order three. Thus when 3 does not divide m, or the elliptic trace is nonzero, four directions always suffice. In the remaining case five suffice. No claim is made that these bounds are sharp in each degree.

## Odd-order cross-ratios are never rational

Take four distinct complex roots a,b,c,d of an odd order n. If their cross-ratio were rational, the cyclotomic automorphism sending each root to its square would leave it fixed. Squaring differences multiplies that cross-ratio by
```
(a+c)(b+d) / ((a+d)(b+c)).
```
No denominator vanishes at odd order. This ratio cannot equal one, since the difference of its numerator and denominator is (a−b)(d−c), nonzero. This proves the obstruction without any sparsity or prime-power assumption.

## Four labelled reflections would make a commuting cube

Use the tensor Fourier test of the [dihedral pencil note](https://github.com/eliottcassidy2000/math/blob/392d20fb1938beb5c8b80cc1259c5300bfdec205/research/bsd-degree-twice-prime-dihedral-pencil-cross-ratio.md). Denote the four rational pencil rows by d_i and their reflection exponents by a_i. On a nonzero rotation component of order n|m, project the two point coordinates and the two s-transformed coordinates to scalar rows U,V. The fixed equations say d_i·U=ζ^(j a_i) d_i·V, with a primitive order-n effective phase. Choose a functional with U nonzero. If U,V were independent, the linear fractional map would give four distinct phases and a rational cross-ratio, impossible by squaring. Otherwise U=kV for some scalar k, or V=0. The V=0 case with U≠0 cannot satisfy the equations for two distinct rows. Hence all but at most one phase agree (only one direction can annihilate V). If there is an outlier i, the actual vector Fourier component of P lies along ker(d_i): this follows from the same argument applied to *every* scalar functional on the eigenspace. More explicitly, any functional with U nonzero must have its majority phase k and vanish in direction d_i; functionals with U zero already do.

For every full prime power p^e dividing m there is at least one active Fourier component whose order is divisible by p^e. Otherwise the nonidentity rotation r^(m/p) fixes both coordinates, impossible. This gives a unique majority exponent modulo each p^e, and CRT glues them into a single a_* modulo m. At every active order n|m its own majority exponent agrees with a_* modulo n: compare the majorities of the four labels after reduction to each prime power dividing n. Thus on every active mode all but at most one of the rotations R_i=r^(a_i−a_*) act trivially, and when i is the outlier the corresponding point component lies in the rational line ker(d_i).

It follows after adding the components that (R_i−1)P lies in ker(d_i), and that (R_i−1)(R_j−1)P=0 for different i,j. Since the a_i are distinct, at most one R_i is the identity; all the others move the generating point. Choose three of them. They commute, and their eight products give an affine cube with edge vectors in three distinct rational directions. The signed third difference of y²−x³−Ax−B forces one direction vertical, and the vertical mixed second differences force the other two horizontal, exactly as in the [cubic box obstruction](https://github.com/eliottcassidy2000/math/blob/76a4b678b74bf1b8c829247998279afcb1b1cabc/research/bsd-primitive-pencil-commuting-cubic-box.md). That is impossible. The reduction never assumes a primitive-order component for all of m.

## What carries across the earlier work

* [Named common sector and double cosets](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): this glues the actual reflection labels across each prime-power lane. No product of unlabeled or marginal counts recovers those missing directions.
* [Group-law trace filter](https://github.com/eliottcassidy2000/math/blob/27c001779f97f3fb6eafd53ff981000114a4c763/research/euler-bsd-cyclic-cubic-unique-exceptional-pencil.md): a triple fibre is a full line section and hence has zero trace. This removes the only possible nonreflection exception if the trace is nonzero.
* [Dyadic harmonic center](https://github.com/eliottcassidy2000/math/blob/30d41e427f3b6f0116324e2edfc5efa5a1704295/research/bsd-dihedral-two-power-pencil-harmonic-center.md): squaring fails as a cyclotomic automorphism at even order, where the antipodal mode and the affine center replace it.

This result chooses a primitive direction. It does not establish the same-point kernel-to-sector estimate in the arithmetic proof.
