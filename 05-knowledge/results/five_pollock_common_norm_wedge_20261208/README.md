# A shared Gaussian repair for all five Pollock families

This extends the [signed eighth wedge, curvature and Clebsch note](../wedge_curvature_pollock_clebsch_20261208/README.md).
The new exact result is a synchronized **positive five-summand sector**
for all five sequences. It identifies what symmetry geometry preserves,
and proves a limit on any finite bank of such fixed two-coordinate charts.
It does not settle the remaining global Pollock statements, the Gauss
circle problem, or the existence of another Fermat prime.

## 1. Square flat geometry: the five repair scales

Use the ordinary nonnegative-index figurate cubics, and let \(D_P(C)\)
be the second derivative of \(P\) at the integer center \(C\):

| Family | \(P(n)\) | \(D_P(C)\) |
|---|---|---|
| Tetrahedral | \(n(n+1)(n+2)/6\) | \(C+1\) |
| Cubes | \(n^3\) | \(6C\) |
| Octahedral | \(n(2n^2+1)/3\) | \(4C\) |
| Icosahedral | \(n(5n^2-5n+2)/2\) | \(15C-5\) |
| Dodecahedral | \(n(9n^2-9n+2)/2\) | \(27C-9\) |

Four paired indices and a center give exactly
\[
P(C-u)+P(C+u)+P(C-v)+P(C+v)+P(C)
=5P(C)+D_P(C)(u^2+v^2).
\]
In the icosahedral versus dodecahedral charts there is a genuine
obstruction to making these coefficients agree with a scalar rescaling
of the deviation coordinates: their 3-adic leading units are 1 and 2.
Indeed \(D_I(C)\equiv1\bmod3\), and \(D_D(C)/9\equiv2\bmod3\).
Multiplying either scale by an integer square cannot change its
leading unit modulo 3.

Instead multiply **the Gaussian coordinate** by \(3(1+i)\):
\[
(u,v)\mapsto(3(u+v),\,3(u-v)).
\]
(The displayed choice conjugates one output, which does not change the
norm.) Its norm multiplier is 18. It is the smallest possible integer
Gaussian norm multiplier carrying any icosahedral scale to any
dodecahedral scale. Indeed \(v_3\) has to be exactly 2; since 3 is inert,
both integer coordinate multipliers are divisible by 3. After that factor
9 is removed, the norm must be 2 mod 3. The least positive norm with
this property is 2, attained by \(1+i\).

For odd \(c\) set \(L=90(3c-1)\). Choose centers in the order of the table
\[
(C_T,C_{\rm cube},C_O,C_I,C_D)=(L-1,\ L/6,\ L/4,\ c,\ 10c-3).
\]
All but the icosahedral scale are \(L\); the icosahedral scale is \(L/18\).
Use the transformed coordinates at \(C_I\), and the original coordinates
at the other centers. At the five different absolute baselines
\(5P(C_P)\) the **same absolute increment** \(L(u^2+v^2)\) is attained
with five positive terms whenever \(c>3\sqrt{2(u^2+v^2)}\).
Positivity is a real bound: the largest possible transformed deviation
is no greater than \(3\sqrt{2(u^2+v^2)}\), and the other centers are larger.

Conversely for an **odd** normalized increment \(N\), the exact
icosahedral condition is \(U^2+V^2=18N\). Modulo 3 both \(U,V\)
must vanish; after dividing by 9, both resulting coordinates are odd
(sum of squares \(2\bmod4\)). Thus the inverse
\((u,v)=((U+V)/6,(U-V)/6)\) is integral without an extra assumption.
For \(c>3\sqrt{2N}\), this is a bijection of the ordered signed norm
addresses; sign and exchange also permute the corresponding unordered
pairs, so it induces a bijection of their wedge classes. Primitivity is
read **after** the inverse (primitive Gaussian addresses on the
icosahedral side have gcd 3, not 1).

## 2. What the circle does and doesn't prove about the Fermat ladder

For \(N=F_j=2^{2^j}+1\), \(j\ge1\), every prime factor is \(1\bmod4\)
by the order of 2. The [previous Gaussian proof](../wedge_curvature_pollock_clebsch_20261208/README.md)
assigns each full prime-power factor to one conjugate Gaussian prime
and yields \(2^{\omega(F_j)-1}\) primitive open-wedge representations.
A Fermat number is not a proper prime power, so having a second such
address is equivalent to compositeness. By the synchronized decoder
this is **one equivalent second-witness test in all five symmetric
positive sectors**, not five independent arguments.

The sixth rung, \(F_5\), really has both \((1,65536)\) and
\((20449,62264)\): their square sums are \(4294967297\). They give
five pairs of positive figurate witnesses with the same increment
using \(c=300001\). This verifies the known compositeness of \(F_5\).
It does not rule out a sixth prime at a later rung. [Factorization source](https://maths-people.anu.edu.au/brent/pd/rpb161.pdf).

For a disk count \(A(X)=\#\{(x,y)\in\mathbb Z^2:x^2+y^2\le X\}\),
the answer at one radius is a discrete derivative, \(A(N)-A(N-1)\).
A bound on \(A(X)-\pi X\), even at the expected \(X^{1/4+\varepsilon}\)
scale, is too coarse without stronger *correlations at adjacent X*
to certify a second orbit of eight on one prescribed shell. This is
the distinction between the [Gauss circle discrepancy](https://arxiv.org/abs/2610.21730)
and the radius-by-radius witness problem. Also the axis and diagonal
walls of an eighth-wedge disk each contribute on the \(\sqrt X\)
scale; dropping them before subtracting changes the problem.

## 3. Triangular and hexagonal flat geometry: a real second chart

Unequal centers produce the form \(u^2+3v^2\) for the tetrahedral,
cube, and octahedral families. Take a first center \(C\); the second
centers \(3C+2,3C,3C\), respectively, have three times the first repair
scale. Two centered pairs therefore give \(D_P(C)(u^2+3v^2)\)
over a different baseline. The form is an Eisenstein norm:
\(x^2-xy+y^2\) at \((x,y)=(u+v,2v)\).
For odd norms there is no loss in requiring y even: a nonzero class
modulo 2 in the Eisenstein ring is carried to 1 by multiplication by
a unit. This is the triangular lattice (with a hexagonal Voronoi
cell), not a third independent binary quadratic norm.

On the icosahedral and dodecahedral side, **no** two-independent-pair
quadratic chart can be rationally similar to the Eisenstein norm.
The determinants \(D_P(C_1)D_P(C_2)\) have even 3-adic valuation in
both families. The Eisenstein determinant is \(3/4\), of odd valuation.
A rational substitution changes the determinant by a square, and a
common rational scaling in dimension two does the same.
So those two families need a different operation if a hexagonal
chart is the goal.

### Even a finite bank of fixed flat charts cannot prove universal coverage

Fix finitely many actual baselines \(B_i\), and any integral positive
definite binary quadratic forms \(Q_i\) (not only the two norms above).
For each \(i\) pick a different odd prime \(p_i\), avoiding the form
coefficients' bad primes, at which \(Q_i\) is anisotropic. Such primes
exist: take \(p_i\equiv-1\) modulo the conductor of the quadratic
character of its negative discriminant, and use Dirichlet. At such a
prime, divisibility of \(Q_i(x,y)\) by \(p_i\) forces \(p_i\mid x,y\),
so its finite valuation is even. Use CRT to set
\[
N\equiv B_i+p_i\pmod{p_i^2}\quad\text{for every }i.
\]
This is an entire arithmetic progression missed by **all** charts
\(B_i+Q_i(x,y)\), even allowing arbitrary integer deviations. In
particular adding more fixed Gaussian or Eisenstein charts cannot
produce universal coverage. This does not rule out varying the center
with the prescribed target, using higher-dimensional repairs, or using
the signed cubic terms in the [Clebsch-sector analysis](../wedge_curvature_pollock_clebsch_20261208/README.md).
It is an absolute-target obstruction, not a density guess.

## 4. The geometric ledger and the meaning of the fractions

* **One eighth.** For an odd multiplication table \(m=2k+1\), signs
  and swapping coordinates reduce the nonzero-residue product
  table to \(k(k+1)/2=(m^2-1)/8\) cells with the signed
  reconstruction rules retained. The central complementary
  entries for \(m=4n\pm1\) are \(n,3n\pm1\), as in the
  [signed Collatz address proof](../micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md).
  Its triangle indexes the free chords of a marked Hamiltonian path
  on \(k+2\) sites, but the product data don't become tournament bits.
* **Three marked edges.** The forward triangles on three marked
  vertex groups give \(\operatorname{tr}(XYZ)\); summing with the
  reverse orientation removes the degree-three term on each triple.
  Thus the tournament can carry the ordered trilinear tensor,
  but the unmarked count doesn't. The [4/3 profile](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex)
  and the [9/4 exponent argument](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex)
  concern growth rates of a different observable. Neither is a
  retained fraction of triangle cells or an estimate of an arithmetic
  norm count.
* **Curvature.** The sign of \(4-(p-2)(q-2)\) separates regular
  hyperbolic symbols from the three Euclidean symbols \((3,6),(4,4),
  (6,3)\), and from the five spherical ones \((3,3),(3,4),(4,3),
  (3,5),(5,3)\). The spherical list is \(1+2+2\) under duality.
  This is an actual finiteness inequality for regular shapes. A new
  Fermat prime would give a constructible Euclidean polygon, not
  a new spherical symbol, so the inequality doesn't touch it.

The classical five budgets are 5 tetrahedral, 7 octahedral, 9 cubes,
13 icosahedral, 21 dodecahedral. The nine-cube theorem is known;
[Basak–Dong–Saettone–Zaharescu](https://academic.oup.com/imrn/article-abstract/2025/13/rnaf180/8176578)
proved the last two. The [Brady paper](https://arxiv.org/abs/1509.04316)
handles sufficiently large octahedral targets; it is not the
all-integer seven-summand result. The remaining universal statements
are not proved here. The unified piece is the exact two-coordinate
repair and its lower-dimensional obstruction: when the data we
discard include the exception or the absolute height, a clean flat
picture can be exact for its own restricted sector and still miss
whole progressions in the original problem.

Replay: node replay.cjs. Checks all five exact scales, both explicit
F_5 addresses, the hexagonal charts and the discrete curvature symbols.
