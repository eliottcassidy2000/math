# The mixed phase restores a five-slot residue

This extends the [common Gaussian five-family repair](../five_pollock_common_norm_wedge_20261208/README.md)
and the [marked 27–6–6–2 contact table](https://github.com/eliottcassidy2000/math/blob/13372faf1dd78f8c7d82e5d415b2c7269a4bf2f3/05-knowledge/results/chess_39_aliquot_40_marked_41_binary_grid_20261208.md).
The new theorem is local in the output modulus but keeps the exact center.
It also identifies a sharp real bound on the phase that is missing from
the symmetric Gaussian charts.

## 1. Keep one more coordinate than the circle

Write \(f(x)=(x^3-x)/6\), the tetrahedral sequence with the index shifted
by one. For five integer offsets \(d_i\) with sum zero, set
\[
K=\frac12\sum d_i^2,\qquad J=\frac16\sum d_i^3.
\]
Both are integers: squares agree with their bases modulo 2 and
\(x^3\equiv x\pmod6\). The exact repair at center \(C\) is
\[
\sum f(C+d_i)-5f(C)=CK+J.
\]
Thus a powerful new address consists of the quadratic size **and** the
signed cubic phase. Negation preserves \(K\) and flips \(J\).

There is an explicit three-coordinate transport:
\[
d=(t+u,t-u,-t+v,-t-v,0),\quad
K=2t^2+u^2+v^2,\quad J=t(u^2-v^2).
\]
At fixed \(t\), the repair is
\[
2Ct^2+(C+t)u^2+(C-t)v^2 .
\]
The \(t=0\) chart is the old square lattice; a varying \(t\) changes
the quadratic form while keeping all five indices centered in the
same sense (their mean stays \(C\)). At \(t=C/2\) for even \(C\),
the two coefficients are in ratio 3:1, the rotated triangular/
hexagonal Eisenstein norm. This is not one fixed affine baseline
over all \(t\). It is a family whose discriminant changes.
The fifth cubic coefficient is not special to tetrahedrals:
for a cubic \(P(n)=a n^3+b n^2+cn\), the same sector gives
\(P''(C)K+6aJ\). For octahedrals this is \(4(CK+J)\),
but the cube and dodecahedral coefficients give fixed congruence
restrictions; do not infer a simultaneous local theorem at
unscaled targets for all five.

At \(u=1,v=0\), the phase is literally \(J=t\) and the size is
\(K=2t^2+1\). In particular every residue modulo \(C\) is attained
with **positive shifted indices** at that same center for \(C\ge4\):
take \(t\) of least absolute value in the requested class and use
\(|t|+1\le C-1\). This does not imply that the attained height is
the desired one. The quadratic cost can be of order \(C^2\).

## 2. The 3-adic mix that the five-slot chart with a zero cannot see

Suppose \(3\nmid C\). In the displayed chart, if \(t\equiv0\pmod3\),
then divisibility of the repair by 3 implies \(u\equiv v\equiv0\pmod3\).
If \(t\equiv\pm C\pmod3\), the repair mod 3 is \(2C\) plus \(2C\) times
one square, so it never vanishes. Consequently **every repair divisible
by 3 is already divisible by 9** in this chart. This is not an
obstruction for all centered five-tuples.

For the full zero-sum lattice, classify the five residues of \(d_i\)
by \(n_+\) occurrences of 1 and \(n_-\) occurrences of −1.
The difference \(n_+-n_-\) is \(0\) or \(\pm3\), and since cubes
modulo 9 are \(0,\pm1\),
\[
K\equiv 2(n_++n_-)\pmod3,\qquad
2J\equiv(n_+-n_-)/3\pmod3 .
\]
It follows that **the only nonzero slot pattern mod 3 with repair
zero mod 3** at a unit center is four copies of \(e\) and one of
\(-e\), where \(e=\pm1\) is \(C\bmod3\).
The balance is exact: \(K=1\bmod3,\ J=-e\bmod3\).
This pattern cannot have a zero slot. A representative is
\((e,e,e,e,-4e)\), with \((K,J)=(10,-10e)\).
Change its first and last coordinates by \(+3r,-3r\).
The linear coefficient in the resulting change divided by 3 is
\(5eC-15/2\), a unit modulo 3, and the coefficient of \(r^2\)
is divisible by 3. Thus varying \(r\) fills *all* multiples of 3
modulo every power of 3. In particular it restores exactly the
type of mod-9 residues that the convenient chart erased.

## 3. Fixed-center local theorem and absolute limitation

**Theorem.** For any integer center \(C\) and any \(M\ge1\), the exact
repair \(CK+J\) on the full five-slot zero-sum lattice realizes every
residue modulo \(M\). If \(C\ge12M+1\), it does so with all shifted
indices positive. Moreover for modulus \(C\) itself positivity was
proved above already for \(C\ge4\).

Proof of the remaining local cases:
* At 2, the \(u=1,v=0\) chart gives \(2Ct^2+t+C\), a permutation
  modulo 2 with odd derivative, hence every \(2\)-power.
* At 3 with \(3\mid C\), the same polynomial is the identity mod 3
  and has unit derivative. For unit \(C\), nonzero residues have
  a simple representation at \(t=0\) using \(C(u^2+v^2)\);
  use the four-against-one chart above for multiples of 3.
* At \(p\ge5\) with \(p\mid C\), the one-variable chart again reduces
  to \(t\) with unit derivative. Otherwise choose \(t\) to avoid
  \(t=\pm C\) and the at most two roots of \(2Ct^2=N\bmod p\).
  A nondegenerate diagonal binary quadratic over \(\mathbb F_p\)
  represents every nonzero residue: the two translated
  square-value sets each have \((p+1)/2\) elements, so intersect.
  At a representation of a nonzero target one variable is nonzero,
  and that variable lifts with nonzero derivative.

Combine the first four offsets by CRT modulo \(6M\) (using the
corresponding local offsets and one extra digit at 2 and 3 to preserve
division by 6). Take them with absolute values at most \(3M\) and the
fifth to be minus their sum. All are then at least \(-12M\),
which proves positivity. There is no hidden change of center.

The gap from congruence to absolute count is explicit: for positive
shifted indices and \(C\ge2\), the smallest nonzero repair at this
center is \(C\), achieved by \((1,-1,0,0,0)\). The discrete differences
of \(f\) are strictly increasing on positive indices. Balancing a
largest and smallest index one step at a time decreases the sum;
the last step before perfect balance comes from exactly one \(+1\)
and one \(-1\). Thus \(1,\ldots,C-1\) are missed in absolute height
by this whole fixed-center sector, even though they can be hit as
residues.

## 4. A sharp spherical frontier for the missing phase

For fixed \(K\), on the real sphere inside the zero-sum hyperplane,
\[
\boxed{\,10J^2\le K^3\,}.
\]
Equality away from zero is attained precisely by scaling and permuting
\((1,1,1,1,-4)\), with either sign. At an extremum of the cubic on
the sphere, Lagrange multipliers make each \(d_i\) a root of the same
quadratic, since the two constraint gradients are independent at
every nonzero point. There are therefore just two slot values.
If one has multiplicity \(r\) and the other \(5-r\), the ratio
\(|\sum d_i^3|/(\sum d_i^2)^{3/2}\) is
\(|5-2r|/\sqrt{5r(5-r)}\). The maximum occurs at \(r=1,4\);
substitution gives the boxed constant. Integer multiples of the
four-against-one pattern attain equality for \(K=10m^2\).
Also when all shifted indices are positive,
\(d_i^3\ge-(C-1)d_i^2\) for each i, so
\(CK+J\ge(2C+1)K/3\). The cost of the phase is constrained in
actual height as well as by the modulus.

The configuration that restores the erased local phase is thus
also the configuration that carries the most cubic phase at a
fixed quadratic size over the reals. This coincidence is proved,
not inferred from sharing the number five.

## 5. What transfers, and what doesn't

The exact contact generating polynomial is \(27+6x+6y+2xy\).
Two independent readings would make the last coefficient \(4/3\);
the rank-one determinant test gives 18, not zero. In the five-slot
sector, knowing \(K\) cannot determine \(J\) (sign reversal already
separates them); suppressing the mixed coordinate produces an
actual congruence failure whose missing configuration is specified
above. In the odd multiplication wedge, in contrast, the
[marked modulus and sign](../micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md)
are enough to recover the Collatz branch. And in the
[earlier matrix comparison](../wedge_curvature_pollock_clebsch_20261208/README.md)
counting both tournament triangle orientations cancels the
trilinear term; the 4/3 profile and 9/4 exponent measure growth
rather than information fractions in the quotient.

Likewise the zero-curvature line separates the three Euclidean
tiling symbols from the five spherical ones and the hyperbolic
ones, but it does not impose a finiteness law on constructible
Euclidean polygons. The square chart at \(t=0\) can still translate
a second primitive Gaussian point on a Fermat shell into a second
figurate witness via the preceding common decoder. The new
nonzero-\(t\) repairs can hit *other* increments; they cannot serve
as a second Gaussian point on that prescribed shell. The known
level \(F_5\) is composite; excluding all later Fermat primes,
solving Gauss circle discrepancy, and the remaining five-/seven-slot
absolute Pollock questions are not proved here. In particular
[Brady's sufficiently-large octahedral theorem](https://arxiv.org/abs/1509.04316)
does not follow from this local calculation.

The next concrete parameter to control is the **minimum quadratic
cost K** for a prescribed signed phase or residue at the center
selected by an absolute target. The one-variable line gives existence,
the sharp inequality gives a lower frontier, and the 3-adic result
identifies a necessary chart change. None authorizes replacing the
absolute equation \(CK+J=N-5f(C)\) by its residue alone.

Replay: node replay.cjs. Tests the formulas, the mod-9 failure,
the restored 3-adic fibers at finite exponents, small unit-prime
lifts, and equality on the sharp cubic frontier. The arguments above
give the all-order scope.
