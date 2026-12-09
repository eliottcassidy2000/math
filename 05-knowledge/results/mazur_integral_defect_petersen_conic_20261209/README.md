# One integral carry, six Petersen views, and the arithmetic part of Mazur

This joins the [Fermat-dessin integral carry](../fermat_dessin_metagraph_harmonic_carry_20261209.md),
the [older Petersen triality](../petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md)
and the [K6 torsion contacts](../moore_mazur_contacts_20261129/TORSION.md).
The maps below identify actual lattices and marked quotients. They do not
identify the 15 edges with the 15 rational torsion types.

## 1. The integral carry is a cycle Jacobian, not just the same order

For the row, column and diagonal readings (B,C,D) in
\(S=\mathbb Z[z]/(z^r-1)\), assume their three totals equal T. Then
\(D-B-C+T\) lies in \(I=(z-1)S\).
The Laplacian on the cyclically marked \(r\)-cycle acts by
\(2-z-z^{-1}=-z^{-1}(z-1)^2\). Its image is therefore \(I^2\);
the divisor Jacobian is \(I/I^2\), and the class of
\(D-B-C+T\) is measured by \(D'(1)-B'(1)-C'(1)\bmod r\).
So the earlier obstruction to lifting the three integral margins
**is** a graph divisor class. Reversing the cyclic marking negates
it. The use of \(r\)-cycles here is for \(r\ge3\).

## 2. Petersen's full critical group, and its six linear readings

Write the Petersen graph as pentagons with edges at steps 1 and 2
coupled by spokes, and let \(S=\mathbb Z[z]/(z^5-1)\),
\(N=1+z+\dots+z^4\). The Laplacian over S is
\[
 \begin{pmatrix}A&-1\\-1&B\end{pmatrix},
 \quad A=3-z-z^{-1},\quad B=3-z^2-z^{-2}.
\]
Eliminating the second variable via -1 gives the cokernel of
\(AB-1=10-2N\). Total degree goes to augmentation of \(x+Ay\),
so the critical group is \(I/(10-2N)S\).
Using \(x_i=z^i-1\) for i=1,2,3,4, the relations are
\(10x_i=0\) and \(2\sum x_i=0\).
The sum is primitive as a lattice vector, giving
\(\operatorname{Jac}(P)=C_{10}^3\oplus C_2\), of order 2000.
Derivative mod 5 kills those relations, so a marked pair of
pentagons supplies a genuine quotient \(\operatorname{Jac}(P)\to C_5\).
On both pentagons it reads the cyclic coordinate i
(since \(A(1)=1,\ A'(1)=0\)).

Use instead the duad vertices \(\{i,j\}\) on five labels.
Let \(W=\{x\in\mathbb F_5^5:\sum x_i=0\}\).
Then \(f_x(\{i,j\})=x_i+x_j\) is harmonic mod 5: the three
neighbors use the other three labels twice each, so the sum
of their values is \(-2 f_x=3 f_x\). The map on W is injective:
all pairwise sums zero force x=0 in odd characteristic.
Constants map to constants and \(\dim W/\langle{\bf1}\rangle=3\).
This is the entire harmonic space modulo constants, since
the 5-primary critical group has rank three.

The invariant form \(\sum_i x_i y_i\) is nondegenerate on
\(W/\langle{\bf1}\rangle\), whose isotropic projective conic
has six points. Labelings of the five sites by 0,1,2,3,4
are isotropic since the sum of their squares is 30. They give
exactly \(5!/20=6\) projective lines, modulo affine re-labeling,
so they exhaust the conic. This gives a completely intrinsic
quadratic selection of the six marked readings.

For each such labeling, equal-value duads are disjoint and
give the five edges of a perfect matching. Distinct lines give
distinct matchings. For the labeling \(x_i=i\), the equations
for that matching, together with sum zero and \(x_0=0\),
force \(x_2=2x_1,x_4=4x_1,x_3=3x_1\) (use the edges with
missing labels 1,3,2 respectively). Relabeling proves the
claim generally. There are just six perfect matchings:
in the two-pentagon picture a matching uses an odd number of
spokes. Five gives one matching; three would require the
remaining pair to be adjacent at both steps 1 and 2, impossible;
one gives five choices, each with a unique residual matching.
Any pair of these matchings meets in exactly one edge.
For instance the translation of the five field labels fixes
only its own conic line (an affine change of values then
forces an affine labeling), cycling the remaining five.
Thus pair intersections are constant by symmetry, and
counting incidences (each edge belongs to two matchings) gives one.
The six K6 viewpoints from the archive are now recovered from
the quadratic form, with the 15 edges literally their pairwise
intersections. No single carry quotient is A5-invariant:
an invariant line has trivial character by perfection,
so an invariant class has all its permutation differences
constant, giving a homomorphism \(A_5\to(\mathbb F_5,+)\).
That homomorphism vanishes, forcing the vector itself constant.

The older 3-by-5 edge grouping is a different exact view:
an edge is a pair of disjoint duads, hence one of three double
transpositions for its missing fifth site. Those three and identity
form a \(V_4\) for each of five sites, the same A5-set construction
as the five lines of \(\mathbb P^1(\mathbb F_4)\).
The 5-primary conic is over \(\mathbb F_5\) and has **six**
points; it should not be merged with the five sites over \(\mathbb F_4\).

## 3. From graph carry to a literal rational torsion specialization

The [prime-level reduction graph](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/60031C6B9CE3CA2E79A834EB241978CF/S0010437X23007662a.pdf/modular_curves_and_neron_models_of_generalized_jacobians.pdf)
of \(X_0(\ell)\), \(\ell\ge5\) prime, has two main vertices.
A supersingular point gives a path of length \(w_i=|\operatorname{Aut}(E_i)|/2\)
in the regular split geometric model. The possible widths are 1 and
one each of the exceptions 2 and 3. The [graph component-group
dictionary](https://arxiv.org/abs/math/0701075) calculates the
Jacobian component group with this graph. Here is an integral
derivation of the distinguished generator. A potential whose
Laplacian is \(m(\delta_A-\delta_B)\) is linear along each interior
path. The endpoint difference must be a multiple of
\(W=\operatorname{lcm}_i w_i\); its total current is that difference
times \(\sum 1/w_i\). Hence the endpoint divisor has order
\(W\sum 1/w_i\). A spanning tree keeps one path whole and removes
one edge from every other path, giving
\((\prod w_i)\sum 1/w_i\) trees. Here \(W=\prod w_i\) since the
only nonunit widths 2 and 3 occur at most once each. Thus the
endpoint class generates the entire defect group. The supersingular
mass is \((\ell-1)/12\), and the width list gives reduced denominator W.

This geometric calculation agrees exactly with [Mazur's
prime-level torsion](https://www.numdam.org/article/PMIHES_1977__47__33_0.pdf)
and its specialization: \([0]-[\infty]\) generates
\(J_0(\ell)(\mathbb Q)_{\rm tors}\), and specialization identifies
it with the component group (see [Proposition 8.2(a)](https://annals.math.princeton.edu/wp-content/uploads/annals-v173-n1-p13-p.pdf#page=10)).
At 11 the two paths have lengths 2 and 3, so their union is literally
\(C_5\): the endpoints are at separation 2 or 3 in the derivative
coordinate, both generators. Thus the graph here is the same cycle
lattice as the dessin carry and as a marked quotient of Petersen.
On \(X_0(11):y^2+y=x^3-x^2-10x-20\), take \(P=(5,5)\).
The group law gives \(2P=(16,-61)\), \(3P=(16,60)=-2P\).
It reduces to the node mod 11, not to the identity component.
So the marked rational 5-torsion is visible in this component group.
At 23 the path lengths 1,2,3 give \(C_{11}\); at 89, seven 1s
and a 3 give \(C_{22}\). This is an independent, exact reason the
old primes 23 and 89 both display 11, but the whole groups differ.
At 19 and 37 both orders are 3, with path lists (1,2) and (1,1,1).

## 4. What explains Mazur's particular list, and what does not

There are three different restrictions, not a single list of numbers.
First, if \(C_d\times C_e\) with \(d\mid e\) is rational elliptic
torsion then the full \(E[d]\) is rational. The Weil pairing
then forces \(\mu_d\subset\mathbb Q\), so \(d=1\) or 2.
This explains the two shapes in Mazur's list independent of
any size cutoffs.

Second, for prime p>=5 the marked-point curve is the quotient of
the full level p curve by its order-p unipotent group (in the
geometric symplectic frame). The index in the modular group is
\((p^2-1)/2\), with no elliptic fixed points and p−1 cusps:
on nonzero vectors mod ± there are (p−1)/2 fixed cusp labels
and (p−1)/2 free orbits. Thus \(g(X_1(p))=(p-5)(p-7)/24\),
giving genera 0,0,1,2 at 5,7,11,13. In particular 7 survives
the marked-point genus-zero test even though the full
\((2,3,7)\) cover is already hyperbolic. The quotient matters.

Third, the rational-point test is not a genus test. Indeed
[\(X_1(11)\)](https://www.lmfdb.org/EllipticCurve/Q/11/a/3)
has rational elliptic torsion \(C_5\), but all five rational
points are cusps, so they do not parametrize rational points of
order 11 on elliptic curves. Its local type at 11 is \(I_1\),
unlike \(I_5\) on \(X_0(11)\). Thus even that shared 5-torsion
cannot be read from the same local graph. This is exactly where
Mazur's arithmetic, especially the Eisenstein and rational-point
arguments, has content beyond topology. The elliptic torsion
list over Q is \(C_n\), \(1\le n\le10\) or \(n=12\), and
\(C_2\times C_{2m}\) for \(1\le m\le4\), not a Petersen labeling.

The literal Platonic bridge: the dodecahedral graph \(G(10,2)\)
quotiented by its antipodal shift by five is \(G(5,2)\), Petersen.
Platonic finiteness comes from the positive curvature inequality
\(1/a+1/b>1/2\) on a regular face/valence pair, not from this quotient.
Fermat prime finiteness would require ruling out further prime
cyclotomic conductors, and Pollock asks for additive representation
by figurate numbers. The marked graph provides controls and explicit
loss of information, but proves neither arithmetic statement.
