# The cubic filter on a rooted four-tournament and its two prime-sandwich faces

Exact finite identities. This continues the [three-cycle and 2-torsion atlas](micro_macro_descent_atlas_20261205/FIXED-POINT-THREE-CYCLE-GOLDEN-TORSION.md), [four-probe tetrahedron](four_probe_tetrahedron_absorption_radix_carry_20261208.md), [prime hexagon and integral duality](prime_hexagon_duality_square_twin_wheel_20261208.md), [mixed and binary prime rails](prime_geometry_19_37_signed_rails_20261208.md), and [24/25 weighted knots](rh_24_25_weighted_prime_knot_equivalence_20261209.md). No passage from a local sieve to a twin-prime existence theorem is asserted.

## 1. The fourth vertex is the fixed point, not another member of the three-cycle

The map \(z\mapsto(z^2-29)/4\) sends \(-1\to-7\to5\to-1\) and fixes \(\infty\). It is the rescaled [rational quadratic portrait](https://arxiv.org/abs/math/9512217). These three finite labels also index the nonidentity 2-torsion of \(y^2=(z+1)(z+7)(z-5)\); translation \(x=z+1\) gives \(y^2=x^3-36x\), the area-six curve of the \(3,4,5\) triangle. Identifying the dynamical fixed point \(\infty\) with the elliptic group identity gives a four-label set \(V=E[2]\cong\mathbf F_2^2\). Cycling the three nonzero labels is a linear permutation of \(V\), not an elliptic-curve automorphism.

Use the three-cycle to orient the nonidentity triangle and choose the fixed vertex as a source. This is a literal four-tournament, with three Hamilton paths, one for each starting position after the source. Reversing the three source edges gives the sink convention; the subset filter below is unchanged. The order-three symmetry is genuine, but an automorphism preserving all translations of \(V\) is impossible: a nonzero translation swaps the two endpoints of one of its disjoint edges.

There is a useful matrix distinction. With the source first, write the signed skew adjacency of this tournament as
\[
S=\begin{pmatrix}0&{\bf1}^{\mathsf T}\\-{\bf1}&J_{\rm cyc}\end{pmatrix},
\]
where \(J_{\rm cyc}\) is the skew adjacency of the directed 3-cycle. Then \(J_{\rm cyc}{\bf1}=0\), \(J_{\rm cyc}^2=J_3-3I_3\), and **\(S^2=-3I_4\)**. Thus the directed adjacency supplies a scaled complex structure. It is not the cubic filter itself.

## 2. The cubic coefficients live on anchored faces

For each subset \(U\) of the three nonzero vertices, take the face \(\{0\}\cup U\) anchored at the fixed vertex. At \(|U|=0,1,2,3\) there are respectively \(1,3,3,1\) faces. The cyclic symmetry is transitive in each layer, giving four quotient states. Alternating by the layer gives exactly
\[
\sum_U(-z)^{|U|}=1-3z+3z^2-z^3.
\]
This is the augmented face-count polynomial on the anchored faces, not a choice of four different weights on physical vertices. The latter would not be invariant under the rotation of the base triangle.

The lift that keeps the torsion sum has a precise spectrum. Let \(U_v\) be translation by \(v\) on functions on \(V\), and form
\[
T(z)=\prod_{v\ne0}(I-zU_v).
\]
A face \(U\) now contributes its signed weight at address \(\sum_{v\in U}v\). The full triple sums to 0, and a pair of nonzero labels sums to the third. Consequently
\[
T(z)=(1-z^3)I+(z^2-z)(J_4-I).
\]
On constant functions the eigenvalue is \((1-z)^3\). On each of the three nontrivial characters it is \((1-z)(1+z)^2\): of the three nonidentity translations, one has character \(+1\) and two have \(-1\). The cubic zero at \(z=1\) is therefore a **constant-mode phenomenon**; the three marked contrasts vanish only linearly. At \(z=-1\) the roles reverse in the stated manner: the constant mode survives with value 8 and each contrast has a double zero. The level reflection pairs complementary subsets; they have the same torsion sum and opposite sign at \(z=1\).

This loss is visible on the actual directed matrix. With \(P_0=J_4/4\), \(T(z)=(1-z)(1+z)^2 I-4z(1-z)P_0\). Since \(S^2=-3I\), \(\|[S,P_0]\|_{\mathrm F}^2=6\) by applying \(S\) to the unit constant vector; hence \(\|[S,T(z)]\|_{\mathrm F}^2=96|z(1-z)|^2\). In particular forgetting the oriented interface can make the cubic cancellation look stronger than it is. This is compatible with the old distinction between a full marked flag and a scalar return.

## 3. The two triangle readings of the 2–4–6–8 register

Identify the four *grades* with \(2+2|U|\), i.e. \(2,4,6,8\). Then for a function \(f\) of the numerical grade the readout is exactly
\[
f(2)-3f(4)+3f(6)-f(8).
\]
This annihilates degree at most two; on \(f(x)=x^3\) it gives \(-48\). For reciprocal reads the two exact identities are
\[
\frac12+\frac14+\frac16+\frac18=\frac{25}{24},\qquad
\frac12-\frac34+\frac36-\frac18
=\frac12\int_0^1(1-u)^3du=\frac18.
\]
The first is the exponent sum in the [Sun 2–4–6–8 counting problem](../../01-canon/theorems/THM-4028-sun-two-four-six-eight-average-order-criticality.md); the second is a signed cube-grade integral, not a representation-count exponent.

Independently, put the four numeric labels on four physical sockets \(2\leftrightarrow0,\ 4\leftrightarrow a,\ 6\leftrightarrow b,\ 8\leftrightarrow a+b\). This is a chosen labelling, not equivariant with the ordering of grades. There are two triangular reads:

| Triangle | What it retains |
|---|---|
| \(\{2,4,8\}\) is a literal face | It is the geometric progression \(2^1,2^2,2^3\), with common prime support and changing depth. The inherited reduction/adjoint chain has factor 2 on each step. |
| The face \(\{2,4,6\}\), with mark \(6=2\cdot3\), gives \((2,6/2,6)=(2,3,6)\) | This is a decoded face, not a subset of the four even sockets. It retains two different prime supports and their product, with the mod-3 factor exposed only after decoding. |

Thus both are multiplication charts \((2,t,2t)\) with \(t=4\) or \(3\), but one varies depth within the 2-primary tower and the other has a distinct-prime CRT split. The separate reciprocal triangle identity \(1/2+1/3+1/6=1\) does not turn the mixed chart into the binary one. For actual flanks at the four even sockets, 2 gives \((1,3)\), 4 gives \((3,5)\), 6 gives \((5,7)\), and 8 gives \((7,9)\). The 4 case is the exceptional twin midpoint with an actual prime equal to 3; 6 is the ordinary multiple-of-six case. The decoded 3 is a factor address, not an even midpoint.

## 4. An exact signed sieve on the four sockets

Now scale the numerical register to \(m_i=2in,\ i=1,2,3,4\). For a prime \(\ell\) let \(a_{\ell,i}(n)=[\ell\nmid(m_i^2-1)]\) and \(D_\ell(n)=\sum_i c_i a_{\ell,i}(n)\), \(c=(1,-3,3,-1)\). These are local avoidance indicators, not primality indicators.

* At 2 all four pass and \(D_2=0\). At 3, if \(3\nmid n\) only \(m_3=6n\) passes, giving \(D_3=3\); if \(3\mid n\) all pass and \(D_3=0\).
* At 5, reflection of the two flanks identifies sockets 1 and 4, and sockets 2 and 3: \(2n\equiv-8n,\ 4n\equiv-6n\bmod5\). The paired signed coefficients cancel. Thus **\(D_5\equiv0\)**, even though an individual socket can fail the mod-5 test.
* At 7 the only alias is between sockets 3 and 4; their signed coefficients add to \(2\). On residues \(0,\ldots,6\) the exact read is \((0,-2,3,-1,-1,3,-2)\).
* At every \(\ell\ge11\), the four bad residue pairs \(n\equiv\pm(2i)^{-1}\) are disjoint. Equality up to sign would require \(\ell\) to divide \(i-j\) or \(i+j\), neither possible. Thus the statistic is 0 off these pairs and \(-c_i\) on pair \(i\).

A local null does not imply a stacked null. For example with \(3\nmid n\) the 3-filter has selected only socket 3, so the mod-5 mask can eliminate that surviving packet even though \(D_5=0\) by itself. For a finite set of primes \(\mathcal P\) containing 3, the **joint** sieve \(D_{\mathcal P}(n)=\sum_i c_i\prod_{\ell\in\mathcal P}a_{\ell,i}(n)\) has exact CRT mean over a full residue period
\[
2\prod_{\substack{\ell\in\mathcal P\\\ell\ge5}}(1-2/\ell).
\]
The i=3 socket has pass density 1 at 3; the other three have pass density \(1/3\), and all sockets have the same density at every \(\ell\ge5\). This yields the formula. For \(n\ge3\) and \(3\nmid n\), the full twin-prime indicator contrast likewise reduces to three times the unknown success indicator at \(6n\): the other flanks divisible by 3 are larger than 3. This isolates a real local channel but does not turn a finite CRT mean into an infinite prime theorem.

The three exact survivals are different: the rooted scalar face count yields the cubic, the torsion lift retains linear-order contrast through three nontrivial signs, and the sandwich sieve sees only the residue aliases of the actual integers. None forces the other two to vanish.
