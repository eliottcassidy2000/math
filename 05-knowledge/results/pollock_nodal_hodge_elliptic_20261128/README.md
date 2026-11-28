# A node, its conductor, and an elliptic extension of the Pollock mirror move

2026-11-28. The [five-tetrahedral mirror move](../pollock_collatz_mirror_cube_20261128) has a natural nodal cubic that can be normalized exactly. The conductor needs two generators downstairs but only one upstairs, and the node produces large populations of nonlifting congruence solutions. Changing the fifth-index stride from 2 to 10 replaces the node by an elliptic curve with a point of infinite order. One integral point yields a new five-tetrahedral template and two absolute matches with literal one-arc tournament flips.

This continues the repo's [Hodge and cycle-lifting discussion](../chanpak_moonshine_prime_blocks_20261118/SPECIALIZATION_AND_CYCLE_LIFT.md) and [Hopf/S6 conductor audit](../../../07-reflections/hopf-s6-triangle-family-conductor-clutch-and-crossfrontier-root-20260824.md). These are calculations in mixed Hodge theory and arithmetic geometry, not a reduction of the Hodge conjecture.

## 1. What the two attachments suggest keeping

The one-page ideal note uses two different prime ideals in the inverse ideal class of a nonzero ideal \(I\) of a number ring. Each product with \(I\) is principal and their sum is \(I\), so the two elements generate. That argument uses a Dedekind domain. The Pollock parameter ring below is **not** Dedekind: what we can prove is a separate two-generator statement for its conductor, and normalization changes its answer.

[Engel's S6 manuscript](https://arxiv.org/abs/2609.38442), in §§1–3, starts from an elliptic surface and describes the compactification and logarithmic modifications of a torus fibration. Here we transfer the test, not the construction: distinguish a smooth generic fiber from the additional incidence at a completed seam. The manuscript's proposed complex structure on a sphere is a separate issue. Any complex \(S^6\) would be non-Kähler since \(H^2(S^6;\mathbb R)=0\) but a Kähler class has positive top volume, so the usual smooth-projective [Hodge conjecture](https://www.claymath.org/millennium/hodge-conjecture/) would not apply to it.

## 2. Stride two: the Pollock node has two invisible branches

The mirror repair at stride two is \(y^2=d^2(2d+3)\) with \(y=z+1\). Put \(R=\mathbb Z[1/2]\). Its coordinate ring \(A=R[d,y]/(y^2-d^2(2d+3))\) sits in \(B=R[r]\) via
\[
d=(r^2-3)/2,\qquad y=dr .
\]
The equation is irreducible over \(\mathbb Q(d)\), and \(r=y/d\) is integral over \(A\) and in its fraction field. Since \(B\) is integrally closed and integral over \(A\), this is the normalization. Away from \(d=0\) it is an isomorphism. For actual positive integer solutions, \(r=y/d\) is rational with monic equation \(r^2=2d+3\), hence an odd positive integer. This recovers the earlier parametrization exactly, not only modulo primes.

As an \(R\)-module \(B=R[d]\oplus rR[d]\), and \(A=R+dB\). The conductor \(\{x\in B:xB\subset A\}\) is exactly \(dB\): if \(x\) is in it then \(x\) and \(xr\) both reduce to scalars mod \(dB\); in the free rank-two algebra \(B/dB=R[r]/(r^2-3)\) this forces \(x=0\bmod dB\). Thus the conductor is \((d,y)\) in \(A\), principal in \(B\), and needs both generators at the rational node: after extension to \(\mathbb Q\) the local maximal ideal \((d,y)\) has a two-dimensional cotangent space because the defining equation has no linear terms. This is a nonsplit analogue of the earlier split-conductor example, not an application of the Dedekind-ideal argument.

For the projective cubic \(C:Y^2 Z=D^2(2D+3Z)\) the normalization is \(\mathbb P^1\). The two geometric branches over the node are \(r=\pm\sqrt3\), exchanged over \(\mathbb Q\). The gluing description of degree-zero line bundles gives \(\operatorname{Pic}^0(C)\) as the norm-one torus of \(\mathbb Q(\sqrt3)\): the normalization line bundle is trivial and one glues its two marked fibers by a nonzero scalar; the Galois involution exchanges the marks and inverts the scalar. A concrete Abel coordinate of a smooth point relative to infinity, up to replacing the coordinate by its inverse, is
\[
t(r)=\frac{r-\sqrt3}{r+\sqrt3},\qquad
d\log t=\frac{2\sqrt3\,dr}{r^2-3}.
\]
The ratio follows from evaluating \(r-r_0\) at the two branch points for a smooth point with parameter \(r_0\). Positive allowed integers \(r\ge3\) map into the half-open interval \([2-\sqrt3,1)\), a fundamental domain for multiplication by \(2+\sqrt3\) on the positive reals. No two distinct such \(r\)'s are in the same orbit under this unit. Unlike a mere period return, this coordinate retains the branch distinction; it does not make every real representative integral.

For [Deligne's mixed Hodge structure](https://archive.numdam.org/articles/10.1007/BF02685881/), the normalization square expresses \(H^1(C_\mathbb C,\mathbb Q)\) as the one-dimensional cokernel of the diagonal \(H^0\) restrictions to the two branch points. It is \(\mathbb Q(0)\), weight zero. By contrast \(H^1(C_{\mathrm{sm},\mathbb C},\mathbb Q)=\mathbb Q(-1)\) via the Gysin sequence of the two punctures in \(\mathbb P^1\). The compact gluing loop and the logarithmic differential on the open curve are different observations. On the smooth projective parameter completion \(\mathbb P^1_r\times\mathbb P^1_c\), the parameter fibers \(r=r_0\) are all rationally equivalent, even though the allowed odd integral values \(r_0\) select physically different positive moves. That is a precise limit to using a cohomology class as an integer-lifting certificate.

## 3. An exact local-to-global failure of a finite residue test

For \(p>3\), the smooth part of the projective cubic has \(p-1\) points when 3 is a square mod \(p\) and \(p+1\) otherwise: start with \(\mathbb P^1(\mathbb F_p)\) and remove the rational preimages of the node. There is a stronger distinction in the node's residue class. If 3 is a nonsquare, a formal solution modulo \(p^j\) reducing to the node is equivalent to
\[
d,y\equiv0\bmod p^{\lceil j/2\rceil}.
\]
Indeed if the lesser valuation is below \(\lceil j/2\rceil\), unequal valuations give a nonzero leading term, and equal valuations force a unit square to equal 3 mod \(p\). Conversely both high valuations annihilate the terms. Thus there are \(p^{2\lfloor j/2\rfloor}\) such residues; **the only one of these residue pairs that is the reduction of a \(\mathbb Z_p\)-point is \((0,0)\)**. A genuine node-near solution with \(d\ne0\) would have \((y/d)^2=2d+3\), a nonsquare unit. At a split prime the two branches instead exist on the whole node disc by Hensel lifting the two square roots. This is a concrete finite-precision obstruction, not a claim that all local obstructions to Pollock have this form.

## 4. Stride ten: a genuine weight-one extension

Keep the two reflected triple replacements of the earlier construction, but let the fifth entry increase by \(m\) instead of 2. For \(x=z+m/2\),
\[
F(z+m)-F(z)=\frac m2 x^2+\frac{m(m^2-4)}{24}.
\]
The repair condition \(F(z+m)-F(z)=d^2(2d+3)\) is consequently
\[
x^2=\frac2m d^2(2d+3)-\frac{m^2-4}{12}.
\]
For integer \(m\ge3\) the cubic on the right has no repeated root: its critical abscissae are \(0,-1\), neither a zero (the latter would give \(m(m^2-4)=24\), which lies strictly between the values at 3 and 4). The projective completion is a smooth elliptic curve, with genuine weight-one cohomology of types \((1,0),(0,1)\), in place of the nodal loop of §2. Rational points and integral Pollock indices are distinct requirements.

At \(m=10\), \((d,z)=(6,5)\) is an integral lift: \(F(15)-F(5)=540=6^2(2\cdot6+3)\). The elliptic curve in integral short Weierstrass form is \(Y^2=X^3-75X-19750\) via \(X=5(2d+1)\), \(Y=50(z+5)\). The point \(P=(65,500)\) has double with abscissa \(719/25\), by the tangent slope \(63/5\). By [Nagell–Lutz integrality for torsion](https://ocw.mit.edu/courses/18-783-elliptic-curves-spring-2021/ee458e63decfb43c7f58ca4eea5edfa9_MIT18_783S21_PS3.pdf), \(P\) has infinite order. Its rational multiples need not give positive integral lifts. But this **one** integral lift gives, for every \(c\ge14\), the positive unit move
\[
(c-1,c-5,c-5,c+13,5)
\ \longrightarrow\
(c+2,c+6,c+6,c-12,15).
\]
The short-guard tournament intersection through \(H\) at \(c=6500\) has two members in this template: \(c=3023\), \(v=22472899\), with counts \(36853302999\to36853303001\) on 35 vertices; \(c=4748\), \(v=87340623\), with counts \(142761535249\to142761535251\) on 37 vertices. The scan uses the previous \(1010\)-prefix chart, and independent path replay certifies both endpoints. Neither this rank statement nor these intersections imply Pollock or Chan–Pak.

## Replay

Run python3 node-replay.py for exact elliptic arithmetic and the nonlifting finite node census. Run node path-replay.js for the two literal overlaps, and g++ -O3 -std=c++17 scan.cpp -o /tmp/hodge-pollock and /tmp/hodge-pollock for the finite intersection scan.
