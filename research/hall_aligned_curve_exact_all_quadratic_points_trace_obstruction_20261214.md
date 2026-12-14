# Exactly four quadratic points on the aligned Hall curve

The [aligned genus-three cover](https://github.com/eliottcassidy2000/math/blob/f08eb4449351b9c55557d3b714ee29eb337d6903/research/hall_common_norm_lift_jacobian_and_quadratic_alignment_density_20261214.md)
```
r²+1=3k²,   w²=−3r⁴−3r²−1
```
has **exactly four points over the union of all quadratic fields**, all over Q(i):
```
(r,k,w)=(±i,0,±i)
```
with independent signs. In particular *no imaginary quadratic field has a nondegenerate global aligned lift*, although a positive-density set passes all local tests. This sharpens the [rank-zero finite bound](https://github.com/eliottcassidy2000/math/blob/2dce89afcd1f90616c8b5dc8fc3ae657ef148a9/research/hall_aligned_cover_finite_quadratic_global_lifts_rank_zero_20261214.md) and the [independent Gaussian calculation](https://github.com/eliottcassidy2000/math/blob/575166f943f70fc1c7cf39b7be4c961a32585821/research/hall_qi_exact_aligned_points_20261214.md). It does not use a conjectural rank statement for any quadratic twist.

## Two rational Mordell–Weil groups

Use the quotient maps to E0:y²=x³+1 and E1:y²=x³−27, with
```
P0=(−1−3r², −3rw),     P1=(3−27k², −27kw).
```
They hold on the aligned curve because the two quartics share the same ordinate w at a common norm point. Both elliptic curves have rational rank zero by the simple 2-isogeny descent in the finite bound. For either curve, good reductions at 5 and 7 have respectively 6 and 12 points, so the rational torsion order divides six (the two distinct characteristics also exclude the relevant primary exceptions). On E0 the six visible points are O, (−1,0), (0,±1), (2,±3). On E1 the rational 2-torsion is (3,0), and its 3-division polynomial is 3x(x³−108): x=0 yields no rational ordinate and 108 is not a rational cube. Thus E1(Q) consists of O and T=(3,0).

## The trace on E1 cannot be T

A real quadratic field cannot have a point, since the quartic is everywhere negative over the reals, also at infinity. At infinity on the aligned cover the two required ratios have squares 1/3 and −3, so a quadratic field cannot contain both; restrict to finite points over an imaginary quadratic K, with nontrivial conjugation σ. If k=0 the four displayed points are immediate. Suppose k≠0.

The trace P1+σP1 lies in E1(Q). Shift x by 3 on E1 so that T is (0,0); the shifted equation is y²=X³+9X²+27X, and X(P1)=−27k²≠0. Translation by T sends the finite nonzero x-coordinate X to 27/X (from the chord through (0,0)); negation leaves X unchanged. If the trace were T, then σP1=T−P1, forcing
```
27 = X(P1) X(σP1) = 27² · N_(K/Q)(k)².
```
The right hand side is a rational square and 27 is not, a contradiction. Thus σP1=−P1. In particular k² is rational. This is a marked norm-square obstruction on the trace: it gives a global restriction not seen by checking rank over K one twist at a time.

## The zero trace forces degeneration

Since k² is rational, k is either rational or purely imaginary. In either case w²=−27(k²)²+9k²−1 is negative, so w is purely imaginary. If k is purely imaginary, kw is rational, so P1 is rational; being finite, it is T and forces k=0, contrary to assumption.

If k is rational, then r² is rational and r cannot also be rational, because r²+1=3k² has no rational solution (already no Q_2 point). Hence r is purely imaginary. Now rw is rational, so P0 is rational. The finite rational x-coordinates on E0 are −1,0,2; x=−1 would give r=0. At x=0 one gets r²=−1/3 and k²=2/9, impossible for rational k. At x=2 one gets r²=−1 and k=0, also contrary to k≠0. This exhausts the possibilities.

So the exact locally aligned density 19/160 from the earlier note yields **no** nondegenerate quadratic global alignment. This does not contradict the infinite quadratic common lifts of the two individual curves at the *ordered-root forgetful map*: here the much stronger requirement is equality of their marked images on the norm conic.

## Sharp minimum degree for a nondegenerate aligned lift

The minimum number-field degree is **four**. An odd-degree number field has a real embedding, excluded by the real obstruction, and the quadratic classification excludes nondegenerate points in degree two. Degree four is attained, for example, with
```
r=1,   k=√6/3,   w=√(−7)
```
over Q(√6,√−7). More generally every nonexceptional rational r produces a genuinely biquadratic field
```
Q( √((r²+1)/3), √(−3r⁴−3r²−1) ).
```
The first radical is real and cannot be rational, since otherwise the quotient conic would have a rational point; the second is imaginary and so gives an independent quadratic squareclass. The first local obstruction thus proves these fields really have degree four, while the trace argument proves that no smaller degree can realize a nondegenerate alignment.

There are infinitely many distinct such biquadratic fields. The [integer-r squarefree-part construction](https://github.com/eliottcassidy2000/math/blob/77529c2fd962dd6a6180705bd05aa73a9bc2c43b/research/hall_both_quartics_global_point_equivalence_and_quadratic_lift_families_20261214.md) gives infinitely many distinct imaginary subfields Q(√(−3r⁴−3r²−1)); a degree-four field can contain only finitely many quadratic subfields. This argument requires no claim about density or primitive quartic realizations.

### A non-Galois quartic lift

The minimum degree is not restricted to biquadratic examples. Fix r+k=1, so the conic gives r²−3r+1=0. Take r=(3+√5)/2 and k=−(1+√5)/2. Then w²=−82−36√5, which is negative in both real embeddings of F=Q(√5). It yields a nondegenerate aligned lift over L=F(√(−82−36√5)), a quartic field. The norm of the radicand from F to Q is 244=4·61, not square in F. The two conjugate radicands are therefore in distinct squareclasses over F (their ratio has the squareclass of their product). Consequently L is not Galois over Q. This example contains the real quadratic field F and does not assert a lift over a quartic field with no quadratic subfield.
