# Exact maximum discount of the marked first-Witt Roth product

[Gauss's vertical torsion class](https://github.com/eliottcassidy2000/math/blob/605c974487b1d9083f288b23bc402831c6ab1dd9/research/roth_first_higher_witt_graph_exact_vertical_torsion_20261215.md) has an [actual cheaper graph presentation](https://github.com/eliottcassidy2000/math/blob/ba03dedcc831cbde7809dbded8535d49dadeabc6/research/roth_first_witt_mark_exact_graph_presentation_threshold_20261215.md). Here is a ceiling on that saving, even allowing arbitrary nonlinear use of both output digits. It tests the particular marked product, not all possible higher-Witt witnesses.

In the first length-two Witt graph write z=F(x,y), w=G(x,y,u,v), with weights a,a,pa,pa on x,y,u,v and c,pc on z,w, for a>0 and 0≤c<da. Put Δ=da−c. Let F have homogeneous degree d, squarefree reduction and nonzero end coefficients. Over a splitting field with nonzero roots r_i of f(t)=F(t,1), write
```
G(r_i y,y,u,v) = y^(p(d−1)) L_i,
L_i = A_i (u−r_i^p v)+C_i y^p,   A_i=f′(r_i)^p≠0,
H=product_i L_i.
```
These are the actual first-graph coefficient functions, not the specialization u=v=0. Let Q=x^s y^t H^m for nonnegative s,t and positive integer m. The maximum presentation saving relative to the visible input weight a(s+t+mpd) is **at most mΔ**. If s+t≥m(p+1)(d−1), it is **exactly mΔ**. In particular for the original marked product m=1, once it first becomes compressible, its saving is exactly Δ forever.

## The obstruction is a simple normal zero on each branch

Set y=1 and let T=x. Work over the splitting field and over the field k(v), locally at any root r_i. Since f′(T)^p is a unit there, w=0 eliminates u as
```
u(T) = −[F_Y(T,1)^p v + C(T)]/f′(T)^p,
C(T)=(f(T^p)−f(T)^p)/p mod p.
```
The divided numerator uses the integral lift before reduction. Differentiate: the pth-power coefficients are constant to this derivation and
```
C′(T)=T^(p−1) f′(T)^p−f(T)^(p−1) f′(T).
```
Consequently u′(r_i)=−r_i^(p−1)≠0. The factor L_i vanishes on its named branch after elimination and has nonzero derivative there. Every L_j with j≠i is nonzero at that branch over k(v): substitution gives a nonconstant linear polynomial in v because r_j^p≠r_i^p. Thus H has **exact order one** in T−r_i after imposing G=0. The monomial x^s y^t is a unit here, so Q has exact order m. In particular Q∉(F^(m+1),G) in the original polynomial ring: that membership would survive the specialization and localization, contradicting the exact order.

## Why that prices *every* polynomial presentation

Use the ordinary input-graded degree having degrees 1,1,p,p on x,y,u,v and degrees d,dp on z,w. The graph map is homogeneous for this grading. Since Q is homogeneous of degree N=s+t+mpd, discard every other graded component of a presentation; taking this component cannot raise its filtered weight. A term with z-exponent i and w-exponent j costs aN−Δ(i+pj). If a presentation saved strictly more than mΔ, each surviving monomial would have i+pj≥m+1. After graph substitution, those with j>0 belong to (G), and those with j=0 belong to (F^(m+1)). That contradicts the normal order test. This argument allows arbitrary degrees in z,w and cancellations among coefficients.

For attainment put E=(p+1)(d−1). When s+t≥mE, split the axis factors into m groups with each combined exponent at least E. On each copy of H, [the branch interpolation lift](https://github.com/eliottcassidy2000/math/blob/ba03dedcc831cbde7809dbded8535d49dadeabc6/research/roth_first_witt_mark_exact_graph_presentation_threshold_20261215.md) gives the same marked element in the form wK+zA, cheaper by Δ. Multiply these m presentations; the proved upper bound shows that this achieves the exact minimum. Independence of the splitting field follows either from the Galois-equivariant interpolation or faithful field extension for the lower bound.

## Consequence at the released cap

Even this relaxed first-Witt graph cannot use this family to discount either of the marked axes: the exact lower bound still exceeds a(s+t) by m(pd a−Δ)>0. At length two the released normalized head weight is a=λ/p, and the two stage-two head factors have both exponents 3hp. A product retaining both factors therefore costs more than 6hλ, already above the actual cap ≤5hλ in [M10391](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L36-L70) and [M07083](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M07083.lean#L114-L182). Repeating the last torsion class cannot clear this cap. This does not assert that arbitrary outputs of the released second stage retain both factors when stage one is nonzero, or rule out other graph elements or higher Witt levels. It isolates a particular candidate that cannot, by itself, enter the restricted two-factor lane.

The [marked staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) suggests pricing the entire homogeneous presentation rather than a particular rewrite. The [carry conductor](https://github.com/eliottcassidy2000/math/blob/e690b50f874438728e30f333f849cef455676dc7/research/roth-first-witt-carry-exact-conductor.md) concerns repair of slope reads, rather than the normal zero on w=0. [Coefficient descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/coefficient-descent-vs-witt-truncation/README.md) explains why passing to the splitting field here does not substitute for the [cross-prime comparison](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md).
