# Two honest gluing tests: the signed 21 wall and the 45 Petersen coordinates

## The CRT wall is repaired by exactly the Baer involution

Over 21, +2 has no square root at 3; -2 has no square root at 7. The mixed signs select the unique scalar epsilon=8, characterized by epsilon=-1 mod 3, +1 mod 7. It is an involution, and 2epsilon=16 has roots 4,10,11,17 mod 21. This is exactly the scalar previously identified as the Baer/Frobenius action on the cyclic 21-point group of the curve over F4 with seven rational points. Local signs can thus be glued as a *nonconstant involution*, not as a single global plus or minus.

At every modulus 7*3^s the unique epsilon_s with those signs at their full prime-power depths still exists. The square roots of 2epsilon_s lift, two at 7 and two at 3^s, by the simple-root Hensel argument. But the identification with scalar Frobenius does **not** lift on a faithful cyclic 3^s-coordinate for s>=2. Since #E(F4)=7, Frobenius pi has trace -2 and satisfies pi²+2pi+4=0 by the [Frobenius characteristic equation](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec_full.pdf#page=92). If pi acted by -1 at a point of exact 3^s order, this equation would give 3P=0. Similarly at a point fixed by pi it gives 7P=0. This isolates exactly why the CRT scalar identification has height one at 3.

The *matrix* does lift. Put N=pi+1. Then N²=-3 exactly. On the 3-adic Tate module N has determinant 3; its Smith valuations are (0,1). For N^j the Smith valuations are (floor(j/2),ceil(j/2)). Thus on full E[3^s] the kernel of the j-step map has size 3^min(j,2s). One step erases a ternary digit; a pair of steps erases one digit from **each** of two coordinates. In projective scalar language -(N/2)^2=3/4 is exactly the magnitude of the two-halving rail, while (N²/2)^2=9/4 is the different, once-per-pair normalization. Keeping the sign distinguishes them; neither operator is a theorem about actual integer offsets following the rail.

## A literal 45-coordinate Petersen dictionary, with an orientation obstruction

Let V be the ten duads of a five-set (Petersen vertices). Adjoin one marked label infinity. There is a canonical S5-equivariant bijection between the 45 *unordered pairs* of V and the 45 edges of KG(6,2):
- a disjoint pair of duads stays itself (15);
- the intersecting pair {ij,ik} goes to the disjoint pair {infinity i,jk} (30).

The inverse reads off whether infinity is used, then either keeps both duads or recovers their common label. More generally, for an n-set this gives binom(binom(n,2),2)=3 binom(n+1,4) with the same marked map. The bijection transports the **Boolean** complete tournament's arc addresses, not its signed orientation lattice.

There is no equivariant way to erase that distinction, even under A5. An even permutation can exchange the two represented duads on either orbit: for disjoint ij,kl use (ik)(jl); for common-label ij,ik use (jk) times the swap of the remaining two labels. Such elements fix the unordered coordinate but negate the oriented wedge. More globally, an A5 double transposition fixes two of the ten duads and exchanges the other eight in four 2-cycles. Its trace on the unordered 45-coordinate module is 1+4=5; on the 45-dimensional oriented exterior square it is 1-4=-3. Thus the modules are not equivariantly isomorphic even over Q. In characteristic 2 the signs disappear and the marked bijection does identify them.

This is an actual 45-dimensional signed-versus-unsigned comparison with Petersen. It does **not** identify the published 45-wide CRT tensor train with this S5 module; such an identification would have to supply a group action and the correct traces, not just match widths. The genus-zero Ogg list and Mazur's torsion list are different arithmetic tests; the 21 calculation above is a concrete integral height test without appealing to either as a numerical coincidence.
