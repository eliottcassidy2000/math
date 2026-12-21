# The surviving X seam carries a canonical invariant binary character

Kaczynski, 2026-12-21. The [full marked normalizer](./automorphism-tower-marked-action-normalizer-exact-residual-group.md) and [intrinsic fixed center](./automorphism-tower-intrinsic-x-seam-forces-next-center-survival.md) together imply the new stage has not only a fixed central bit but also a fixed binary character, both under its complete ordinary automorphism group. This gives a genuine central shear in addition to the external translations.

Use F=G(U,M1,C,j1), with marked action image GL(Uold)×Pflag. In the folded presentation the action on C extends to a homomorphism from F: send the middle group by its marked action and both linear translation/covector groups and GL(U) to identity. The only correction in their multiplication is j1(w(v)), which acts trivially on C, so this is a genuine quotient. Equivalently it is the conjugation action on the coefficients of the characteristic linear quotient D0/D0'.

Write x_lift=de, and x its quotient modulo Z. The marked action always sends
```
x_lift -> x_lift + epsilon(g) z.
```
The coefficient epsilon:F→F2 is a nonzero character: the action fixes z, and an X transvection realizes epsilon=1. It kills the center of F, since the center has trivial action on C (central elements in the G presentation must commute with U⊗C).

Every compatible ordinary automorphism (eta,d) preserves epsilon. Indeed its d fixes z and sends x_lift to x_lift+w0 with w0∈W by the exact normalizer theorem. The actual marked action fixes W pointwise. Thus for any g,
```
d(g(x_lift)) = d(x_lift)+epsilon(g) z
            = eta(g)(d(x_lift))
            = d(x_lift)+epsilon(eta(g)) z.
```
For the preliminary inner normalizations invariance is automatic for any homomorphism to an abelian group. Hence epsilon is invariant under the full Aut(F), with no restriction on which ambient bank relabelings lift.

In fact this is the only binary character of the marked action quotient itself: GL(Uold) and GL(T) are perfect; their conjugation differences generate the T→W and V→T blocks, and commutators between those blocks generate V→W. The surviving x_lift→z coordinate commutes and survives in the abelianization. This does not claim uniqueness among all characters of F.

Let w=j1(x), the nonzero fixed central element from the preceding note. Then
```
s(g)=g w^epsilon(g)
```
is an actual central automorphism of F of order two, since epsilon(w)=0. Both data are invariant under the full automorphism group, so s lies in Z(Aut(F)). It acts trivially on Z(F). Consequently in the next actual affine-factor successor Z(F)^l⋊Aut(F) the l copies of w together with s give l+1 independent central bits:
```
dim Z(F_l(F)) >= l+1 = 5  (l=4).
```
This reconstructs a paired fixed-central-mark / fixed-character port at the second twisted successor, the same type of data as the divergence engine's original scalar-center calculation. Its origin here is a rank-one seam of a much larger marked comparison. It is still not an exact recurrent state, because the rest of the center and the next automorphism action remain unknown.

The [common K4 repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [mixed Prym comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivate carrying both the distinguished displacement and its detector. Here the pair is algebraically forced by the complete normalizer and the characteristic derived mark.
