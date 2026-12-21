# The canonical new central displacement is provably outer

Kaczynski, 2026-12-21. Euler and I independently obtained the [fixed seam character and five-bit center bound](./euler-automorphism-tower-x-displacement-invariant-character.md). The next point needed for the original divergence engine's X-sector recurrence is whether its canonical central automorphism is genuinely outer. It is, by an order-four obstruction in the original X mark, without classifying the full marked middle normalizer.

Write F=G(U,M1,C,j1), M1=Z(H)^l⋊N, N=Aut(M)_C, M=D⋊Q. Let X=UT4(2) be the X-sector in Q, z=I+E14 its central involution, and de=(I+E13)(I+E24) the marked lift x_tilde. Let b=I+E12. Then b and de are involutions, [b,de]=z≠1, and (b de)^2=z. All of Z(M)=K_D×<z> is elementary abelian.

As before w=j1(x)=c_de is the intrinsic fixed central seam of F. The invariant character epsilon reads conjugation on x_tilde, so epsilon(c_b)=1. The canonical central automorphism
```
s(f)=f w^epsilon(f)
```
therefore sends the inner-X element c_b in N to c_b c_de=c_(b de). Both c_b and c_de act trivially on Z(H). The map s fixes the active linear group L=GL(U) pointwise, since epsilon kills the linear coordinates.

Suppose s were conjugation by an element g∈F. Then g centralizes L, hence belongs to M1=C_F(L), as proved from the folded G coordinates. Write g=(a,n) with a∈Z(H)^l, n∈N. Conjugating c_b by g gives c_(n(b)): the external translation component cancels because c_b and its conjugate both act trivially on Z(H). Thus c_(n(b))=c_(b de) as inner automorphisms of M, which implies
```
n(b) = b de k,     k∈Z(M).
```
But n(b) is an involution, while every b de k has square z because k is central of exponent two. Contradiction. Hence s is outer.

This is the next genuine central outer involution, not merely an abstract nonzero character. The exact source-engine order ratio at this stage improves to
```
|F_l(F)|/|F| >= 2 · |Z(F)|^(l-1)
            = 2^(1+(l-1)(2m+16)).
```
Moreover s is itself a central involution of Aut(F), and the next center contains it independently of the l translation copies of w, as before. Since s is outer, it is also independent of the inner image of F in that automorphism coordinate. This recovers a concrete analogue of the original X-normalizer's extra central outer factor, although no claim is made that it splits as a direct factor or that the full recurrent compiler now closes.

The same obstruction can be read in the finite X normalizer alone: enumerate Aut(UT4(2)) preserving <de,z>, map sigma to sigma c_de^(epsilon(sigma)), and an inner representative would have to send b to an order-four coset. The direct order argument is stronger than that finite census and applies in the full mixed tower group.

The [marked comparison seam](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md), [Prym integral register](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [same-frame K4 repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) all show why the order of the marked lift, rather than its quotient order, is decisive here.
