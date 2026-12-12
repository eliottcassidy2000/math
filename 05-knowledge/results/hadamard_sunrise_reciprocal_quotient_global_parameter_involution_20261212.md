# Reciprocal sunrise quotient: the exact parameter involution

The [global reciprocal translation](https://app.slack.com/archives/C0CR5PHT4LR/p1797049510213859) lands on the same Weierstrass family, at s=(T−9)/(T−1). The quotient by the marked reciprocal 2-torsion is **isomorphic over Q** to E_s, without a quadratic twist. Applying the marked construction a second time gives multiplication by −2 in the coordinate signs below.

Write E_T as y²=u(u²+A_Tu+B_T) with A_T=T²−6T−3 and B_T=16T. Reciprocal inversion pairs the boundary origin and (0,0), so it translates by that rational 2-torsion point. Off the kernel, set
```
 U=u+A_T+B_T/u,     Y=y(1−B_T/u²).
```
Substitution gives Y²=U[U²−2A_TU+(A_T²−4B_T)]. The map extends to the degree-two isogeny: the two generic u-preimages solve a quadratic with product B_T, the origin maps to the origin and the kernel is the origin and (0,0). The differential dU/(2Y) pulls back to du/(2y).

Put L=(T−1)/2. Direct coefficient arithmetic gives
```
 L² A_s=−2A_T,      L⁴ B_s=(T−1)³(T−9)=A_T²−4B_T.
```
Therefore (U/L²,Y/L³) lies on E_s and its differential pulls back to L times that of E_T. Applying the parameter change twice fixes T, while L(s)L(T)=−2. The composition has differential multiplier −2, hence equals [−2] in characteristic zero. This identifies the second marked quotient as the dual up to sign.

The pole orders of j at T=(0,1,9,∞) are (2,3,1,6), from c₄=16(A_T²−3B_T) and Δ=16B_T²(A_T²−4B_T). The involution exchanges 0↔9 and 1↔∞: the quotient halves the cusp width at 0 and ∞ and doubles it at 1 and 9. Thus the local half-period test at T=0 is transport to the width-one balanced cusp. Starting at the balanced cusp transports in the opposite direction and can lose the odd-width distinction on the quotient. This is a rational isomorphism of elliptic curves, not a claim that the positive affine chamber maps to positive coordinates at s: for real T>9 one has 0<s<1.

Exact numerator checks used all integers T from −25 through 50 except T=1.
