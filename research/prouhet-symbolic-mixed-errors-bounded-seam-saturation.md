# Symbolic wrong-report recovery: the extra ideal seam is killed by z^H

The [mixed-fault divisorial decoder](https://github.com/eliottcassidy2000/math/blob/0ee8058f60fa14f87e3e3c561a17e89c16409d54/research/prouhet-mixed-erasures-and-wrong-reports-divisorial-decoder.md) takes principal gcds of lcms and can forget a nonprincipal ideal such as (2,z). The **unsaturated** ideal decoder nevertheless retains an exact bounded-power certificate. Work in R=Z[z] with target a=(1−z)^k. An honest report at shift h_i is a z^(h_i) u_i, with u_i(0)=±1.

After the disclosed losses, suppose that among the surviving *honest* reports:
* at least t+1 have h_i≤H;
* at every maximal ideal not containing z, at least t+1 of the u_i are units there.

There may be at most t arbitrary incorrect reports. These hypotheses are supplied by the mixed-fault robust libraries: they use the early survivor count, and the step-family unit count away from z. If g_i is the received report, set
```
J = Σ_(T, |T|=t+1) ∩_(i∈T) (g_i).
```
Then
```
(a z^H) ⊆ J ⊆ (a),        (J : z^H) = (a).
```
In particular the extra integral defect in (a)/J is annihilated by z^H, not just by some unspecified higher power. It lives on the zero-slot seam. This conclusion holds for the raw ideal sum before taking any divisorial hull, and it supplies a certificate az^H that can be specialized into any commutative ring.

## Local proof

Every T contains at least one honest report, so every summand of J is contained in (a). Let m be a maximal ideal not containing z. Pick t+1 honest reports with local unit u_i. All their principal ideals localize to (a), so J_m=(a)_m. Now take m containing z. Pick t+1 honest early reports. Their u_i are local units because u_i(0)=±1. Their localized ideals are the nested principal ideals (a z^(h_i))_m, whose intersection contains az^H. Localization commutes with finite intersections and sums, so az^H lies in J at every maximal ideal and hence in J itself.

The colon equality follows: the first containment gives (a)⊂(J:z^H); if z^H f lies in J⊂(a), then a divides f, since z and 1−z are coprime in the UFD. This also gives an exact finite-stage gluing criterion: one need not locate every mixed maximal ideal before normalizing the known seam.

## Sharpness even when the divisorial answer sees no loss

Take t=1 and three honest normalized reports 1,z^H,z^H, together with one wrong normalized report 2. These model the seam after factoring out a; the raw received values may all be multiplied by a. The ideal of sums of pairwise intersections is (2,z^H). Its divisorial hull is (1), but the class of z^(H−1) remains nonzero in the quotient, so z^H is the first killing power. This is a model example for arbitrary honest unit factors, not a claim that the displayed monomials are literal signed Prouhet stencil evaluations. For actual step families the same bound is guaranteed by the local unit assumptions; sharpness within each fixed stencil family may require additional tests.

This is a bounded local-to-symbolic reconstruction statement, not a prime distribution estimate or absolute descent.
