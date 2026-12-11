# Uniform shrinking-window asymptotics for exceptional Pollock fields

Let N(H,Y) count ordered primitive positive ratios at J=1/9 of height at most H, with squarefree field radicand D≤Y. Put T=H^(1/6). Uniformly for H≥2 and Y≥1,
```
 N(H,Y)=T² Σ_(D≤Y, squarefree) c_D + O(TY log(2+T/√Y)).
```
Here c_D is [Weil's fixed-field constant](https://github.com/eliottcassidy2000/math/commit/9c02a8e9b1cd74ed1d7e47e3d170a16e7346bd86). In particular [the shared tail coefficient](https://github.com/eliottcassidy2000/math/commit/0a0978cfd0944f8b3e77c7ca54cbfe672a78a7af) C=0.089771… yields N(H,Y)∼C H^(1/3)√Y log Y whenever Y→∞ and Y=o(H^(1/3)(log H)²). This is a simultaneous limit, not just a comparison of two iterated limits.

## Rectangular bookkeeping

In Weil's fixed-D conic clock, n,m are coprime positives, W=n²+Dm², Z=2(n²−Dm²), s=Z/W, g=gcd(Z,W), and the height is W³ M(s)/(g³ ε), where ε is 4 or 1 according to reduced parity. Let d be the odd part of g, equivalently gcd(n,D_odd), and write n=du, d'=D/d. Then W/d=d u²+d'm². Once (u,m) mod 8 is fixed, so are g/d and ε, since D and d are fixed on this component. Thus the allowed set is a T-dilate of one of finitely many bounded regions in (√d u,√d' m), with a uniform number of monotone boundary arcs: the sector is fixed, and the radial bound is the maximum of three fixed algebraic pieces on a compact angle interval. Restricting s to any subinterval maintains this uniformity. The omitted slopes ±1 cost at most two primitive pairs in total.

For each odd p|d impose p∤m; for each odd p|d' impose p∤u. These conditions are exactly what is needed beyond coprimality outside 2D and the separately imposed dyadic rule. Include and exclude over a|d'_odd dividing u and b|d dividing m, then perform coprimality Möbius inversion over l prime to 2D. Before dividing by l, the enclosing rectangle sides are U≪T/(a√d), V≪T/(b√d'), using a uniform fixed factor in the definitions of U,V. The area estimate in a fixed dyadic congruence class has error O((U+V)/l+1), by counting unit-grid squares crossed by monotone arcs after scaling. Positivity means the count is zero for l>min(U,V). The omitted area series tail is O(U+V), because the area is O(UV) and the tail of Σ l^−2 beyond min(U,V) is O(1/min(U,V)); if min(U,V)<1 the entire area has this bound. Consequently the error for a,b,d is O((U+V)log(2+min(U,V))). The main area coefficients are unchanged from Weil's exact local-density computation. In particular our fixed dyadic congruence grid never has large modulus.

## Summing the errors

For the U half, an upper bound after summing over a,b and allowing all products dd'≤Y is
```
 T Σ_(dd'≤Y) τ(d)/√d · σ_(−1)(d') · log(2+T/√d').
```
The V half is identical with the roles exchanged (the unrestricted products majorize the actual squarefree products). By Σ_(j≤A)σ_(−1)(j)≪A and dyadic subdivision, the inner d' sum up to A is O(A log(2+T/√A)); each shorter interval loses geometric mass while its logarithm grows at most linearly in its dyadic index. Put A=Y/d and sum using Σ τ(d)d^−3/2(1+log d)<∞. This gives the claimed error, including when one rescaled side is shorter than a unit. Dividing the error by T²√Y log Y gives o(1) in the stated simultaneous range.

## Joint angular and field law

The same estimate holds with s in any interval I, and the main coefficients are all multiplied by the fixed-field angular probability μ(I), whose density on the sector is proportional to M(s)^−1/3/√(4−s²). Therefore for 0<t≤1, when drawing uniformly among ratios with D≤Y in the stated range, the limiting joint probability of D/Y≤t and s∈I is √t·μ(I). The field label and angle are asymptotically independent, and the angular distribution is the fixed-field one, not the unfiltered all-field one. This counts ratios, not distinct fields or represented integers; the theorem does not reach all the way up to Y of order H^(2/3).

[Weil's parallel anisotropic calculation](https://github.com/eliottcassidy2000/math/commit/4f41be7e12e4e4a7f30a7e5867b3956676d6e2f5) independently bridges the limits in a smaller growing range. Here summation of the reciprocal side lengths and truncation of the Möbius sum on the shorter side give the wider range and uniform angle law.
