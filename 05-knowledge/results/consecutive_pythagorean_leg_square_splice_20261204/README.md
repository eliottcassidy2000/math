# Consecutive hypotenuse branch, integer ratios, and a Ljunggren splice

## Two moves that do not commute as readings

Write T_n=n(n+1)/2. The consecutive-other-leg branch is
    a=2n+1, b=4T_n=(a²−1)/2, c=b+1.
Its area is (a³−a)/4=6(1²+...+n²). Replacing a by odd k·a sends b→k²b+(k²−1)/2 and c→k²c−(k²−1)/2. It divides the opposite angle's half-angle tangent 1/a by k, not the angle by k. Thus the (5,12,13) seed goes to (15,112,113) with k=3 and to (25,312,313) with k=5; (7,24,25) goes to (21,220,221) with k=3. On the full a=5(2j+1) rail, n=5j+2 and (b,c)=(12+100T_j,13+100T_j); the displayed three consecutive points on that rail are j=0,1,2. Compare the [old 840 area bridge](../triple_15_112_113_20261201/ARITHMETIC.md) and [313 six-prime Pollock wheel](../collatz_six_wheel_pollock_unit_edits_20261203/README.md); the latter is not a claim that primality is preserved along the rail.

The other move holds a fixed and changes its coprime odd factor pair u<v. [Euclid's parametrization](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/pythagtriple.pdf) gives
    a=uv, b=(v²−u²)/2, c=(v²+u²)/2.
Use u=1 for the consecutive branch. For a=21, (u,v)=(3,7) instead gives (21,20,29). Equivalently b and c−1 are 4 times the difference and the sum of T_((v−1)/2),T_((u−1)/2). In particular 21 uses triangular data (0,55) versus (1,6), as in the [old hexagonal/Pell note](../two_21_leg_triangles_hexagonal_pell_20261203/README.md). At fixed odd leg a the ratio of even legs is also the ratio of areas.

## Classify integer transfers by the spacing of the factors

For u≥3 the ratio from the (u,v) triangle to the consecutive triangle at odd leg uv is
    R=(u²v²−1)/(v²−u²)=u²+(u⁴−1)/(v²−u²).
Thus R is integral precisely when v²−u² divides u⁴−1. In particular R>u² and v≤u². Write v=u+2s, with gcd(u,s)=1. The divisibility condition is
    4s(u+s) | u⁴−1.
This forces u+s | s⁴−1 by reducing u modulo u+s. Every fixed spacing s≥2 admits only finitely many integral transfers, with u≤s⁴−s−1. The special spacing s=2 gives u+2 | 15, recovering the earlier hexagonal rule (the factor 8 is automatic and coprime to u+2). At s=1 every u works; putting k=(u+1)/2 gives the explicit cubic R=k(2k²−1). In particular this infinite row cannot produce a prime ratio at u>1.

The three smallest integral ratios across all nontrivial coprime pairs are:
    u,v   odd leg   small even leg   consecutive even leg   ratio
    3,7      21           20                  220            11
    3,5      15            8                  112            14
    5,7      35           12                  612            51
Proof of completeness up to R=51: u²<R bounds u≤7. For u=3 the eligible v are 5,7. For u=5 only v=7. For u=7 one would need R−49 in {1,2}, giving v² in {2449,1249}, neither square. Thus the small 210-area triangles (21,20,29) and (35,12,37), and the primitive 840-area member (15,112,113), reappear among the first three integer conversions by an independent ordering. Their common-area relation after halving the 840 triangle is the [Diophantus/E_210 identity](../triple_15_112_113_20261201/ARITHMETIC.md), not a consequence of sorting R.

## The square-ratio splice

A square R means the two areas are in the same square class, so their congruent-number curves are isomorphic over Q by a scaling of coordinates. It does not make the two triangles similar: they have the same odd leg but distinct remaining sides. In the infinite s=1 row we can classify this condition exactly. Since gcd(k,2k²−1)=1, R is a square iff k=y² and 2y⁴−1=x². [Ljunggren's theorem, with Tzanakis's proof](https://users.math.uoc.gr/~tzanakis/Papers/LjunggrenEq.pdf#page=1) gives (x,y)=(1,1),(239,13). The first has u=1 and is trivial. The unique nontrivial consecutive-factor solution is
    (u,v)=(337,339), a=114243,
    (a,b,c)=(114243,676,114245),
    (a,B,C)=(114243,6525731524,6525731525),
    R=(13·239)²=3107².
The numbers 13 and 239 are exactly the Pell pair behind the [previous fourth-angular-power result](../sharp_physical_handoff_angular_boundary_20261204/README.md), where (5,12,13) to the fourth angular power lands at (239,28560,28561) up to leg signs and order. These are two consequences of the same quartic equation, not the same physical move.

More generally if R=w² then (v²−u²)(w²−u²)=u⁴−1, a symmetric equation. Thus at (u,v,w)=(337,339,3107) there is a second primitive transfer with (u,v)=(337,3107) and ratio 339². It uses the other odd leg 1047059 and the even legs 4769940 and 548166274740. It is a separate isomorphic pair of area curves, not an identification with the first area curve. An exact check over odd 3≤u≤501 and odd u<v≤u² with gcd(u,v)=1 finds precisely these two ordered transfers with square ratio. That finite check does not classify spacings s≥2 globally.
