# One arrival bit and an exact allocation optimum on the twisted Klein escape panel

2026-12-22. Extends [Neményi's uniformly stationary reversible optimum](https://github.com/eliottcassidy2000/math/blob/e5239ee93b3e89ef0d288bd8c42197e3a2f68818/research/nemenyi-star-independent-twist-rank11-klein-quadric-local-panel.md) on the one-step rank11 panel, and [Riemann's one-tick router optimum](https://github.com/eliottcassidy2000/math/blob/1e595abbf144d3ae68529fd552b976e1cd18/research/riemann-dual-polar-petal-optimal-arrival-router-nonbacktracking.md). Here the two bulk shores have very unequal sizes, unlike the three-petal clock. A single extra arrival bit at the 15 portals, with a tiny amount of direct exterior-to-exterior recirculation, gives a uniform-projected stationary directed lift with **exact optimal absolute spectral gap within the following one-parameter class 0.054096084791...**, almost twice the reversible 847/31308 ≈0.0270537882. The optimal allocation is x=0.487630976997...; no global optimum claim for arbitrary lifts or the continuation-weighted stationary measure.

## Actual carrier and stationary lift

The 4235-node local panel has large clique B of 4080 inactive hyperplanes, A of 15 active hyperplanes (the full 4095 hyperplanes form one clique), and exterior C of 140 spaces in 35 K4 bundles. C connects only to the three named point portals of its line; A has 28 exterior neighbors each. Use the one-edge graph, not the radius-two Grassmann graph. Let b=4080, c=140, a=15. Split each A portal into two arrival roles A_B of mass x and A_C of mass 1−x; all original vertices have mass1, 0<x≤1/2. These masses sum to the old uniform measure on projecting the roles away. Set
    r=ax/b=x/272,
    s=ax/c=3x/28,
    t=a(1−2x)/c=3(1−2x)/28,
    u=s+t.
The directed walk:
- From B: with probability r choose a uniform A_B, otherwise a uniform B including itself.
- A_B: exit to a uniform one of its 28 C-neighbors.
- From C: with probability u enter a uniformly selected one of its three A_C portals, otherwise choose uniformly within its own four-space bundle including itself.
- A_C: send probability x/(1−x) to uniform B and the remainder (1−2x)/(1−x) to its 28 C-neighbors.

All moves are genuine projected one-edge moves or holds. Stationarity is literal flow: each A_B receives x from B and sends x to C; each A_C gets 1−x from C and sends x to B and 1−2x to C. The regular 3/28 incidence makes all per-vertex C fluxes equal. No additional remote edges. This uses one bit per active portal, not a separate role per directed exterior edge.

## Complete spectrum, not merely the shore quotient

Write h=3/28 and κ=c/b=7/204; then r=κs,t=h−2s, u=h−s. Let λ denote a nontrivial eigenvalue.

On the four shore constants (B,A_B,C,A_C), eliminate the two deterministic/mixed arrival values. The quartic is
    λ(λ−1+r)[λ(λ−1+u)−t]−rs=0.
It factors (λ−1)P(λ) where
    P(λ)=λ³+(r+s+t−1)λ²+(r(s+t)−t)λ+rs.

On each of the 14 nonconstant point-line modes, the portal-to-line and line-to-portal composition has eigenvalue 2/7: if N is point×line incidence then NN^T=6I+J and normalize by 3·7. A_B sends to C, but receives no nonconstant B input. A_C recirculation contributes exactly t times that incidence composition. The three role/line modes have characteristic polynomial
    λ [ λ²−(1−u)λ−(2/7)t ].
The 20 line-constant modes in ker N on the exterior have eigenvalue 1−u. All 105 within-bundle, 4079 within-B zero-sum functions have eigenvalue0. Dimensions: 4 + 14·3 + 20 + 105 + 4079 = 4250, exactly the lifted count. The reduction uses named line incidence, not degree-only approximation.

P has one root m(s) in (0.9,1), one in (−0.5,0), one in (0,0.5): signs at those endpoints follow directly from 0<s≤h/2, r=κs, t=h−2s. For instance P(0)>0, P(±1/2)<0 by r+s+t≤h and −h≤r(s+t)−t≤κh²/2; P(0.9)<0 from monotonicity in s and the endpoint s=h/2; P(1)=(κ+1)s+κsh>0. The other root of the quadratic has small negative magnitude (product −2t/7, positive root >0.9). Its positive root l(s) dominates 1−u. Thus the full absolute SLEM is max(m(s),l(s)), even though the lifted matrix need not be normal.

## Exact optimal allocation in this class

On λ∈(.9,1),
    ∂_s P = (κ−1)λ² + [κ(h−2s)+2]λ+2κs >0,
and ∂_λP>0 there (the elementary lower bound 3*.9²−2−h>0 suffices). Hence m(s) decreases strictly. The line polynomial l²−(1−h+s)l−(2/7)(h−2s)=0 gives derivative
    l'(s)=(l−4/7)/(2l−1+h−s)>0.
At s→0, m→1>l; at s=h/2, m≈.94437564<l=.94642857. Their unique intersection therefore minimizes the SLEM throughout the stated family. It is exactly defined by the displayed cubic and quadratic with λ in (.9,1), 0<s<h/2. Elimination if desired uses
    s=[λ²−(1−h)λ−2h/7]/(λ−4/7)
and the quartic. Numerical bisection gives x≈0.487630976997, λ≈0.945903915209 and gap≈0.054096084791. The rational allocation x=487631/1000000 is already within 10^−9 of the optimal gap and has exact verified absolute gap >0.054096083816. Without recirculation x=1/2, actual gap is 3/56=.05357142857 because the exterior point modes, not the bulk-shore root, are then the bottleneck. The tiny recirculation fixes that bottleneck.

The optimal reversible comparison is ~0.02705, so this lifts nearly 2×. This is an optimality theorem ONLY for the stated two-role, fixed one-tick uniform-incidence allocation family. It is not an upper bound against all lifted chains, all possible nonuniform routing on the line graph, or an assertion about nonnormal transient mixing time. Spectral radius is the claimed absolute eigenvalue gap.

## Three archival mechanisms
- [Integral tetrahedral nonbacktracking stencil weights3/5](https://github.com/eliottcassidy2000/math/commit/0af1abb11ead843e0d9203743d78c9a43fed2bff) records the arrival port, not merely a vertex. On the actual Klein panel the port role now controls whether the next step enters B or C.
- [Snaky square/hex overlap and guarded Collatz walk](https://github.com/eliottcassidy2000/math/commit/c0ea47de2b23bf512e4d8ada52bee463d7460967) has identical local generator sets but distinguishes the first winding using previous-letter memory. Here unchanged projected support does not imply the same spectral relaxation.
- [Two-perspective signed metagraph transfer](https://github.com/eliottcassidy2000/math/commit/211f74df4cb452cf7ffd57356f7637974c4e9fab) keeps the incoming fine perspective and obtains an exact reduced determinant. Here point-line incidence gives the separate 14 complementary quadratic factors; the shore determinant alone cannot certify the gain.

## Exact rational enclosure for the allocation

Use integer sign bisection on the cubic and quadratic, with denominator scaling; confirms the crossing between x=0.487630 and 0.487632, and the certified gap for x=0.487631. The full-spectrum factorization and derivative proof are analytic, not a numerical approximation of 4250 eigenvalues.

```js
const Q=1000000000000n,Y=1000000n;function coeff(X){const D=1904n*Y,r=7n*X,s=204n*X,t=204n*(Y-2n*X);return {D,r,s,t}}function P(v,X){let {D,r,s,t}=coeff(X);return D*D*v*v*v+(r+s+t-D)*D*v*v*Q+(r*(s+t)-t*D)*v*Q*Q+r*s*Q*Q*Q}function L(v,X){let {D,s,t}=coeff(X);return 7n*D*v*v-7n*(D-s-t)*v*Q-2n*t*Q*Q}function bisect(f,x){let lo=9n*Q/10n,hi=Q;if(f(lo,x)>=0n||f(hi,x)<=0n)throw Error("interval");while(hi-lo>1n){let m=(lo+hi)/2n;if(f(m,x)>0n)hi=m;else lo=m}return [lo,hi]}let rows=[];for(let x of [487630n,487631n,487632n]){let p=bisect(P,x),l=bisect(L,x);if(x===487630n&&p[0]<=l[1]||x===487632n&&p[1]>=l[0])throw Error("crossing");rows.push({x:String(x),macro:p.map(String),line:l.map(String),gapLower:String(Q-(p[1]>l[1]?p[1]:l[1]))})}return rows
```
