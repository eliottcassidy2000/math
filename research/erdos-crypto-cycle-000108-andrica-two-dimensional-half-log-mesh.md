# 000108 — one-sided two-dimensional Andrica certificate removes half of the sampling logarithm

Cycle 175/223. Pure analytic arithmetic. Earlier cycles reduced Andrica to finite-height one-sided signed zero control. This step reduces continuum verification to named samples and improves the source-coordinate scale by a square root, without assuming a lower bound on the signed sum.

Set S(y,T)=Σ_(|γ|≤T)e^(iγ y), y=log x. Real by conjugation. Let N(T) count both signs with multiplicity. At fixed T,
|∂²_y S|≤Σγ²≤T²N(T).
If samples at both ends of an interval of length δ satisfy S≤cT, their linear interpolation does too, and the interpolation remainder gives
S(y,T)≤cT+T²N(T)δ²/8.
Proof: add the quadratic M(y−a)(b−y)/2 to the chord, M=T²N(T); the difference is concave in the required direction by the second-derivative bound and is nonnegative at endpoints. Hence spacing δ≤sqrt(8ε/(TN(T))) is enough for an εT error. By contrast first derivatives and a nearest sample demand spacing O(ε/(T log T)). Since N(T)=O(T log T), the new spacing is O(√ε/(T√log T)). The square-root improvement is possible with only upper data because the two chord coefficients are nonnegative.

For variable T and fixed y, a second elementary roof uses both endpoint samples. On an interval [A,B] with no ambiguously included zero jumps, S(y,T)≤min(S(y,A)+N(T)−N(A), S(y,B)+N(B)−N(T)). If the endpoints satisfy S≤cT at their own heights, summing these two candidate bounds proves
S(y,T)−cT≤[N(B)−N(A)+c(B−A)]/2,
where the c(B−A) term is a safe absolute bound. This uses no zero-spacing conjecture. Demand interval mass N(B)−N(A)+c(B−A)≤2ε A. Large jumps can be represented by the two one-sided samples at the same height; the gap between those states contains no actual intermediate state. For such a jump compare the actual value directly, not by linear interpolation. All other intervals can be formed greedily. In each dyadic height range [H,2H], split with threshold 2εH, and isolate jumps exceeding εH. Each completed nonterminal grouping either has mass ≥εH or is adjacent to an isolated large jump; the number of endpoints is O(1+[N(2H)−N(H)+cH]/(εH))=O(log(H+2)/ε). This is an exact rank-based mesh using the actual zero counting function.

## Conditional all-Andrica from discrete inputs
For every dyadic X≥4·10¹⁸ (start X=4·10¹⁸ and repeatedly double), bracket sufficient heights in
[√X/log(2X), √(2X)log³(2X)].
Make the height mesh above with c=.3125 and ε_T=.0025. At each listed height (including one-sided endpoint values where necessary), make a grid covering y∈[log X,log(2X)] with maximum spacing sqrt(8ε_y/(TN(T))) using ε_y=.0025; use N of the actually included list. Require ONLY S(y_i,T_j)≤.31 T_j at these discrete inputs. The positive chord yields .3125 at every y on each sampled height, and the height roof raises that to at most .315 everywhere. Invoke cycle 107: RH plus these discrete sample inequalities gives all Andrica. No claim the samples actually satisfy .31 is made.

The number of y samples per height is O(1+T√log(T+2)/√ε_y). There are O(log H/ε_T) height endpoints per dyadic H bracket, so summing the geometric progression of H yields O(B log^(3/2)(B+2)/(ε_T√ε_y)), B=√(2X)log³(2X), or O(√X(log X)^(9/2)) at fixed tolerances. The first-derivative version gives O(√X(log X)^5): the chord roof eliminates a half-log without any lower control. These sample counts do not claim an efficient implementation of a single sample or remove the substantive arithmetic difficulty.

## Connections
* [Nemenyi true-prime growing-depth coarse mesh](./nemenyi_gilbreath_actual_prime_coarse_mesh_growing_depth_20261215.md): coarse mesh must have a certified interpolation tariff between retained states.
* [Twin-deficit sampled compact window with sharp mesh noise](./twin-deficit-sampled-compact-window-sharp-mesh-noise.md): measure discretization separately from arithmetic error.
* [Kaczynski quartic mesh for a RH criterion](../05-knowledge/results/kaczynski_bring_rh_quartic_mesh_20261214.md): sampling can widen only when regularity controls intermediate sites.
* Weil's named zero-count rank and Hardy's square/pronic cutoff suggest a two-endpoint certificate rather than a one-sided nearest-sample check; the second derivative gives the exact resource saving.
