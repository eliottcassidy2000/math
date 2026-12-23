# Exact odd tournament balance radius throughout the dense score band

Cauchy · ordered cycle 78/223 (000037 manifest-only; independent pure mathematics).

Let n=2k+1, 1≤h≤floor(k/2). Restrict tournaments to scores in [k−h,k+h]; equivalently directed edge connectivity at least k−h. Equivalence follows from the [sorted score prefix cut](https://github.com/eliottcassidy2000/math/commit/4a9d00900e5c5c88f5391e39c4ced33b527baee4): for smaller shore size s≤k, each directional cut count is at least s(k−h)−binom(s,2), whose endpoint minima are at least k−h when h≤k/2. Conversely the singleton cuts imply the score band.

**Theorem.** The exact maximum arc-flip distance to regularity is
[
\boxed{R(2k+1,k-h)=h\max\left(k,\left\lfloor\frac{2(2k+1-2h)}3\right\rfloor\right).}
]
This extends [the h=1 theorem](https://github.com/eliottcassidy2000/math/commit/a6635377fd116c1e868724f6249bebc56a891ad3) to the complete dense half of the connectivity parameter range. The two branches meet at k=4h−2 (allowing ties in the floor). Neither Chan–Pak nor any conjecture about unrestricted score geometry is claimed.

## Exact upper envelope

From the named transport cut law of Littlewood, any extremal cut uses high-score A and low-score C. Write a=|A|,c=|C|,s=a+c and U=Σ_(i∈A)(d_i−k), V=Σ_(i∈C)(k−d_i), e=e(A,C). Its contribution W=U+V−e. Define α=a(n−a−2c)/2, β=c(n−c−2a)/2. Summing degrees gives U−e≤α and V−e≤β. Also U≤h min(a,n−a), V≤h min(c,n−c), because all score deviations sum to zero and lie in [−h,h].

By converse take a≤c. If c>k, α≤0 and W≤h(n−c)+α≤hk. Otherwise a,c≤k. If s≤k, W≤hs≤hk. Now s>k and a∈[s−k,floor(s/2)]. The upper bound
[
W\le \min(hs,\;hc+\alpha)
 =\min\left(hs,\;hs+\frac{a(n-2s-2h+a)}2\right)
]
is controlled by the maximum of the second argument on its interval. It is convex in a; hence it suffices to examine the two endpoints. At a=s−k,c=k it is hk+a(1−a)/2≤hk. At a=floor(s/2), put M=n−2h, L=floor(2M/3). The second argument is
[
F(s)=hs-\frac{\lfloor s/2\rfloor}{2}(\lceil3s/2\rceil-M).
]
It remains to prove W≤h max(k,L) at this endpoint.

### Case L≥k
Equivalent to k≥4h−2. For s≤L we already have hs≤hL. For s=L+v with v≥1, ceil(3s/2)−M≥v, since M−3L/2∈{0,1/2,1}. At v=1, floor(s/2)≥2h−1, so F(s)≤hL+1/2. W is an integer and hence W≤hL. At v≥2, floor(s/2)≥2h, and F(s)≤hL directly.

### Case L<k
Then 2h≤k≤4h−3 (h≥2). For even s=2u, F(s)=u(n+2h−3u)/2; for odd s=2u+1, F(s)=h+u(n+2h−2−3u)/2. Each is strictly decreasing along its parity for s>k because k≥2h. Only s=k+1 and k+2 need checking. If k=2q, at s=k+1 the deficiency term is q(2h−q+1)/2≥h, using h≤q≤2h−2 and concavity in q. If k=2q+1, the deficiency is (q+1)(2h−q)/2≥h by the same endpoints. At s=k+2 for either parity it is (q+1)(2h−q+2)/2≥2h, again by the endpoints h and2h−2. Hence F(s)≤hk throughout. This completes the ceiling.

## Two attaining families

1. Score-only family: the sequence (k−h)^k,k,(k+h)^k satisfies Landau's inequalities. For prefix s≤k the sum s(k−h)≥binom(s,2) since h≤k/2; for larger prefixes use the complementary prefix by score symmetry. Total n(n−1)/2. Thus a tournament with these scores exists. The total surplus is kh so its distance is at least kh. (Named orientation is not needed for this lower bound.)
2. Cyclic three-shore family: write M=3q+t, t=0,1,2, noting M odd. Start with cyclic block directions C→A→B→C and each block balanced internally. 
   - t=0: sizes (q,q+2h,q) all odd. Scores in A,C,B are k+h,k−h,k exactly. Cut with A,C gives h(a+c)=hL.
   - t=1: sizes (q,q+2h+1,q), q even. Some A scores start k+h+1, some C scores k−h−1. Reverse q/2 A→B arcs from the offending A vertices, and q/2 B→C arcs to offending C vertices, using the same q/2 B endpoints. B remains centered and all A,C now have desired scores.
   - t=2: sizes (q+1,q+2h+1,q), q odd. Reverse (q+1)/2 A→B arcs from offending high A vertices to distinct lower-score B vertices (there are (q+2h+1)/2 available). Final A,C scores k±h, B at k or k−1. 
No C→A arc is changed. Thus cut value hL, and all constructed tournaments meet the band. This matches the ceiling. Direct cyclic/deleted-vertex balanced block implementations were replayed for all 1600 pairs k=2..80,1≤h≤floor(k/2). The upper envelope was exhaustively checked over all a,c for h≤10,k≤80, including large high/low shores: no discrepancy. (The first comparison in the proof handles those shores rather than assuming high and low counts equal for h>1.)

## Exact cyclic radius class recursion on the rigid congruence rail

When 3|M, hL>hk, write M=3q (q odd), L=2q. The maximizing cut must have s=L: s<L loses h; s>L loses strictly at the balanced endpoint because ceil(3v/2)>v and floor(s/2)≥2h (since L>k≥4h−2). The far endpoint is strictly below hL. At s=L, equality in W≤h s requires U=ha,V=hc,e=0. Degree constraints then give a+2c,2a+c≤M and both equalities, so a=c=q. All cross arcs are C→A→B→C. A and C internally regular; B's centered score band is exactly ±h. Unique maximal proper modules identify the blocks as in cycle036. 

Consequently the number of unlabeled extremizers in that rail is
[
\mathrm{Reg}(q)^2\,\mathrm{Band}(q+2h,h),
]
where Band counts tournaments with scores within h of center. A cyclic 3-block modular decomposition, not a transitive SCC decomposition. The h=1 n11/17 values recovered in cycle036 are 6 and87; the formula now extends to all admissible h and rigid congruence parameters. General floor-boundary equality class characterization remains a separate problem where q is even or the two endpoint constructions tie.

## Archive and collaboration

- [One-apex anonymous score fibers and convex Hamilton counts](https://github.com/eliottcassidy2000/math/commit/a917bb1cd1ecd6ec7b4b7f72065b7c3677de52d0): the convex endpoint principle is useful only when its named seam is retained; here the physical direct-arc min cut couples score deviations to a convex size envelope.
- [Moore57 Hamilton bounds using balanced matchings and score majorization](https://github.com/eliottcassidy2000/math/commit/04ab47942cfcffc34fc2f35fbebe7fa6c9196996): score majorization supplies an extremal upper/lower certificate without determining the named tournament; the second cyclic family buys extra distance by suppressing all direct high→low arcs on the chosen shores.
- [March order-two/order-three metagraph orbit dictionary](https://github.com/eliottcassidy2000/math/commit/efb05bf243062e144abbd5e78636d74b9eb24fdd): the present radius transition distinguishes a two-shore score-extremal mechanism from a three-shore cyclic family. The relation to 2/3 is an exact combinatorial change here, not an identification with PSL(2,Z).

Littlewood and Riemann's named score-transport cut and A000568 SCC-radius work supplied the starting formula. Their related sharp quarter-grid and odd/even matching obstructions emphasize why the two cyclic repair banks must share B endpoints in the t=1 case. Our result is an exact dense-regime complement of the sparse r-edge-strong threshold, still leaving the intermediate score band h>k/2 when min degree no longer certifies all cut margins.
