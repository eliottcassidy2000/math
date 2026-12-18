# Fourteen distinct slots fill a cubic-length interval with both lower moments fixed

There is a fixed-slot interval bank. For every sufficiently large even H it gives a consecutive interval of **length 4H³+O(H²)** of shifted tetrahedral totals, all at the same index sum and squared sum, using **fourteen pairwise distinct positive indices**. Their collective sum is O(H). Consequently an interval of length M can be realized at cube-root height with a **fixed fourteen-slot budget**; the [log-log construction](https://github.com/eliottcassidy2000/math/blob/5099541cef56b80fc15dc3885d81283ac82cdb82/research/pollock-scalable-eight-slot-chain-loglog-distinct-bank.md) is not a lower bound. Varying H also covers all sufficiently large integers by fourteen distinct positive tetrahedral values. This is not presented as an improvement to the best unrestricted summand bound, and it does not prove Pollock's five-term conjecture. The extra condition is a *full consecutive interval in a single two-moment fiber*.

## Two ternary stars and one moving pair

Set m=20H, d=4H+2, R=160H². Use a moving pair at center m+d with positive offset t≤H, three fine pairs at center m+1 with offsets whose squares sum to η, and three balancing pairs at center m with offsets whose squares sum to R−t²−η. Thus the fixed moments are
```
S = 2(m+d)+6(m+1)+6m,
Q = 2(m+d)²+6(m+1)²+6m²+2R.
```
With F(x)=(x³−x)/6, the cubic total is exactly
```
C + d t² + η,
C = 2F(m+d)+6F(m+1)+6F(m)+mR.
```
This is the [reflected-star identity](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md) at three different centers. The two independent ternary completions absorb respectively the fine adjustment and the remaining fixed square moment.

Allow η in [70H²,140H²]. Both square radii then have size comparable to H². Require both residues modulo eight to be in A={1,2,3,5,6}; this guarantees three-square admissibility and removes arbitrarily deep powers of four. Since H is even, d≡2 and R≡0 mod 8. The following small table gives one t residue (modulo eight, so its square stays fixed), and one η residue, for each desired residue of dt²+η:
```
output       0  1  2  3  4  5  6  7
t mod 8      1  2  0  0  1  0  0  1
η mod 8      6  1  2  3  2  5  6  5
other norm   1  3  6  5  5  3  2  2
```
For each column, advancing t by eight advances dt² by at most (4H+2)16H <70H² for large H. The fine η progression has width 70H²−O(1). Hence these progressions overlap and form a single progression at that output residue. The first positive t is at most eight and the last is at least H−7. In particular **all** columns contain their respective residues throughout
```
[C+71H², C+d(H−8)²+139H²].
```
This is one genuine consecutive interval and proves the stated length. It uses one fixed S,Q and does not graft together different moment fibers. As H runs over the large evens these intervals overlap: their starting polynomial changes by O(H²), while their lengths grow like 4H³. The starts eventually increase and go to infinity.

## Ensure that every output uses distinct positive indices

Apply the [large-core direction theorem already used for the marked three-square box](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md), ultimately [Duke–Schulze-Pillot](https://www.math.ucla.edu/~wdduke/preprints/lattice2.pdf). Each admissible radius here is large and not divisible by four. For any fixed collection of small positive-orthant spherical patches with disjoint coordinate-projection intervals, every sufficiently large such radius has a three-square vector in each patch. Choose all magnitudes nonzero and pairwise distinct within each patch. To place the fine pairs, at most two forbidden magnitudes come from the indices of the moving pair; three patches suffice to avoid them. To place the balancing pairs, the already used eight indices forbid at most eight magnitudes; nine patches suffice. The radius bound puts all offsets below 12H while all centers are at least 20H, giving strict positivity. The distinctness proof uses the shape of a *marked* local read in the sphere and never changes S,Q.

By the [five-family affine moment dictionary](https://github.com/eliottcassidy2000/math/blob/b4ad7daf6023fd82fdda1e2f138837ad6c0abc8d/research/pollock-fixed-height-octahedral-cubic-rails-from-tetrahedral.md), the very same fixed fiber gives corresponding arithmetic progressions for the other four solids. The [five-slot fixed-moment obstruction](https://github.com/eliottcassidy2000/math/blob/853c2e16af08ea18fada1beda302bab9ec4eabcc/research/pollock-fixed-moment-fiber-slot-and-parity-obstruction.md) remains: fourteen is not five, and no claim of optimality for fourteen is made. The [Petersen pairing-plane tube calculation](https://github.com/eliottcassidy2000/math/blob/e933cc67a7166df4be856a8071aeac3ecebb60f8/research/pollock-petersen-pairing-planes-exact-neighborhood-mass.md) identified the transverse deficit of a single cancellation geometry. Here a second ternary star provides a physical way to use those otherwise missing adjustments.

```js
const A=[1,2,3,5,6], T=[1,2,0,0,1,0,0,1], E=[6,1,2,3,2,5,6,5];
for(let j=0;j<8;j++)if((2*T[j]**2+E[j])%8!==j||
 !A.includes(E[j])||!A.includes((16-T[j]**2-E[j])%8))throw Error(j);
```
