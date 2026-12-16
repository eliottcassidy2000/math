# At most eight sign crossings in the saturated 30-cell negative core

**Conditional on a 397-coclique, 30 negative grid sites, and no bank excess.** This improves [Fermat's even crossing cap of ten](https://github.com/eliottcassidy2000/math/blob/1e74e11a967db4724ce5866f00b97bbda0d82415/research/moore57-core30-positive-root-negative-bridges-and-thirteen-crossings.md), using [Littlewood's sign-cut accounting](https://github.com/eliottcassidy2000/math/blob/fb0d3000758a3121dbbab83972a6d2fdaaf9eb07/research/moore57-397-core30-31-positive-negative-cut-budget.md). It does not exclude this core, the separate 30-cell bank-excess profile, or the 31-cell core.

Use clean lines for the five zero-head rows and columns. Each contains exactly five negative sites. If their 5×5 intersection has h holes, the negative core contains 25−h interior sites, h one-axis wings of each direction, and 5−h corners on two dirty axes. In particular 0≤h≤5. On negative sites set t=0,1,2 for the number of dirty axes and r=1 for a cut site (zero otherwise). Every negative site has at most one positive neighbor, and its negative degree is d=4+t+r. The cited arguments imply the crossing count x is even and x≤10. Assume x=10.

## Two independent counts leave only two holes

Write a for the number of cut wings, b for cut corners, i=10−a−b for interior cut sites, and T=a+2b. Let L count ordered same-line negative pairs on dirty lines. Let Q count ordered pairs of negative sites on different rows and columns that are not joined by a path of length one or two in the negative core. Girth and the line hubs imply all these one- and two-step destinations are distinct and line-eligible. Therefore
```
Q=30·29−200−L−Σ d(v)² = 2h−2T−L.
```
Indeed the clean same-line term is 10·5·4=200, the total t-weight is 10, the sum of t² is 20−2h, and Σr=10. In particular T≤h.

Let I be the noncut interior and F the number of edges from the cut into I. Every cut vertex has at least 4+t neighbors in I: its negative one- and two-step radius allows at most one unit of excess among its negative neighbors, so all but at most one neighbor have t+r=0. Thus F≥40+T. Let P be the number of unordered same-line pairs among the ten cut vertices. No such pair can share a negative neighbor, and any other pair can have at most one. The degrees into the cut of the |I|=25−h−i interior noncut sites are at most four; summing binom(d,2)≥3d−6 yields
```
P ≤ 45 − 3F + 6|I| ≤ 15+3a−6h.
```
There is also a lower bound counting the wings with, not apart from, the interior: the cut has i+a_R sites on the five clean rows and i+a_C on the five clean columns, where a_R+a_C=a. The inequality binom(m,2)≥m−1 gives
```
P ≥ 2i+a−10 = 10−T.
```
Combining, 6h≤5+4a+2b≤5+4h−6b. Hence h≤2, b=0. The same bounds force a=h when h=1 or 2 (also when h=0), so T=h and Q=L=0. In particular every dirty line has at most one negative site, and every eligible pair is reached.

## Zero or one hole is impossible by corner parity

A corner is noncut. Its degree is six; it cannot neighbor any cut site because a cut site has only one unit of allowance and a corner uses two. It shares no line with another negative cell by L=0. Saturation says the degree sum around it is 29, so
```
Σ_(negative u adjacent to the corner) [t(u)+r(u)] = 29−24=5.
```
Only noncut wings contribute odd terms, so every corner must neighbor a noncut wing. At h=0 there are none. At h=1 there are four corners but only one noncut wing (the other wing is cut). A noncut wing has degree five and at most 25 eligible other sites after removing its four clean-line mates. It can neighbor at most two corners (each consumes two units beyond the baseline 20). It cannot service the four corners.

## Two holes are impossible by a marked commutator

Here a=2,b=0 and P≤9. Let A be negative-core adjacency, g(v)=t(v)+r(v), and R,C the diagonal-inclusive same-row and same-column matrices on that core. Saturation Q=0 gives the **exact** 30×30 equation
```
A²+A = J−R−C+diag(5+g).
```
Commuting with A and using d(v)=4+g(v), for distinct sites u,v gives
```
(1−A_uv)(g(u)−g(v)) = [A,R+C]_uv.
```
If u,v share a line, the commutator contribution from that line is zero (adjacency within a line is forbidden). The other axis contributes a difference of two indicators, of absolute value at most one by the matching rule. Thus **a weight-two cut wing cannot share its clean line with a weight-zero interior cell**.

If both cut wings are on one axis, the two wings of that axis are both cut. On any clean line through one of them, all five negative cells are therefore cut: any interior noncut site would have weight zero, and every wing of that axis is cut. This alone gives ten same-line cut pairs, more than P≤9. If the cut wings are on opposite axes, each of their clean lines has at most one noncut wing and no weight-zero interior. Each line therefore contains at least four cuts. P≥6+6 again contradicts P≤9. This excludes x=10, and parity proves x≤8.

Three archived comparison moves appear literally here: [the exact grid chart defect](https://github.com/eliottcassidy2000/math/blob/35fb7b48d4e3725929749aa25064d74bced06036/research/gauss-moore57-exact-two-chart-gap-and-edge-exchanges.md) keeps same-line pairs separate from actual adjacent pairs; [the balanced Moore leakage Gram test](https://github.com/eliottcassidy2000/math/blob/2d5e9bdebe5c99ccbc793dd37ca6872ba433848a/research/moore57-balanced-half-fibers-at-least-thirty-mixed.md) uses a saturated marked polynomial before commuting; and [the earlier 26-core A-bank obstruction](https://github.com/eliottcassidy2000/math/blob/50fa049365da141f97459c60666d0f8acc0ae271/research/moore57-negative-core26-excluded-by-a-bank.md) keeps actual wing labels rather than an abstract matching count. Here no core enumeration is needed.
