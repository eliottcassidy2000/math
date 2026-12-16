# A 90-site mod-five equality word has at most 50 same-sign packet edges per sign

Conditional on a degree-57 Moore graph and equality in the [90-site mod-five eigenword bound](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md). Keep the marked positive and negative packets, as in staggered Gilbreath reads: aggregate only after identifying which sign each destination belongs to. This does not rule out a 90-site word or decide graph existence.

Let (s,t,h,z) be the indicator vectors of the support, the five-neighbor packets, the two-neighbor packets, and the zero-neighbor packets. Their sizes are 90,180,2025,955. The first two sets have signs, with 45 or 90 vertices of each sign as appropriate. Write (A) for adjacency.

At a five-packet vertex, define (a(v)) as its number of five-packet neighbors of the same sign; its opposite-sign count is (a(v)+3), by the exact signed equation (Ag=10f-3g) in the source. At a two-packet or zero-packet, the two signs each occur among its five-packet neighbors exactly (a(v)) times, also by that equation. Put (a=0) on (s).

## Four exact neighborhood counts

The counts into the four sets are:
```
site       support   five-packet   two-packet   zero-packet
support       2          10            45           0
five          5          2a+3          30−5a        19+3a
two           2          2a            42−5a        13+3a
zero          0          2a            45−5a        12+3a
```
For a support site, its opposite-sign 45 partners give 45 distinct two-packets, and its 40 same-sign partners not on the cycle at distance one or two give ten five-packets, leaving no other neighbors. From a five-packet, count its short paths to the 45 support sites of the opposite sign: each opposite five-packet neighbor supplies five distinct destinations, and each two-packet neighbor supplies one. From a two-packet, choose one support sign and exclude the one direct neighbor and two destinations through that neighbor's cycle. From a zero-packet there is no such subtraction. In each case the remaining row count follows from regularity. These are pointwise relations, not just averages. In particular
```
As = 2s+5t+2h,   At = 10s+3t+2a,
Aa = 90·1−30s−3t−10h−4a.
```
The last line follows by applying (A^2+A=56I+J) to (t) and substituting the first two formulas.

## A quadratic budget and its integer consequence

Let e be the number of same-sign five-packet edges on the plus side. By counting cross-sign packet edges from both sides, the minus side also has e, and there are 270+2e cross-sign packet edges. Summing the pointwise counts gives
```
sum_T a = 4e,    sum_H a = 2700−10e,    sum_Z a = 1710+6e.
```
Here the H and Z sums count edges from the five-packets to those classes from both ends.

There are 8,100 cross-sign pairs of five-packets. Every one is either adjacent or has one common neighbor. A support site contributes no common pair; a five-packet contributes (a(a+3)); a two- or zero-packet contributes (a^2). Consequently
```
sum_(T∪H∪Z) a² = 7830−14e.
```
Use the integer inequalities (a^2≥3a−2) on T and H, and (a^2≥5a−6) on Z. Their right hand sides sum to (6510+12e). Thus (26e≤1320), so **e≤50**. This leaves at most 370 cross-sign edges in the marked five-packet graph.

There is a particularly small finite defect at e=50. The exact identity
```
sum_(T∪H) (a−1)(a−2) + sum_Z (a−2)(a−3) = 1320−26e
```
has only 20 on its right. Every exception to a∈{1,2} on T∪H or a∈{2,3} on Z consumes at least two. Hence at most ten vertices can violate those local incidence ranges. This is a named degree restriction for further checking, not evidence that the equality case is attainable.
