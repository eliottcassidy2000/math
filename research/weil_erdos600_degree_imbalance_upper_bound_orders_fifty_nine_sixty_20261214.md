# Degree labels bridge Erdős #600 through order 60

**Result.** The same-order strict inequality F₂(n)>F₁(n) holds through n=60 (starting at 4). At the new orders,
```
F₁(59) ≤ 588 < 602 ≤ F₂(59),
F₁(60) ≤ 615 < 618 ≤ F₂(60).
```
This extends the [order-58 equality-carrier construction](https://github.com/eliottcassidy2000/math/blob/b60c9982d15c056a148f2b9e68d5deb2aaa609cb/research/erdos600_same_order_gain_through_fifty_eight_equality_carriers_20261214.md). It compares extrema and need not repair the original graph in place. The asymptotic gap is open.

## Charge low-degree neighbors after paying for the high-high pairs they force

Let a cap-one graph have n vertices and e edges. The unique-page triangles partition the edges. A vertex v is adjacent to at most one vertex of any old triangle not containing v: two contacts would give the edge between them an extra page. Summing the triangle incidences of its neighbors therefore counts at most the e/3 old triangles plus one extra count for each triangle through v. In particular,
```
Σ_{u∈N(v)} deg(u) ≤ 2e/3 + deg(v).
```
All degrees are even. Write deg(v)=20+2x_v and put B=e−10n, H={v:x_v>0}, M=Σ_{x_v<0}(−x_v), so Σ_H x_v=B+M. The local inequality becomes
```
Σ_{u∈N(v)} x_u ≤ e/3−190−19x_v.
```
For the edge counts considered below, c=e/3−190≥0. Summing over H and using |H|≤B+M, the required net donation from low vertices to H is at least (19−c)(B+M).

Now give a low vertex of weight −a and with h high neighbors at most a·h units of donation. Its old link is a perfect matching on 20−2a neighbors. If h exceeds half that degree, at least h−(10−a) matched pairs are high–high. Each of those pairs consumes two units of donation in the sum of high-neighbor weights, and cannot be charged at another low vertex (its page is unique). The net contribution of this low vertex is therefore at most
```
a h − 2 max(0,h−10+a) ≤
    9                    if a=1,
    (a−1)(20−2a)         if a≥2.
```
For integer a≥1 this is at most (28/3)a: for a≥2 the difference is (3a−10)(2a−6)/3. Consequently every considered graph satisfies
```
(209−e/3)(B+M) ≤ (28/3) M.                                  (1)
```
The marked pair is essential, not merely a high-to-low degree count. The same distinction occurs in the [joint-switch legality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) and in the [exceptional-row matching argument](https://github.com/eliottcassidy2000/math/blob/88b76f014f4725d57537e571b77a88244b754a7b/research/weil_erdos600_same_order_gain_through_twenty_20261214.md), here with the page of each high-high edge retained so that its charge cannot be reused.

The separate degree-square bound is Σ deg(v)²≤(2e/3)·62 at n=59 and 60. For n=59 this is the usual n+3 bound on the degree sum of a triangle; at n=60 the triangle sum is even, so n+3=63 rounds down to 62. Writing V=Σx_v² gives V≤(124e/3−400n−80B)/4. Since all x_v are integers, V≥B+2M.

## The two orders

At n=59 the degree-square bound and divisibility allow at most 609 edges. For e=591,594,597, the coefficient 209−e/3 in (1) is at least 10 and B>0, impossible. The remaining cases are:
```
e    B     V upper bound    M upper bound    M lower bound from (1)
600  10    100              45               270
603  13     71              29                78
606  16     42              13                48
609  19     13              impossible (V<B)
```
Thus F₁(59)≤588. At n=60 the same general bound allows 618. At e=618 we have B=18, V≤26 and M≤4. But (1) requires 3(18+M)≤28M/3, impossible for M≤4. Hence F₁(60)≤615.

For the lower witnesses use the [27-line carrier's triangle packets](https://github.com/eliottcassidy2000/math/blob/b60c9982d15c056a148f2b9e68d5deb2aaa609cb/research/erdos600_same_order_gain_through_fifty_eight_equality_carriers_20261214.md): enlarging t base fibers from two to three gives 54+t vertices and 540+10t+2e(S)−3T(S) edges. In the classical double six, the a-labels and b-labels are separately independent and a_i meets b_j precisely for i≠j. Thus {a₁,a₂,a₃,b₄,b₅,b₆} induces K₃,₃. Enlarge these six fibers for 618 edges at order 60, or the five fibers in a K₂,₃ subset for 602 edges at order 59. Each packet has only one or two pages per edge, by the cited constructions. No graph census is necessary.
