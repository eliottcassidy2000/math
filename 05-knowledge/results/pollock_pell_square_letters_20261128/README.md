# One 3–4–5 alphabet in square-sum paths, nonplanar cores, and Pollock sums

2026-11-28. A common root alphabet has an exact realization in both the square-sum path and a fixed-moment Pollock construction. The graph on free tournament chords, the graph on their letters, and the square-sum graph have different nonplanarity thresholds. In particular an all-odd subdivision in the letter graph preserves the parity bit from the [Pollock handlebody](../pollock_morse_moment_bands_20261128/).

Sources: the [8-to-9 zigzag](../../../01-canon/theorems/THM-4505-small-graphs-encoding-arithmetic-square-sum-zigzag-fences-collatz-alphabet.md), the [three-square reflection words](../chanpak_berggren_square_bridge_20261117/squares/PROOF.md), [square labels at 36](../square36_signed_collatz_20261123/SQUARE.md), the [six-vertex waggly alphabet](../waggly_alphabet_n6_s303.out), the [older Kuratowski/Tait comparison](../procgen_kuratowski_20260925_tait_kempe_triples.md), and [square-sum subdivision constructions](../induced_square_forests_subdivisions_20261019/). Our finite certificates are for ordinary subgraphs, not induced subdivisions.

## 1. The square-sum letters and two distinct crossings

Let $Q_n$ have vertices $1,\ldots,n$ and join $u,v$ when $u+v$ is a square. Use capital letters $A,B,C$ for roots $3,4,5$, meaning sums $9,16,25$. The inherited $Q_{15}$ Hamilton path from 8 to 9 reads $(ABCB)^3AB$. The basic mechanism is the sum reflection $R_s(x)=s-x$, so a two-letter word is an exact translation by the difference of its two square sums. An even closed walk forces the alternating sum of its letters' square weights to be zero. An odd closed walk instead fixes its starting label to half that signed sum. These are contact constraints, not just counts of letters.

The old threshold $Q_{24}$ planar versus $Q_{25}$ nonplanar refines as follows:

| First square-sum subdivision | Order | Inclusion-minimal root alphabet at that order |
| --- | ---: | --- |
| $K_{3,3}$ | 25 | $\{3,4,5,6,7\}$ |
| $K_5$ | 34 | $\{2,3,4,5,6,7\}$ |

Thus all of $A,B,C$ are necessary at both crossings. But the extra square root 2 in the unused edge $1$–$3$ at order 15 is unnecessary at the first $K_{3,3}$ and necessary at the first $K_5$ subdivision. Do not conflate subdivisions with arbitrary contraction minors.

Here is a $K_{3,3}$ grid. Each entry is a real branch path and all interiors are disjoint.

|   | 11 | 12 | 15 |
| --- | --- | --- | --- |
| 4 | $4,5,11$ | $4,12$ | $4,21,15$ |
| 13 | $13,23,2,14,11$ | $13,12$ | $13,3,6,10,15$ |
| 24 | $24,25,11$ | $24,12$ | $24,1,15$ |

The path parities in every row are even, odd, even. So the subdivision itself is bipartite, although the entire square-sum graph need not be. The rectangle cycles generate the $K_{3,3}$ cycle lattice: keep the first row and column as a spanning tree, and each omitted entry supplies one fundamental rectangle. Here every such rectangle stays even after expanding the paths, and its square labels must cancel in alternating order. Thus this grid has no analogue of the odd skeleton class in §2.

For $Q_{34}$ the $K_5$ branch vertices are $1,2,3,4,15$. Its paths are
$$
\begin{gathered}
1\!-\!15,\quad1\!-\!8\!-\!17\!-\!32\!-\!4,\quad15\!-\!21\!-\!4,\quad
1\!-\!24\!-\!25\!-\!11\!-\!14\!-\!2,\quad1\!-\!3,\\
3\!-\!6\!-\!10\!-\!15,\quad15\!-\!34\!-\!2,\quad
2\!-\!23\!-\!13\!-\!12\!-\!4,\quad3\!-\!22\!-\!27\!-\!9\!-\!7\!-\!2,\quad
3\!-\!33\!-\!16\!-\!20\!-\!5\!-\!4 .
\end{gathered}
$$
All use sums from roots 2 through 7. The replay verifies lower bounds and necessity of each root. For planarity it prunes leaves and suppresses degree-two vertices, then checks orientable rotation systems by the face permutation and Euler's equality. For $K_5$ it tries every quintuple of vertices of degree at least four, enumerates all simple paths for each branch pair avoiding the other branch vertices, then solves exact internal disjointness by backtracking. Monotonicity reduces the needed predecessor checks to $Q_{24}$ and $Q_{33}$. Necessity against even an alternate alphabet is checked by dropping one required root from the **full** alphabet at the respective order.

## 2. The letters themselves acquire a nonplanar graph sooner

There are two different natural graphs behind the old tournament alphabet. With the Hamilton path fixed, the available unordered pairs form the **chord graph** $K_n-P_n$. Its **letter-overlap graph** is the line graph: each old tile letter is a vertex and two letters touch when they share a tournament endpoint. This is not the orientation-state cube or its merged metagraph.

The chord graph is planar through $n=6$, and at $n=7$ already has an actual $K_{3,3}$, between positions $\{1,2,3\}$ and $\{5,6,7\}$. It also has a $K_5$ subdivision on branch positions $1,3,4,5,7$: replace the two missing direct connections by $3$–$6$–$4$ and $4$–$2$–$5$. The letter-overlap graph is planar through $n=5$, but becomes nonplanar at $n=6$. Using the old $n=6$ letters A–J (unrelated to the three square-root labels of §1), take **A,B,C,D,H** as the branch letters of a $K_5$. Eight of the ten branch connections are direct. The other two are **B–E–F–H** and **D–G–I–H**. All ten paths have odd length. The remaining letter J is not needed.

This gives a parity-preserving graph readout of the previous Pollock topology. Assign its five basin labels to the five branch letters. The fifteen rational-line cycles projected to $K_5$ become even cycles in this exact letter subdivision, while a skeleton triangle remains odd. Because the subdivision is all-odd, the even cycles still generate exactly the index-two subgroup established in the handlebody note. Arbitrary subdivisions do **not** have this parity property. For instance the $Q_{34}$ certificate above has an even length on some branches, so its square-sum reflection parity should be computed from the paths, not copied from the $K_5$ skeleton.

## 3. Lift 9, 16, 25 to actual fixed-moment Pollock increments

In the paired chart the obvious identity $3^2+4^2=5^2$ gives a norm collision, for example between offsets $(3,-3,4,-4,0)$ and $(5,-5,0,0,0)$. Those two offsets have $Q=25,B=0$, but that alone only gives a collision, not three different height gains.

For a stronger transfer use the four sign rows $\varepsilon\in\{\pm1\}^3$ of product $+1$. Given three **odd** integers $u,v,w$, take the five offsets
$$
 y_\varepsilon=\frac{-3+\varepsilon_1u+\varepsilon_2v+\varepsilon_3w}{2},\qquad y_5=6.
$$
All are integral and sum to zero. Put $R=u^2+v^2+w^2$. Direct expansion yields
$$
 Q=\frac{45+R}{2},\qquad B=\frac{135-3R}{4}+\frac{uvw}{2}.
$$
Thus $R$ fixes the first two Pollock moments and the only change in height is half the product change.

Take any consecutive-leg Pythagorean triangle $(a,a+1,h)$, and put $d=2a+1$, so $d^2-2h^2=-1$ ([Pell parametrization](https://kconrad.math.uconn.edu/ross2008/pelltalkOSU.pdf)). The triples $(h,h,\pm1)$ and $(d,1,\pm1)$ all have norm $R=2h^2+1$, with products $\pm h^2,\pm d$. Their four heights, in increasing order, differ from the first by
$$
 0,\quad (h^2-d)/2=a^2,\quad(h^2+d)/2=(a+1)^2,\quad h^2.
$$
For each of the four lists translate the five offsets by a common integer $t\ge h+4$, to turn them into indices at least 2. The fifth index is the same, $t+6$. The common raw sum is $5t$ and the common raw square sum is $5t^2+2(h^2+23)$. The base height is $5F(t)+t(h^2+23)+33-2h^2$. This is a commuting **square of height increments**, not a claim that disjoint coordinate edits commute geometrically.

The first equal-norm identity behind it is $5^2+5^2+1=7^2+1+1=51$. At $t=9$, the four exact five-tetrahedron totals are
$$
 \boxed{1015,\ 1024,\ 1031,\ 1040}.
$$
Here $1024$ is the second actual height; there is no use of its factorization in the proof. The gains are **9, 16, 25 exactly**, with no growing scale factor from the center. The next Pell step $(3,4,5)\mapsto(20,21,29)$ gives gains $400,441,841$, and the earlier reflection construction makes a three-square path on 440 labels from the same triangle. The Pollock family and the square-sum paths are two implementations of the same labelled addition, not an identification of the underlying graphs.

These four heights respect the [mod-four obstruction](../pollock_morse_moment_bands_20261128/): they need not be consecutive. A next target is to glue two such cards with different moment fibers. This construction alone does not settle exact coverage in Pollock or Chan–Pak.

Run **node replay.js** for the graph thresholds, the all-odd letter certificate, the four 3–4–5 totals, and 50 consecutive-leg Pell cases.
