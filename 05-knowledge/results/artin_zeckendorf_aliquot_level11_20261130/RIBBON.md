# Which anchor arcs in a tournament ribbon can change the count by two?

**PROVED.** Among all nonnegative spacer lists of every width, reversing a backward anchor seam can give exactly two extra Hamilton paths only at the endpoint pairs **1 and 3**, or **3 and 5**. More generally, any prescribed positive gain bounds the total number of vertices logarithmically.

Use the [variable-spacing ribbon and its odd-cycle formula](../zeckendorf_aliquot_permutohedron7_20261130/README.md). There are anchors $v_0,\ldots,v_m$ in order, with $t_j\ge0$ intervening vertices between consecutive anchors $v_{j-1},v_j$. The backward arcs are precisely $v_j\to v_{j-1}$. Write $H_{a:b}$ for the Hamilton count of the ribbon with spacer list $t_a,\ldots,t_b$ and set $H_{a:b}=1$ for an empty list. Reverse the backward arc at seam $i$. Denote the *drop* in the Hamilton count by $g$; the reverse move has gain $g$.

## The factorization and the gain

After the reversal, every arc between the ribbon ending at $v_{i-1}$, the $t_i$ transitive singletons, and the ribbon starting at $v_i$ points to the right. Their Hamilton paths concatenate uniquely, so the new count is
$$
  H_{1:i-1}\,H_{i+1:m}.
$$
In particular, the two factors have **distinct** endpoint anchors. When every spacer is positive, the earlier product theorem gives $g=2^{t_i}H_{1:i-1}H_{i+1:m}$.

The odd cycles destroyed by the flip have consecutive seam intervals $[a,b]$ containing $i$. For $s=\sum_{j=a}^b t_j$ and $d=b-a+1$, their multiplicities are $w(a,b)=2^{s-1}$ if $s>0$, and $w(a,b)=[d\text{ even}]$ otherwise. Each such cycle uses every anchor from $v_{a-1}$ through $v_b$. Deleting these vertices and its chosen nonanchors leaves the left ribbon with seams up to $a-2$, a transitive string of remaining nonanchors, and the right ribbon starting at seam $b+2$. Thus the Hamilton count of the complement is independent of which cycle on this interval was used. A disjoint packing can contain only one cycle crossing this seam, since they all use the same two anchors. The odd-cycle packing identity with weight 2 per cycle gives the exact formula
$$
 g=2\sum_{a\le i\le b} w(a,b)\,H_{1:a-2}\,H_{b+2:m}.
$$

## Classification at gain two

Let $T=\sum_jt_j$. A positive spacer makes the whole interval contribute $2^T$ to the drop. If $g=2$ this forces $T=1$. Let $j$ be the seam holding the single spacer. Every interval containing $i$ and $j$ contributes at least two. The number of such intervals is $\min(i,j)(m-\max(i,j)+1)$, so $i,j$ must be the two boundary seams (possibly the same when $m=1$). If $m\ge3$, the two seams at the $i$ end form another interval avoiding $j$, of even length and positive contribution. This rules out $m\ge3$.

When $T=0$, all even-length intervals contribute. For $m\ge4$, every seam lies in both a length-two and a length-four interval. At $m=3$, the middle seam belongs to two length-two intervals. The surviving cases, including those with $T=1$, are listed up to reflection.

| Spacer list | Seam flipped | Count before | Count after |
|---|---:|---:|---:|
| $(1)$ | 1 | 3 | 1 |
| $(0,1)$ | 1 | 5 | 3 |
| $(0,0)$ | 1 | 3 | 1 |
| $(0,0,0)$ | 1 | 5 | 3 |

These follow directly from the interval counts. With one zero spacer alone the drop is zero. The classification excludes the requested $E_{61}-1,E_{61}+1$ endpoints for every backward-anchor flip in this family. Flipping other arcs is a separate question.

## A size bound at every positive gain

For $m\ge2$ choose any two-seam interval containing the marked seam. The three corresponding anchors make a directed triangle, regardless of intervening spacers. After its removal the surviving anchor flanks have lengths $u,v$ with $u+v=m-2$. They support at least
$$
 k=\left\lfloor u/3\right\rfloor+\left\lfloor v/3\right\rfloor
 \ \ge\ \max\bigl(0,\lfloor(m-4)/3\rfloor\bigr)
$$
disjoint consecutive-anchor triangles. The bound follows by writing each flank length modulo three. In the packing formula each of these $k$ triangles can be omitted or used with weight two. Counting just this subfamily gives $g\ge2\cdot3^k$. Together with $g\ge2^T$ for $T>0$, this proves for every positive gain, including the one-seam case,
$$
 m+1+T\ \le\ 7+3\lfloor\log_3(g/2)\rfloor+\lfloor\log_2 g\rfloor.
$$
Thus increasing the ribbon width while keeping a single fixed seam gain admits only finitely many spacer lists. Total paths can still grow when the gain is allowed to grow.

**Reproduction.** Run `python3 05-knowledge/results/artin_zeckendorf_aliquot_level11_20261130/RIBBON.py`. It compares both formulas against direct Hamilton-path subset dynamic programming, including every nonnegative spacer list with at least one seam on at most eight vertices and every marked seam. The width-uniform statements follow from the interval proof.
