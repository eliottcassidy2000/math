# The only way to keep a positive second ternary digit with two shared triangles

**PROVED.** Let $H(W)$ count ordinary directed Hamilton paths of a tournament. Take a **strong** tournament $W$ of order $n\ge5$. At any mark $z$ a right move adds $c,b$, with $W\to c\to b$, $W-\{z\}\to b$ and $b\to z$. Thus $z,c,b$ is a directed triangle. A left move is the converse operation applied after reversing the board and then reversing the output. Each preserves strength. Allow either side and any new mark at every move. Retain the three small excesses

$$
\delta=H(\text{output})-3H(\text{input})\in\{0,2,4\}.
$$

**Theorem.** If two consecutive retained moves have $\delta_2>0$, they must have $(\delta_1,\delta_2)=(4,2)$. Up to converse the complete construction is forced. Write $m=n-3$. Deleting $z$ leaves the transitive order $x,y,t_1,\ldots,t_m$, with $z$ beating precisely $x,y$. Move first on the right at $z$, then on the left at $x$. The counts are

$$
3\cdot2^m-1\quad\longrightarrow\quad9\cdot2^m+1
\quad\longrightarrow\quad27\cdot2^m+5 .
$$

Hence every longer retained word has **only zero excesses after position two**. They can be realized indefinitely by a choice of last vertex after each step. From a single fixed height on strong boards of order at least five there are at most four possible scalar outcomes at each depth at least two. No finite starting bank in this grammar can cover the Chan–Pak prime and sevenfold-prime frontier. The theorem permits changing side and apex each time. It does not cover arbitrary two-vertex additions or edits of existing arcs.

## The input identity and what must be remembered

Use the [exact shared-apex product formula, section on removing one guard](../05-knowledge/results/chanpak_guarded_ternary_packing_20261123/PRODUCT.md). For a right move at $z$ let $Y=W-z$, $D=N_W^+(z)$, and $R$ count Hamilton paths of $Y$ ending in $D$. For every directed path of **even positive vertex count** in $Y$ whose two endpoints are in $D$, sum the ordinary Hamilton count on its complement to obtain $E$, with empty count one. The formula is

$$
\delta=2R+4E .
$$

For a left move take inneighbors and paths **starting** in that set, with the same even-path summation. A pair of marked endpoints contributes its directed edge with weight at least one. A complement containing a directed triangle has weight at least three, by extending each of its three Hamilton paths via insertion of the remaining vertices. For insertion use a beginning or end if possible and otherwise the first switch from beating the new vertex to losing to it. The three original lists remain distinct on restriction.

For a retained first right move the nonempty $D$ has size at most two. If $|D|=2$, then necessarily $\delta_1=4$, $E=1$, $R=0$. The tournament $Y-D$ is transitive, since the edge on $D$ already accounts for the entire allowance. The last strong component of $Y$ misses $D$. Indeed every vertex of that component can be last in a Hamilton path of $Y$. We use here the elementary tournament facts that a strong tournament of size $\ge3$ has a Hamilton cycle and that the components occur in transitive order. For the first fact a longest directed cycle absorbs any external vertex with both directions to it. If none exists, strength forces an edge from a vertex beaten by the entire cycle to one beating the entire cycle, which inserts both. These facts also show that a vertex starts a Hamilton path iff it reaches all vertices. Since $Y-D$ is transitive, the last component in the two-win case is a single sink $t$ of $Y$.

This retains the endpoint that the scalar recursion forgets. The [disjoint triangle lower bound](../05-knowledge/results/chanpak_anchored_ternary_bypass_20261201/README.md) concerns a different placement. The [one-apex triangle-train bound](../05-knowledge/results/chanpak_collatz_exact_addresses_20261114/TRIANGLE_CLOCK.md) concerns a common deletion into ordinal triangles. Our two fresh triangles can use different marks, and the second mark can be a newborn.

## Proof that the second move is forced

By converse, take a first right move and call the result $A$. We seek a second move with excess 2 or 4.

**Second right move.** Every member of $Y$ now beats both $c,b$ and has an old win by strength. Three wins are too many. At $b$ the sole win is $z$, and no path on $W+c$ ends at $z$, so the excess is zero. At $c$ the sole win is $b$. There are at least $n-1$ Hamilton paths of $W$ ending away from $z$ by rotating a Hamilton cycle. Each extends to end at $b$ in $A-c$, so the excess exceeds four. The only remaining candidate $z$ already has too many wins when $|D|=2$. When $D=\{x\}$, strength implies $x$ reaches all of $Y$. Take the first three vertices $x,t_1,t_2$ of a Hamilton path of $Y$. Both $x\to c$ and $x\to t_1\to t_2\to c$ contribute to $E$ at $z$. This excludes it too.

**Second left move with two predecessors.** The indegrees at $b,c,z$ are respectively $n,n,n-|D|$, all at least three. A candidate $q$ therefore lies in $Y$. For two predecessors other than $z$, their edge has a complement in $A-q$ containing the triangle $z,c,b$. If the predecessors are $p,z$, use their edge and also $p\to c\to b\to z$. Either case exceeds the allowance.

**Second left move with one predecessor $p\ne z$.** A positive small excess would require one or two Hamilton paths starting at $p$ in $A-q$. Suppose at least one exists. We show that $p$ already reaches all of $W-q$ inside the old board.

* If $D=\{x\}$ and $p\ne x$, then $p\to z$. For $p=x$, this vertex must beat some other vertex of $Y-q$, or it could reach only $c,b,z$ beyond itself in $A-q$, because $z$ beats only $x$ among old vertices. Such an old win gives a route to $z$.
* If $|D|=2$, the sink $t$ found above cannot be $q$, since its indegree in $Y$ is at least two. It beats $z$. From any $p$ in $Y-q$ there is therefore a route to $z$ in $W-q$.

Any excursion through $c,b$ reaching another old vertex must reenter at $z$. Since $p$ already reaches $z$ inside the old deletion, it reaches all old vertices there. Take an old Hamilton path starting at $p$ on $W-q$. The following three extensions all start at $p$ and are distinct.

1. Append $c,b$ at the end.
2. Insert $c,b$ immediately before $z$.
3. Insert $b$ immediately before $z$ and append $c$ at the end.

The predecessor of $z$ exists because $p\ne z$, and it beats both newborns. This gives at least three starts, a contradiction.

**Second left move with sole predecessor $z$.** If $D=\{q\}$, then after deleting $q$ the vertex $z$ cannot reach the other old vertices. Thus $D=\{q,y\}$. Write $x=q$. It beats all of $Y-x$, and $Y-D$ is transitive in order $t_1,\ldots,t_m$. A path in $A-x$ starting at $z$ must next use $y$. Starting instead with $c$ would force $b$ and then stop. Once $z$ has been used, $c,b$ must be the final two vertices in that order. There is exactly one such path iff $y\to t_1$, and none otherwise. For $j>1$, an arc $t_j\to y$ would give $x\to t_1\to t_j\to y$, a second contribution to the first $E$. Thus $y$ beats the entire transitive interval. This proves necessity including the order and the second excess.

**Attainment.** In the displayed template $Y$ is transitive, its last vertex is not in $D$, and only $x\to y$ contributes to the first $E$. The second starting path is the unique one just exhibited. To count $H(W)$, a Hamilton path through $z$ consists of two increasing lists separated by $z$. The list after it may be empty in one way. If it begins at $x$ or $y$, the nonempty list before $z$ must include at least one $t_i$, giving $2(2^m-1)$ or $2^m-1$ choices respectively. The case with $z$ first gives one more. The total is $3\cdot2^m-1$. The two counts follow by the excess law. Every right move enables a zero at $b$ and left moves have the converse property. Applying the theorem to overlapping pairs proves the claim at arbitrary depth. $\square$

## The operation labels and the eight-to-nine transition

Use the [parity-routed operations](operation-tetrahedron-dyadic-sheet-collisions.md) $f(j)$ equal to the odd member of $\{j,j+1\}$ and $g(j)=\lceil j/2\rceil$. At odd $H$ write $L=(H-1)/2$ and $U=(H+1)/2$. The two addresses $j=H-1,H$ both have $f=H$, with $g=L,U$ respectively. On a move of excess $\delta$ both new half-addresses satisfy

$$
g(j')=f(j)+g(j)+\delta/2 .
$$

Thus $L'=3L+1+\delta/2$ and $U'=3U-1+\delta/2$. The product is exactly $f(j)g(j)=j(j+1)/2$. Its update is $H'\,g(j')=(3H+\delta)(f(j)+g(j)+\delta/2)$. These are the two affine progressions for [the 7, 21, 63 ladder](collatz-7-21-63-square-sum-zsigmondy-chan-pak-ladder.md) at zero excess. The first actual tournament on that ladder has count 63. A strong 63-owner has order at least five and is not of the form $3\cdot2^m-1$. It cannot retain a positive second digit in this grammar. The arbitrary scalar balanced-ternary choices on $U$ thus overstate what a marked tournament can do.

At $m=3$ the counts are $23=3\cdot8-1$, $73=9\cdot8+1$, $221=27\cdot8+5$ on orders $6,8,10$. This occurrence of 23 follows from a three-site transitive interval.

## The sole square-sum contact in the entire surviving family

**Corollary, PROVED.** For every retained sequence of at least two steps with positive second excess and initial order at least five, join the two half-addresses $L,U$ at any stage when $L+U$ is a square. Over all initial sizes and all sequence lengths there is just one possible contact. It occurs at $m=5$ after the first move,

$$
95\longrightarrow 289\longrightarrow 869\longrightarrow 2607\longrightarrow\cdots,
\qquad (L,U)=(144,145),\qquad L+U=17^2.
$$

Indeed $3\cdot2^m-1$ and $27\cdot2^m+5$ are both 2 modulo 3. Multiplying the latter by a power of three does not make a square, since the exponent is either odd or the residual unit is still 2 modulo 3. This leaves only $9\cdot2^m+1=r^2$. Here $m\ge2$, $r$ is odd, and the consecutive coprime integers $(r-1)/2,(r+1)/2$ have product $9\cdot2^{m-2}$. Neither can be one. Thus the two prime powers must separate as $9$ and $2^{m-2}$. Of the two neighbors of 9 only 8 is a power of two, forcing $m=5$ and $r=17$. The exceptional consecutive powers $2^3,3^2$ are therefore recovered from a **necessary** arithmetic test on actual tournament outputs. No general consecutive-perfect-powers theorem is needed.

At this contact the input has eight vertices, the first output ten, and the second twelve. The half-addresses have the same product rule as at $m=3$ but a different square-sum outcome. The coincidence $144=12^2$ also follows from $L=9\cdot 2^{m-1}$ on this first output.

## Exact small cases

**FINITE-EXACT.** Run `python3 04-computation/experiments/chan_pak_consecutive_tripling.py --census` for the [subset-DP check](../04-computation/experiments/chan_pak_consecutive_tripling.py). The default checks the two short exceptions and $m=1,\ldots,6$ without external packages. The census option uses nauty's `gentourng` to visit one representative of every strong tournament of orders three through seven. It takes a first right move at every vertex, then every second mark and both sides, computing the counts from ordered paths without the excess formula. Among retained moves with positive second excess the possible triples are

| initial order | $(H,\delta_1,\delta_2)$ |
|---:|---|
| 3 | $(3,0,4)$ |
| 4 | $(5,4,2),(5,4,4)$ |
| 5 | $(11,4,2)$ |
| 6 | $(23,4,2)$ |
| 7 | $(47,4,2)$ |

The order hypothesis is sharp. At four the displayed template with $m=1$ allows a left move at $z$ itself, giving $5\to19\to61$ besides the left move at $x$ giving $5\to19\to59$. At three a directed triangle permits a right move twice at the same mark, giving $3\to9\to31$.
