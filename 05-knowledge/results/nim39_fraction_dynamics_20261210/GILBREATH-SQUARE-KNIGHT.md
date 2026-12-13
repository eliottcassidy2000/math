# The two prime contacts force widths 15, 16 and 17

**FINITE-EXACT.** The triangle on the 43 consecutive half-gaps from 3 to 197 admits a single layer of disjoint top-attached pieces whose closed cells miss the line $x=t$. The tile carrying the two contacts with $x=3t$ has exactly four possible bases. Its width is $15+L+R$ for independently chosen left and right extensions $L,R\in\{0,1\}$.

**PROVED.** Its minimum knight path count is $8+LR$. The choices within budget eight correspond, with their two side labels retained, to the three Hamilton paths of the square-sum graph on $1,\ldots,23$. The knight count extends to every width. A separate prime-rank calculation singles out $113\to127$ among all integer slopes under an extra square-reflection constraint.

**Scope.** A larger finite prefix [rules out the single layer globally](GILBREATH-DISJOINT-STAIRCASES.md). The inequality $x\ge3t$ for the orange cells themselves is **OPEN**. The reflection constraint below does not follow from a cell being orange.

## The four allowed bases

Use $q_0=3,q_1=5,\ldots$ for the consecutive odd primes, $g_x=(q_{x+1}-q_x)/2$ and $A(t,x)=(D^tg)_x$ for adjacent absolute differences. A cell is orange if $A\ge2$. Its base is the half-open interval of indices $[x,x+t+1)$. A tile on $[a,b)$ contains every cell whose base lies inside this interval. Distinct tiles may share boundary edges but no cells. For the closed unit squares centered at the cells to lie entirely in $x>t$, the apex must satisfy
$$
 a-(b-a-1)\ge 2.
$$
The choice of outer slope matters. The unit line here is a clearance condition on **every cell in the tiles**. The sharper line $x=3t$ locates the two [orange contacts](GILBREATH-NESTED-STAIRCASES.md).

In the complete triangle on $[0,43)$, the following six orange intervals suffice to bound the contact tile.

| base | $[18,20)$ | $[21,29)$ | $[24,33)$ | $[30,36)$ | $[37,42)$ | $[39,43)$ |
|---|---:|---:|---:|---:|---:|---:|
| $A$ | 2 | 2 | 2 | 2 | 2 | 3 |

The two contacts overlap at the top. The second also overlaps $[30,36)$, forcing a common tile containing $[21,36)$. Hence $b\ge36$ and clearance gives $a\ge19$. Starting at 19 would split $[18,20)$. At the right, going past column 36 would intersect both linked intervals on $[37,43)$ and force $b\ge43$, impossible for $a\le21$. Thus
$$
 [a,b)=[21-L,36+R),\qquad L,R\in\{0,1\}.
$$
For attainability, the last five connected spans of overlapping orange intervals on this prefix are
$$
 [18,20),\quad[20,21),\quad[21,36),\quad[36,37),\quad[37,43).
$$
All spans, including the earlier ones, clear the line. Take each remaining span as its own tile after choosing the two extensions. Clearing only the **centers** admits one extra base $[18,36)$ of width 18. Prohibiting even boundary contact between neighboring tiles would instead force a common tile across the contiguous five spans, which fails clearance.

## An exact knight count at every width

A tile of width $w$ translates to $T_w=\{(x,y)\in\mathbb Z_{\ge0}^2:x+y<w\}$. Join two cells by a knight move when their squared distance is 5. Let $K(w)$ be the minimum number of vertex-disjoint paths covering all its cells, allowing singletons. Paths stay within the tile. The [earlier chessboard analysis](../chessboard_weave_20261006.md) supplies the two parity classes.

**Theorem.** For every positive integer $w$,
$$
 K(w)=\lceil w/2\rceil,\qquad
 \text{except }K(2)=3,\quad K(3)=4,\quad K(5)=4.
$$

Each move changes the parity of $x+y$. Each path contributes at most one to the absolute color excess, which is
$$
 \left|\sum_{s=0}^{w-1}(-1)^s(s+1)\right|=\lceil w/2\rceil.
$$
At width two all vertices are isolated. At width three there are only two edges, disjoint. At width five, equality would require every minority vertex to have path degree two. The two minority vertices $(3,0),(0,3)$ have the same two neighbors $(1,1),(2,2)$, forcing a forbidden 4-cycle.

Here is a finite construction proving the upper bound at all widths. The [certificates and path generator](gilbreath_square_knight.py) give optimal paths at widths 1 through 11 and one closed knight tour on each rectangle of height 6 and width $r=6,\ldots,11$. The rectangle has both edges
$$
 (0,0)\! -\! (1,2),\qquad (r-2,1)\! -\! (r-1,3).
$$
The $T_6$ certificate also has the first edge. These finite facts require only checking the vertex lists, moves and indicated edges.

At $w\ge12$ put $m=w-6$. In the top six rows place $T_6$ on the right, beside a rectangle of width $m$. Below lies $T_m$. Split the rectangle into widths $6+(m\bmod6)$ and as many sixes as needed. Starting at the right, absorb each rectangular cycle into the path cover. At a vertical seam $x=c$, cut
$$
 (c,0)\! -\! (c+1,2)\qquad\text{and}\qquad
 (c-2,1)\! -\! (c-1,3).
$$
Join corresponding endpoints across the seam, two knight moves of displacement $(-2,1)$. This inserts an entire cycle into one path. The rectangle's other designated edge survives for the next insertion. The strip therefore costs three paths regardless of $m$. Adding $K(m)$ for the lower triangle gives $3+\lceil m/2\rceil=\lceil w/2\rceil$, proving the formula. In particular no triangle of width greater than one admits a single knight path.

## Why the label 23 appears

The [square-sum and tournament switch calculation](../simplex_tournament_mod18_20261205/THREE-PLUS-ONE-PORTS.md) marks two possible changes to a fixed skeleton. A square-sum graph $Q_n$ joins distinct labels in $1,\ldots,n$ when their sum is a square. The skeleton for $Q_{23}$ consists of these three paths.
$$
 (18,7),\quad(9,16,20,5,11,14),\quad
 (2,23,13,12,4,21,15,10,6,19,17,8,1,3,22).
$$
Use the left bit to choose $7$'s second neighbor, 9 or 2, and the right bit to choose $14$'s second neighbor, 22 or 2. For the tournament fix $1\to2\to3\to4$ and $1\to4$. Orient $1\to3$ for $L=1$ and $2\to4$ for $R=1$, reversing each when its bit is zero. There are no ties.

| $L,R$ | width | minimum paths within the tile | $Q_{23}$ exit from 18 | marked tournament |
|---|---:|---:|---:|---|
| 0,0 | 15 | 8 | 2 | strongly connected |
| 1,0 | 16 | 8 | 9 | source and a 3-cycle |
| 0,1 | 16 | 8 | 22 | sink and a 3-cycle |
| 1,1 | 17 | 9 | degree three at 2 | transitive |

Indeed $K(15+L+R)=8+LR$. The square-sum requests conflict exactly when both need vertex 2, already adjacent to 23. The marked tournament is transitive exactly when both chords ascend. Thus the three predicates “at most eight knight paths”, “Hamilton completion” and “contains a directed triangle” select the same corners, with polynomial $1+u+v$ weighting the left and right requests. The width alone loses the distinction between exits 9 and 22. The side assignment is a choice of labeling. It gives no correspondence between individual knight moves and square edges.

The same three-corner budget holds at **every odd core width** $2k-1\ge7$ with two optional one-column extensions, since $K(2k-1+L+R)=k+LR$. At an even core width $2k\ge6$ the cost is $k+\max(L,R)$ and the budget retains just one corner. For the present core, $k=8$ is the second contact depth. The [signed Collatz map on the three widths](../simplex_tournament_mod18_20261205/THREE-PLUS-ONE-PORTS.md) takes $15,16,17$ to $23,8,25$ by $(3\cdot15+1)/2,16/2,(3\cdot17-1)/2$. The odd outputs bracket the second contact abscissa $3k=24$. This choice of signs gives a one-step identity. It does not control iteration.

## Square reflections select the two depths

At any positive integer slope $m$ use the **inclusive** list $I_{m,t}=\{mt,\ldots,(m+1)t\}$ of top labels for a potential contact at positive depth $t$. Reflection $z\mapsto b^2-z$ exchanges its endpoints iff $b^2=(2m+1)t$. At slope three this is exactly $t=7u^2$ with $u$ a positive integer.

Ask also that the very next square give a fixed point at the last label of $I_{m,t+1}$. A fixed point records the boundary of a matching, since loops are excluded. Write $d=2m+1$. Then
$$
 b^2=dt,\qquad (b+1)^2=(d+1)(t+1).
$$
Subtraction gives $2b=d+t$, so $(d-t)^2=0$. Conversely $b=t=d$ works, and $b^2$ also pairs the first two labels of $I_{m,t+1}$ since $2m(t+1)+1=t^2$. In fact that last pairing together with the first endpoint exchange already forces $t=2m+1$.

For $m=3$ this gives the square $49$ and all four edges on $I_{3,7}$,
$$
 (21,28),\ (22,27),\ (23,26),\ (24,25).
$$
On $I_{3,8}$ only $(24,25)$ survives. The next square is the forbidden loop $32+32=64$. These statements concern the original gap labels. Relabeling a translated tile from 1 changes which sums are squares.

### Which consecutive prime can be at this rank?

The rightmost label of the first contact in this construction is $j=(m+1)t=t(t+1)/2$. Hence the sum of the two successive squares is the centered square number $4j+1=t^2+(t+1)^2$. Impose the additional requirement that the prime $q_j$ equal this sum.

**Theorem.** The only positive integer slope satisfying these conditions is 3. More generally the only index with $q_j=4j+1$ and $j/g_j$ an integer at least two is 28.

For a proof at all ranks, let $\beta(r)$ count the positive integers at most $r$ coprime to 210. Directly counting the 210 residues gives $\varphi(210)=48$ and $\max_{0\le r<210}(4\beta(r)-r)=3$. For $N=210k+r$ and $k\ge1$, exclude 1 and allow the four primes dividing 210. Then
$$
 4\pi(N)-N\le 4(48k+\beta(r)+3)-N\le15-18k<0.
$$
At a fixed point $N=q_j=4j+1$ the left side would be 7 since $\pi(q_j)=j+2$. Trial division below 210 gives all fixed points.

| $j$ | 1 | 22 | 27 | 28 |
|---|---:|---:|---:|---:|
| $q_j$ | 5 | 89 | 109 | 113 |
| $g_j$ | 1 | 4 | 2 | 7 |

Only 28 is triangular with odd $t\ge3$. It also alone passes the quotient test. Here $113=49+64$ and the next actual prime is $127=2\cdot64-1$, giving half-gap 7. This calculation distinguishes the observed rank under a stated matching condition. It does not exclude contacts beyond this family.

### What the surrounding primes contribute

There is a second, independent test using the actual flanks. Freeze $g_{21},\ldots,g_{32}$ except for $g_{28}=h$,
$$
 (3,4,2,1,2,1,2,h,2,3,1,5).
$$
**PROVED for all positive integers $h$.** The complete triangle on just this block respects the orange bound $x\ge3t$ iff $h\le7$. For $h=1,\ldots,7$ the two contact readings in order are
$$
 (0,0),(1,0),(0,0),(1,0),(0,0),(1,2),(2,2).
$$
All exterior readings are binary there. For $h\ge8$ the rows at depths seven, eight and nine are
$$
 (h-5,h-4,h-3,h-4,h-8),\qquad (1,1,1,4),\qquad (0,0,3).
$$
Thus $(23,9)$ fails with a raw six. The checker propagates $a+b(h-8)$, verifying each sign on the full half-line. This is the local consequence of the [general single-gap calculation](GILBREATH-SIX-LOSS.md). In particular disappearance of the variable from row eight leaves an exterior obstruction at the next step.

Changing $h$ translates the desired prime positions from $q_{29}$ onward. They are hypothetical until tested. Requiring only the first two translated positions $113+2h$ and $117+2h$ to be coprime to 15 gives $h\equiv1\pmod3$ and $h\not\equiv1,4\pmod5$. Within the allowed local range $1\le h\le7$, this picks only 7. The mod-15 condition alone allows arbitrarily large $h$.

## The offset 13 and the exceptional square-sum paths

Let $b=\lfloor\sqrt{2n-1}\rfloor$. As $n$ grows through a band
$$
 M=\lfloor b^2/2\rfloor<n\le\lfloor(b+1)^2/2\rfloor,
$$
all new labels $j>M$ are independent in $Q_n$. Their mutual sums exceed $b^2$ and distinct sums are below $(b+1)^2$. Their neighbors are exactly $s^2-j$ with $\lfloor\sqrt j\rfloor<s\le b$, all in $[1,M]$. Thus the degree of $j$ throughout the rest of its band is $b-\lfloor\sqrt j\rfloor$.

**PROVED.** The only whole bands where every new vertex has exactly two choices are $b=6,7$. The necessary and sufficient conditions are $M+1\ge(b-2)^2$ and $\lfloor(b+1)^2/2\rfloor<(b-1)^2$ for $b\ge2$. The first fails from 8 onward and the second fails through 5. The band $b=1$ has no such vertex. At $b=5$ the successive labels 13 through 15 have two choices, then 16 through 18 have one. This explains the [endpoint extensions](../simplex_tournament_mod18_20261205/THREE-PLUS-ONE-PORTS.md) through 17, followed by a third leaf at 18.

In either full band every **internal** new vertex must use both exits. Contracting its two steps gives a marked edge
$$
 ((b-1)^2-j, b^2-j)
$$
of length $2b-1$. A new endpoint uses just one exit. The exact inverse expands every marked edge and reattaches every recorded endpoint at its chosen free end. This keeps the [endpoint condition](../decoder_prime_square_20260925.md) that unconditional degree-two forcing loses. The two bands have lengths 11 and 13 for these edges. In particular the four pairs on $I_{3,7}$, when used through internal $j=25,26,27,28$, become
$$
 (11,24),\ (10,23),\ (9,22),\ (8,21).
$$
Through $Q_{30}$, vertex 18 is a leaf, so at most one new vertex can be an endpoint. In a cycle every new vertex uses both exits. The first such cycle occurs at the right endpoint 32 of $I_{3,8}$, as in [THM-4851, prehistory of the square-sum numbers](../../../01-canon/theorems/THM-4851-the-prehistory-of-the-square-sum-numbers-unique-cycles-at-32-and-33-terminal-spectrum-with-the-hole-at-39.md).

**FINITE-EXACT.** Mark the matching edges $(b^2-j,j)$ for $M<j\le n$. Count Hamilton paths up to reversal by how many of those edges are omitted. Omission forces the high label to be an endpoint. An endpoint can also retain that edge and omit the lower-square exit.

| $n$ | none omitted | one omitted | two omitted |
|---|---:|---:|---:|
| 15, 16, 17 (each) | 1 | 0 | 0 |
| 23 | 2 | 1 | 0 |
| 25 | 10 | 0 | 0 |
| 26 | 11 | 1 | 0 |
| 27 | 34 | 1 | 0 |
| 28 | 46 | 6 | 0 |
| 29 | 16 | 3 | 0 |
| 30 | 16 | 4 | 0 |
| 31 | 239 | 101 | 9 |
| 32 | 250 | 123 | 19 |

All other sizes from 13 through 32 have zero paths. At 23 the only omitted matching edge over the entire census is $14$–$22$, on the right-switch path exiting at 22. At 27 the only one is $22$–$27$. The two missed edges pivot around 22. Their opposite labels differ by $49-36=13$, taking the actual raw gap 14 to 27. The [earlier 27-vertex extension count](../session53_g27_collatz_cooper_20261024/g27-growth/THEOREM.md) has three paths ending at 27. Only one misses its 49-edge. At 28 each of the four 49-edges can be omitted, with multiplicities $1,2,2,1$ in order of increasing high label. This is a count of marked edges, independent of the prime-rank calculation.

### Why the same shift is 100

There is an algebraic way to obtain both smaller counts in the [marked Chan–Pak extension](GILBREATH-CHANPAK-100.md). For the reflection family $t=2m+1$ put
$$
 P=t^2+(t+1)^2,\quad P'=2(t+1)^2-1,\quad
 B=(t-1)^2+(t+1)^2.
$$
Then $(P-B,P'-B)=(2t-1,4t-1)$. The first entry is the distance between the reflection centers in **sum coordinates**, $t^2-(t-1)^2$. The second adds the jump $P'-P=2t$.

There is a unique depth where these numbers also align with the first interior label $c=mt+1$ of the contact interval. Reflection in the lower square sends that label to
$$
 (t-1)^2-c=\frac{t(t-3)}2.
$$
Requiring this to be the jump $2t$ forces $t=7$. Reflection in the upper square then sends $c$ to $4t-1$. At this depth $c=22$, the two reflected labels are 14 and 27, and $B=6^2+8^2=10^2$. Thus
$$
 (113,127)=(13,27)+(100,100).
$$
The omitted-edge census supplies the marked label 22 independently. This calculation explains the translation of the numbers. Realizing those four numbers as Hamilton **counts of tournaments** needs the separate extension certificate.

## Reproduction

From the repository root run

```sh
python3 05-knowledge/results/nim39_fraction_dynamics_20261210/gilbreath_square_knight.py
```

The standard-library checker uses all 210 wheel residues, trial division below 210, the complete 43-gap prefix, the one-variable block on its full positive domain and all Hamilton paths for $13\le n\le32$. It validates the triangle and rectangle certificates used in the induction, constructs optimal covers through width 64, and tests both switch bits. The infinite knight result uses the splice proof. The tests through width 64 are examples of the construction.
