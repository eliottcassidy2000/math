# Three moves from a tournament with 23 Hamiltonian paths

Take the six vertices $0,1,2,3,4,5$. Orient every pair from smaller to larger except for $4\to0$ and $5\to0$. This tournament $S$ has 23 directed Hamiltonian paths. The comparison count $C(T)=\binom{|V(T)|}{2}$ and the Hamiltonian count $H(T)$ give different readings of a move. An addition from $n$ vertices costs $n$ more comparisons, deletion from $n+1$ removes those $n$, and an edge reversal changes the answer to an existing comparison. From the six-vertex seed the three changes in $C$ are $+6,-5,0$. There are 64 possible assignments for an added vertex, six possible deletions and fifteen possible flips. The four isomorphism classes of smallest 23-path tournaments have different extension counts. [Full neighbourhoods](NEIGHBORS.md) · [All-order 23-path boards and their moves](EXTENSIONS.md)

## The four in 105 + 4 comes from pentagons

**FINITE-EXACT.** Add vertex 6 to $S$ with wins against $1,2,3,4$ and losses to $0,5$. The resulting board has 105 paths. Reverse $6\to2$ to $2\to6$ and it has **109**. Exactly 79 spanning orders work on both sides. The flip loses 26 and gains 30. The marked odd-cycle expansion gives a second explanation.

| Directed simple cycles and packings | Before | After |
|---|---:|---:|
| Triangles | 11 | 11 |
| Pentagons | 21 | 23 |
| Hamiltonian cycles | 8 | 8 |
| Unordered pairs of disjoint triangles | 6 | 6 |

On seven vertices, $H=1+2(c_3+c_5+c_7)+4d_{33}$. Every pentagon is a primitive directed cycle, and the two additional pentagons in the count contribute all four units. The changing pentagons are precisely those using the disputed pair. The two orientations admit four and six such pentagons respectively. Reversing $0\to3$ first changes the effect of reversing $6\to2$ from $+4$ to $-2$. The four labelled heights are $105,109,123,121$, with mixed difference of absolute value six. The number four follows from the actual cycle inventory at this board. [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/abs/2307.05569) · [Square and literal vertex orders](NEIGHBORS.md)

This move has a multiplicative extension. In an ordinal sum $T\to Q$, every Hamiltonian path runs through the two blocks in order. If $H(Q)=h$, the same physical reversal gives $105h\to109h$ at the same order. In Zeckendorf coordinates $105=89+13+3$ and $109=89+13+5+2$. Both additions at 121 use the carry $21+13=34$. [Fibonacci digits and the underlying path sets](ARITHMETIC.md) Earlier marked-cycle witnesses treat the simultaneous prime and sevenfold Chan–Pak targets, whose general coverage remains open. [Zeckendorf, summand and multiplicand constructions](../gauss_zeckendorf_sevenfold_20261129/README.md)

## What can 121 + 3 and 121 + 5 count?

Every tournament has an odd number of Hamiltonian paths. A partially specified comparison admits two precise readings of these even numbers. Take a completed board with path set $P$, and let $P'$ be the set after reversing one edge. Write $B=|P'\setminus P|$ for gained paths and $D=|P\setminus P'|$ for lost paths. Leaving that edge undecided and counting distinct available orders gives $|P\cup P'|=H+B$. Completing it by a fair coin gives mean $H+(B-D)/2$. These two quantities differ by $(B+D)/2$. [Rédei's parity theorem and its refinements](https://arxiv.org/abs/2307.05569)

**FINITE-EXACT.** Both target numbers have both readings starting at an actual height of 121. Each row below chooses a different comparison on the indicated board. All boards descend by deletions to the **same labelled 23-path seed** up to the explicitly given identification.

| Order | Target reading | Pair reversed | Completed flip height | Lost | Gained |
|---:|---|---|---:|---:|---:|
| 7 | $121+5=126$ distinct available orders | $1,6$ | 69 | 57 | 5 |
| 7 | $121+5=126$ mean of completions | $2,6$ | 131 | 21 | 31 |
| 9 | $121+3=124$ distinct available orders | $0,3$ | 103 | 21 | 3 |
| 9 | $121+3=124$ mean of completions | $0,5$ | 127 | 5 | 11 |

For order seven, add vertex 6 to $S$ with wins against exactly $0,1,4$. For order nine, the out-neighbour row masks in order are $(314,508,505,496,480,448,385,1,128)$, with bit $j$ indicating a win against $j$. The labels $(0,1,3,4,6,7)$ in that order induce $S$. Adding $2,5,8$ gives the actual path counts $23,37,73,121$. For example, on the last row the two completed counts are 121 and 127, with average 124. The other edge on this same board allows exactly three previously forbidden orders. [Open-pair constructions, including every gained order](ARITHMETIC.md) · [Independent checks](moves.py)

**PROVED using the finite core census.** No single 121-path tournament of any order has both 127 and 131 as one-flip neighbours. Consequently a fixed completed 121 at the center cannot give both fair means. The same global exclusion holds for an open-pair gain of three and an open-pair gain of five on one board. Moving the common center to 125 makes both fair means possible at order eight, with a $123\leftarrow125\to127$ fork reached from $S$ by two additions. [Smallest fork with center 125](NEIGHBORS.md) · [Obstruction for the two open-pair gains](ARITHMETIC.md)

For the fair-mean exclusion, factor $H$ over the linearly ordered strongly connected components. The only possibilities for its nontrivial factors are 121 or $11\cdot11$. In the first case a nontrivial component of height 121 has order at most nine by Busch's minimum, and at least seven by the full order-six spectrum. The exhaustive strongly connected cores give the following counts. The last column maximizes over vertices, cores, and choice of path start or end. [Busch's strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) · [Core list](strong121.txt) · [Census methods](ARITHMETIC.md)

| Core order | Classes at 121 | Classes with a flip to 127 | Classes with a flip to 131 | Classes with both | Greatest number of paths at one endpoint |
|---:|---:|---:|---:|---:|---:|
| 7 | 4 | 0 | 2 | 0 | 33 |
| 8 | 4 | 0 | 2 | 0 | 46 |
| 9 | 4 | 2 | 0 | 0 | 50 |

Internal flips give exactly the same heights after padding with sources and sinks. An arc between nonconsecutive components lies on no original spanning path. Reversing it gains at least $H$ paths by splitting the old paths at the distinguished endpoints as in the [open-pair injection](ARITHMETIC.md). For consecutive components the same injection still gains at least $H$. Two consecutive singleton vertices merely exchange places, leaving $H$ fixed. Between one singleton and the 121-core, the flip loses at most 50 of the old paths and therefore gains at least 71 net.

In the $11\cdot11$ case an internal reversal or a reversal between one core and an adjacent singleton leaves the other factor 11 intact. Neither 127 nor 131 is divisible by 11. A reversal between the two adjacent 11-cores loses at most $10^2$ paths, because a strong tournament has a Hamiltonian cycle whose rotations provide paths starting and ending at every vertex. Hence at most ten of the eleven paths can have a specified endpoint. The gain is at least 121 and the net increase is at least 21. These cases exhaust the flips and prove the exclusion at every order.

## One move, one comparison, and one unit of distance

**PROVED, with finite core checks.** Across all starting tournaments with 23 paths, the possible results of a deletion are exactly $\{1,3,5,9,11,13,23\}$. A single flip, even with arbitrary source and sink padding, reaches just $16\log_2 X+O(1)$ distinct heights up to $X$. For example append a sink 6 to $S$, which keeps 23, then reverse $1\to6$ to reach 109. Every 109-board reached that way is unable to reach 105 in one further move of any type. The $105\to109$ construction above uses a different 109-board. Height and order alone can lose the identity of a useful move. [Complete dyadic flip families and the two kinds of 109](EXTENSIONS.md)

There is an exact move distance to the prime 127. No 23-path tournament at any order reaches 127 in one addition, deletion or flip. The six-vertex seed $S$ reaches it in **two additions**. Add 6 beating $\{0,2,3,5\}$ to get 75, then 7 beating $\{0,2,3,4,5,6\}$ to get 127. If the first addition omits the win against 0, the two heights are 77 and 125. Thus the same 0–6 comparison lowers the first count by two and raises the second by two. The mixed contribution from the two apices changes by four. [All-order single-add exclusion](EXTENSIONS.md) · [Independent double-addition ledger](../height23_three_moves_midpoint124_126_20261130/README.md) · [Conditional means with two score-preserving square reversals](../height23_score_neutral_parity_square_20261130/README.md)

**PROVED.** When each of the three moves costs one operation, there is an exact distance formula for labelled tournaments $T$ and $U$ on possibly different rosters $V,W$. For $K\subseteq V\cap W$, let $d_K$ count the pairs in $K$ whose orientation differs. Then
$$
 d(T,U)=\min_{K\subseteq V\cap W}\bigl(|V\setminus K|+|W\setminus K|+d_K\bigr).
$$
Along any move sequence take $K$ to be the initial vertices that survive throughout and are present at the end. Every other initial vertex must be deleted, every other final vertex added, and every changed comparison among survivors flipped. These costs are disjoint. Conversely, delete the vertices outside $K$, flip precisely the $d_K$ survivor pairs, and add the missing final vertices with their desired incidences. This attains the cost for each $K$. On unlabelled tournaments one minimizes over partial bijections between the two rosters, comparing the surviving pairs under the chosen bijection.

In particular two attachments of a distinguished vertex to a fixed labelled base are at distance $\min(r,2)$ when their incidence strings differ in $r$ positions. For example the 105 board with new wins $\{1,2,3,4\}$ and the 121 board with wins $\{0,1,4\}$ differ in three places. Three flips suffice at fixed roster. Deleting the new vertex and adding it back with its new incidences takes just two moves, and passes through height 23. The six comparison choices on an addition remain independent even though the edit counts the whole addition as one operation. [Exact replay](moves.py) · [Earlier fixed-order arc-edit radius](../chanpak_edit_radius_20261123/EDIT-RADIUS.md)

## Recovering many chosen comparisons from the single new height

**PROVED.** Fix an attained height $h$, for example 23. For each $m\ge1$ there is a single board of height $h$ on which one addition can encode any $m$-bit word in the resulting ordinary Hamiltonian count. That count is at most $h(2^{2m+2}-1)$, and integer division decodes the word. In particular the one-addition heights from the whole height-$h$ family include $\Omega_h(\sqrt X)$ distinct values up to $X$. This construction gives an explicit inverse and a size bound for these choices. It does not establish the disk lower bound for general prime heights. [Earlier one-apex energy and representation work](../one_apex_join_representation_mass_pi2_over_12_20261106.md)

Place a board of height $h$ before a transitive chain. Let that board dominate the new vertex $x$ as well, so the total height factors as $hF$. In the chain call a position 1 if $x$ beats it and 0 otherwise. For a binary word $w$ on $L$ chain sites, every directed cycle goes through $x$. An odd cycle is specified by an ascending even-size subsequence with first bit 1 and last bit 0. Consequently
$$
 F(w)=1+2\sum_{i<j}w_i(1-w_j)c_{j-i},\qquad c_1=1,\quad c_s=2^{s-2}\ (s\ge2).
$$
For the coefficient count, choose an even subset of the intermediate sites; the other vertices support no directed cycles. This also gives $1\le F(w)\le2^L-1$ from all nonempty even subsets. Let $b$ be an $m$-bit word of binary value $N$ with most significant bit first. Use a fixed chain of $2m+2$ vertices. Set its word to $b0^{m+2}$. Summing the contributions with their last position in the last $m+1$ zeros gives
$$
 F(b0^{m+2})=F(b0)+2(2^{m+1}-1)N.
$$
The remainder $F(b0)-1$ lies between 0 and $2^{m+1}-2$. Hence
$$
 N=\left\lfloor\frac{H/h-1}{2(2^{m+1}-1)}\right\rfloor.
$$
Distinct words have distinct heights. Taking the largest $m$ with $h2^{2m+2}\le X$ gives the stated growth bound. By comparison, the proved one-flip growth at each fixed $h$ is logarithmic. This quantifies how much information can survive in $H$ after paying once for a vertex with many separately chosen incidences. [Fixed-height flip growth](EXTENSIONS.md) · [Encoding checks](moves.py)

**Reproduction.** Run `python3 -B moves.py` and `python3 -B neighbors.py` in this directory. The first program counts marked simple cycles and paths independently, checks the twelve strong-core flip decks and endpoint bounds, and compares the distance formula to a breadth-first search over all 18 tournaments on subsets of three fixed labels. The individual notes give the full-core enumeration and all-order flip-family replays.
