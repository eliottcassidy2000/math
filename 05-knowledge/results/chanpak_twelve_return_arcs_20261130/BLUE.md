# Which blue Hamilton frames can carry a transitive block?

A one-sided-persistent marked presentation on the thirteen-vertex contraction misses both $E_{61}$ neighbors at every inflated block width. This finite exclusion also covers a one-sided-persistent frame on the expanded tournament itself. The implication uses a restriction on the *locations* of homogeneous sets.

## Homogeneous sets form odd-step progressions

**PROVED.** In a tournament with Hamilton order $0,\ldots,n-1$ in which chord orientations depend only on length, each nonempty homogeneous set is an arithmetic progression with odd step (with singletons permitted). A set is homogeneous if each exterior vertex has the same relation to all its members.

If two members have an integral midpoint, the midpoint must belong to the set. At equal distances to its left and right, the midpoint has opposite relations to the two end vertices. Hence every consecutive gap between sorted members is odd. Two adjacent gaps then have even sum. The midpoint of their outside endpoints belongs to the set and must be the intermediate member. The gaps therefore coincide.

For row period $h$, meaning that translating both endpoints of a chord by $h$ preserves its orientation whenever both chords exist, the restriction to each residue class mod $h$ is Toeplitz in its own coordinates. The intersection of a homogeneous set with that class is therefore empty, a singleton, or an odd-step progression after rescaling by $h$. These are necessary conditions. Homogeneity also depends on the orientations of chords to the exterior. The [adaptive blue tiling theorem](../adaptive_eighth_wedge_blue_persistence_20261130/README.md) supplies exactly this period when a blue frame persists after a one-sided extension by $h$ sites.

**Sharp size threshold.** If a homogeneous set has size $w\ge2$ and exterior size $c$, it is a single interval whenever $2w>c+2$. A step of at least three would give $3(w-1)\le w+c-1$. At equality take $0,\ldots,3w-3$, orient the three residue classes cyclically modulo three, and orient each class by increasing order. The natural order is Hamilton, chord orientation depends only on length, and $\{0,3,\ldots,3w-3\}$ is homogeneous. Thus the directed triangle itself accounts for the first possible failure of the interval conclusion.

If the proper interval has $l$ sites on its left and $r$ on its right, all chord lengths up to $w+\max(l,r)-1$ point forward. Indeed a neighboring exterior site sees the whole interval uniformly and the prescribed path edge forces lengths $1,\ldots,w$ forward. Moving to the next exterior site imposes constancy on lengths $2,\ldots,w+1$, and continuing on each side proves the claim. Conversely these forward lengths suffice for homogeneity. Only the $\min(l,r)$ longest chords' *lengths* carry free bits. Contracting the interval leaves a Hamilton frame with all lengths through $\max(l,r)$ forward and the same remaining free bits. This argument shows that every proper interval module of size at least two in such a frame is transitive.

## The two cuts in the persistent presentations

**FINITE-EXACT.** At twelve exterior vertices the [inherited box](../chanpak_ten_boundary_flip_20261130/BOX.md) retains widths 39–47 for a 5–7 split and 37–50 for 6–6 and requires five disjoint returns. In particular every retained width satisfies the sharp interval test. We tested the larger class in which the *contracted* thirteen-site Hamilton frame is one-sided-persistent and its marked site is arbitrary. The contraction can be persistent even when its inflation fails to be persistent. Different labeled presentations can encode the same tournament.

| Cut | Matching 5 | Matching 6 | All surviving width readings | Readings at either target | Marked presentations also persistent after inflation |
|---|---:|---:|---:|---:|---:|
| 5–7 | 10,888 | 0 | 97,992 | 0 | 32 |
| 6–6 | 840 | 9,050 | 138,460 | 0 | 48 |

The full search considers $2^{11}\cdot13=26,624$ marked labeled frames before the cut and matching filters. The two nearest displacements from $E_{61}$ in the retained ranges are $-848958910081292892315757526939473$ for 5–7 and $+563750523767691688511671881135501$ for 6–6. The respective records have (mask, zero-based mark, width) equal to $(1246,1,40)$ and $(171,1,38)$. Bit $d-2$ marks a backward chord length $d$. The two cuts have the same nearest displacement when persistence also holds after inflation, namely $-508456629756790831991972915519223535$ at mask 1984 and width 42 with marks 5 and 6 respectively. Here both inflations give the same unmarked tournament on the same path.

For each admissible exterior order use a polynomial variable $t$. Each gap usable for an optional visit to the block gives a factor $t$. A compulsory gap gives $t-1$, since inclusion-exclusion excludes assignments missing that gap. A gap that admits neither a visit nor a direct arc kills the order. Exterior endpoints are optional visit sites when compatible with the mark. If the sum over all orders is $P(t)=\sum_j a_jt^j$, then the exact width-$w$ path count is $\sum_j a_j j^w$ for $w>0$. Once a block vertex is assigned to a gap its order within the transitive run is forced. With twelve exterior vertices there are at most seven available gaps in a valid order. Computing $P$ by subsets and last vertex shares all partial orders; coefficient absolute values are bounded by $12!\,2^7$. The replay checks the highest base against the matching theorem on every case and separately counts Hamilton paths by ordinary subset DP at widths one and two in each cut / matching stratum.

Run in this directory:

```sh
c++ -O3 -std=c++17 BLUE.cpp -o /tmp/chanpak-blue-returns
/tmp/chanpak-blue-returns | python3 -B BLUE.py
```

## Sources, sinks and intrinsic converse symmetry

**PROVED.** A self-converse tournament remains self-converse after adding $l$ true sources and $r$ true sinks in transitive order if and only if $l=r$ or the original tournament is transitive. Its ordered word of strong component isomorphism classes is unique. Converse reverses this word and dualizes the letters. For a self-converse word $W$ and singleton letter $s$, the equality for unequal strips reduces by cancellation to $s^kW=Ws^k$ with $k>0$. Successively comparing initial letters forces every letter of $W$ to equal $s$. Equal strips always work and preserve the path count. This distinguishes a true source at the endpoint of a Hamilton frame from an arbitrary new endpoint in the preceding blue extension theorem.

For a candidate attaining either target with twelve exterior vertices, the wide block is intrinsically unique. Two intersecting transitive modules have a transitive modular union: an exterior site sees both uniformly via their intersection, and for $x\in A\setminus B$, $z\in B\setminus A$ with $x\to z$, we have $x\to B$ and $A\to z$. Thus no directed triangle in the union contains both $x$ and $z$. Two distinct blocks of the prescribed width must intersect since $w>12$; their union would have fewer than twelve exterior vertices, contrary to the inherited bound. Every converse symmetry must fix that block as a set and exchange its two flanks. In particular **a self-converse endpoint can occur only on the balanced cut**, even without a distinguished Hamilton viewpoint. This intrinsic conclusion allows any converse symmetry of the actual inflated tournament.

On the balanced cut a self-converse endpoint admits an involutory converse symmetry. The group of preserving-or-reversing permutations has even size, and an order-two permutation preserving a tournament would exchange the ends of an arc with each other, which is impossible. Pair each exterior vertex with its image on the other flank. In paired coordinates the $6\times6$ return matrix is symmetric. An exterior arc flip preserves that same involution exactly when its endpoints are partners under reflection. Hence a common involution on both endpoints requires toggling one diagonal entry of the return matrix. If its top coefficient is written $6!\operatorname{per}(X)$, that coefficient changes by $\pm6!\operatorname{per}(X_{\hat i})$, the principal permanental minor. The [coefficient identity](../tournament_count_permanent_eth_20261130/README.md) also reads zero when there is no perfect matching. Endpoints having different converse involutions are not covered by the diagonal-flip condition.

**Five returns force a strong endpoint.** Every tournament attaining either target with a twelve-exterior block is strongly connected. A true exterior source or sink could be deleted without changing the count or block, violating the eleven-exterior exclusion. Each of the five disjoint return arcs closes a directed triangle through every block vertex. Their ten distinct exterior endpoints and the entire block therefore lie in one strong component. At most two exterior sites remain. Any other strong component must then be a singleton, and if there is another component either the first or the last component is a singleton. This would give the forbidden source or sink. In general the same proof applies to an exact count at a minimal exterior budget $c$ around a transitive block with a nonempty return matching of size $m$ as soon as $c-2m\le2$. A nontrivial external strong component costs at least three vertices, the size of the first directed triangle.

## Long cycles forced by a matching give lower bounds on every visit coefficient

Let $B_{r+1}$ be the sum, over unordered packs of $r$ directed cycles meeting exactly at the mark, of the Hamilton counts on the remaining sites including the mark. The [visit formula](../chanpak_square25_dilation_20261123/EXTENSIONS.md) gives the contribution $B_{r+1}r!(r+1)!{w\brace r+1}$ to the expanded path count.

**PROVED using the finite core weights below.** If the return matrix has a matching of size $m\le6$ and $r\ge1$, then
\[
 B_{r+1}\ \ge\ \sum_{j=r}^m \binom mj {j\brace r}\,h_{m-j},\qquad
 (h_0,\ldots,h_6)=(1,3,9,31,117,459,1049).
\]
For the minimal twelve-exterior targets the resulting coefficient floors are

| Matching | $B_1$ | $B_2$ | $B_3$ | $B_4$ | $B_5$ | $B_6$ | $B_7$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5 | 625 | 1,001 | 700 | 205 | 25 | 1 | 0 |
| 6 | 1,049 | 5,283 | 4,861 | 1,970 | 380 | 33 | 1 |

In the first row $B_7=0$ is exact. To prove the inequality fix a matching. Choose $j$ arcs and partition them into $r$ nonempty groups. Each group together with the mark induces a strong tournament because its marked triangles cover the sites and intersect at the mark. By Camion's theorem that group admits a directed Hamilton cycle. Choose one cycle per group. Distinct partitions give distinct packs because the exterior supports recover the groups. Each residual still has $m-j$ intact matched pairs. Restricting to these with the mark gives at least $h_{m-j}$ Hamilton paths by the next argument. Monotonicity under adding vertices follows from the positive odd-cycle packing formula. The strong thirteen-site contraction gives the additional $B_1\ge625$ by [Busch's bound, THM-4744](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md).

Here is the short computation behind the height bounds $h_m$. In the [odd-cycle formula of Grinberg and Stanley](https://arxiv.org/abs/2307.05569), an unordered family of vertex-disjoint directed odd cycles contributes two per cycle multiplicatively. Label $m$ matched pairs. For a subset $S$ of these labels let $H_S$ count Hamilton paths on the mark and exactly those pairs. The total weight $W(S)$ of odd-cycle families hitting at least one vertex in *every* pair of $S$ and using only these sites and the mark is
\[
 W(S)=\sum_{A\subseteq S}(-1)^{|S|-|A|}H_A.
\]
For $S$ empty this is one. At every positive size the induced tournament is strong of odd order, so its spanning cycle supplies weight two. For sizes one through four direct enumeration gives the stronger minima below. The search visits all strong isomorphism classes with a full matching at some root, then every eligible root and every perfect return matching in each. Subset Hamilton DP supplies every term of the inversion. Counting families by their exact support gives $H_{[m]}=\sum_{S\subseteq[m]}W(S)$, giving preliminary bounds 353 and 867 at five and six pairs.

| Number of pairs | Qualifying underlying classes | Minimum Hamilton paths | Minimum $W([m])$ |
|---:|---:|---:|---:|
| 1 | 1 | 3 | 2 |
| 2 | 5 | 9 | 4 |
| 3 | 234 | 31 | 12 |
| 4 | 127,797 | 117 | 36 |

**The five-pair minimum is exactly 459, with one isomorphism class.** Any qualifying eleven-site core has a qualifying nine-site core obtained by deleting one matched pair. A height at most 625 forces both that nine-site core and either ten-site intermediate to have height at most 625 by monotonicity. From all the qualifying nine-site classes in this range, enumerate every single-vertex insertion of height at most 625, retaining even reducible intermediates. Deduplicate by isomorphism and insert the final site with every contact mask. Test every possible root for a perfect return matching. The census gives 2,777 nine-site seeds, 7,043 ten-site classes and one eleven-site minimizing class. A representative has outgoing masks $16,1,19,7,682,79,31,367,127,1519,511$ on vertices $0,\ldots,10$, with root 4. The [existing exact insertion helper](../chanpak_63_group_actions_20261129/group_extensions.cpp) shares all the height evaluations at each parent.

Now take six pairs. On each of the six five-pair restrictions, the exact weight exceeds its preliminary baseline 353 by at least 106. Relative to the subset weight floors $1,2,4,12,36,2,2$, write $D_j$ for summed weight excess on $j$-pair supports. We have $D_0=D_1=0$ and $D_2\le90$: each of the fifteen two-pair supports has excess at most six since every five-site tournament has at most 15 Hamilton paths. Summing over deletions of one pair gives $636\le4D_2+3D_3+2D_4+D_5\le90+3\sum_jD_j$. This proves the six-pair bound $867+182=1,049$.

**A closed rule for the minimizing family.** On a transitive exterior ordered in the forward direction, write $R$ at an out-neighbor of the mark and $U$ at an in-neighbor. A full return matching exists exactly when this word of $m$ copies of each letter has at least as many $R$ as $U$ in every prefix, the Dyck condition. Match each $U$ to an unmatched earlier $R$. Each directed odd cycle must use the mark, and it consists of that mark and an even-length increasing subsequence from an $R$ to a later $U$. For endpoint distance $d$, the number of such cycles is $q(1)=1$, $q(d)=2^{d-2}$ if $d\ge2$. This counts the even subsets of the $d-1$ intermediate letters. Moving an adjacent $UR$ to $RU$ creates the new distance-one pair and weakly increases every other affected distance. It strictly raises $H$ because $q$ is nondecreasing and all odd-cycle packs have at most one cycle here. Every Dyck word can be obtained from $(RU)^m$ by these moves: its $j$th $R$ is weakly earlier than position $2j-1$, so move the successive $R$'s left into their prescribed positions.

It follows that the unique minimizing word for a transitive exterior is $(RU)^m$. Its path count is
\[
 1+2m+\sum_{d=1}^{m-1}(m-d)4^d=\frac{4^{m+1}+6m+5}{9}.
\]
Every subset of these matched pairs still alternates. Binomial inversion gives full-support weight $4\cdot3^{j-2}$ for every $j\ge2$. Thus the same construction attains the unrestricted path minimum for one through five pairs. At six pairs the unrestricted minimum lies in $[1,049,1,825]$.

A board-specific version also credits unbalanced supports. For any nonempty exterior subset $S$ on which the induced return graph has no isolated vertex, the marked triangles again put $S$ and the mark in one strong component. Such a set supplies a cycle on exactly that support, of any parity in the visit formula. Sum over unordered families of $r$ disjoint such supports. For a residual set $R$, its contribution is at least the larger of $h_{\nu(X[R])}$ and Busch's minimum for one plus the number of nonisolated sites in $X[R]$ (use one for an edgeless residual). This sum also bounds $B_{r+1}$ from below without choosing the internal orientations. It includes every partition of intact matched pairs in the uniform lower bound.

```sh
c++ -O3 -std=c++17 BLUE-cores.cpp -o /tmp/chanpak-blue-cores
for n in 3 5 7 9; do gentourng -cq "$n" | /tmp/chanpak-blue-cores "$n"; done
c++ -O3 -std=c++17 BLUE-five.cpp -I/opt/homebrew/include -L/opt/homebrew/lib -lnauty -o /tmp/chanpak-blue-five
gentourng -cq 9 | /tmp/chanpak-blue-five
```

## A gain of two requires opposite triangle witnesses

**PROVED.** For an arc $u\to v$ lying on no directed triangle, reversing it gives
\[
 H(T')-H(T)\ \ge\ 2\sum_{u\to z\to v} H(T-\{u,v,z\}),
\]
with $H(\varnothing)=1$. Indeed every predecessor of $u$ other than $v$ also beats $v$, and $u$ beats every successor of $v$ other than $u$. Embed the old odd-cycle packs in the new ones by swapping consecutive $u,v$ on a cycle when the arc occurs, and otherwise keeping the pack. This preserves the odd cycle lengths, is injective by undoing the swap when $v\to u$ occurs, and preserves the weights. A pack using the new triangle through $u,z,v$ lies outside the image, and any residual odd-cycle pack can accompany it. Distinct intermediate $z$ yield disjoint sets of packs. If there are no intermediates either, then $u,v$ are twins and their transposition identifies the two tournaments.

On a twelve-exterior frame with five disjoint returns, deleting two exterior endpoints and one other site leaves at least two intact returns and at least $t=w-1$ block sites. Two disjoint matched pairs force $B_1\ge9$, $B_2\ge7$, $B_3\ge1$ by the partition formula. These supply at least $2\cdot3^t+2^t+1$ residual paths. Consequently an exterior arc with gain of magnitude two would have to lie on a cyclic triangle *in both orientations*. Two same-flank endpoints require opposite splitters among distinct exterior sites. Two cross-flank endpoints already have the block as a splitter in one direction and require an exterior splitter in the other. For the adjacent $UR$-to-$RU$ move above, relabeling the two consecutive exterior sites realizes a single physical covering-arc reversal. It gives a strict increase at every width, with at least one new triangle per block site.
