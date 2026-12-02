# Moore crossing bounds and marked Kuratowski subdivisions

**PROVED, conditional on existence.** The usual crossing number of any degree-57 diameter-two Moore graph satisfies
$$145{,}386{,}713\ \le\ \operatorname{cr}(G)\ \le\ 504{,}968{,}021.$$
The parity/path-block interval was $145{,}319{,}410$ to $508{,}394{,}972$. The concurrent eight-site path construction narrowed it to $145{,}372{,}612$ through $505{,}287{,}673$. [Eight-site path comparison and Moore triples](../moore_crossing_kuratowski_primitive_triples_20261202/README.md) The lower improvement comes from ordering lanes at both ends of each physical edge and discarding crossings forced between complete-graph routes with a common endpoint. The upper improvement uses actual spanning paths from the Moore branches. Those same branches contain uniform three-edge subdivisions of arbitrary loopless multigraphs on the 57 heads of maximum degree at most 28. In particular they support marked Petersen and Kuratowski flow witnesses without an assumption that an induced Petersen graph exists. [Previous interval and routing conventions](../moore_crossing_parity_path_blocks_20261202/README.md)

## The exact centered-port toll

Write $d=57$, $h=(d-1)/2=28$, $n=d^2+1$, and $m=nd/2$. Draw the complete graph on the same sites by following each pair's unique path of length one or two in a crossing-minimal good drawing of $G$. Crossings of host edges occur in boxes where two parallel bundles pass through one another. Inside a small vertex disk, passing paths follow chords between groups of ports, while terminal paths follow rays to the center. Each incident host edge carries $d-1$ through lanes for each end, and one direct lane. Small separated port intervals and generic infinitesimal perturbations realize the specified crossing orders. [Routing by the unique paths](../moore_crossing_routing_20261202/README.md)

Put the $d$ port directions at equal angular spacings. In each disk there are $\binom d4$ alternating chord pairs using four distinct groups. In a triple of distinct groups, a chord crosses the ray from the third precisely if the triple lies in an open semicircle and the third ray is in the middle. This gives $d\binom h2$ choices times $d$ terminal rays. Two passing chords with a common port group share a complete-graph endpoint and can be ignored for independent crossings. They can also be drawn disjoint by reversing the target-port order within their common group.

It remains to order each *physical* bundle consistently at its two ends. Call the through sets $A,B$, with the direct route $D$. In a common transverse order, a through lane wants to lie on one specified side of every terminal lane at its own end to avoid chord–ray crossings within that port. At each end exactly $h$ through lanes prefer the left and $h$ prefer the right. The order
$$A_L,\ B_L,\ D,\ B_R,\ A_R$$
meets all requirements except one in each left–left or right–right pair of opposite through types. Inside each subgroup use the order avoiding crossings of its through chords. The direct lane incurs no toll and there are exactly $2h^2$ same-port crossings per physical edge. The conflicting routes have disjoint complete-graph endpoints by triangle-freeness. The independent-crossing toll in all disks is therefore
$$L=n\left[\binom d4+d^2\binom h2+d h^2\right]=5{,}420{,}415{,}000.$$

This is the minimum disk toll **within this centered straight-chord and radial model**. For arbitrary generic port directions let $h+a_{v,e}$ be the number of other directions in the clockwise semicircle from port $e$ at $v$. Their deviations sum to zero at $v$. The three-group contribution grows by $d\sum_e a_{v,e}^2/2$, by expanding $d\sum_e\binom{h+a_{v,e}}2$. Left–left and right–right preferences across host edge $vw$ force at least $2h^2-2|a_{v,e}a_{w,e}|$ conflicts, even when measured in reversed transverse coordinates. The saving against the balanced toll is at most $a_{v,e}^2+a_{w,e}^2$. The resulting total cannot decrease.

## Rooted crossings which cannot contribute to the independent odd count

Let $C$ count host crossings, with $C_1$ of them having an edge between the endpoint sets of the two crossing edges. There is at most one such connecting edge, by the absence of triangles and squares. At each root $v$, the complete-graph routes from $v$ form the paths of a depth-two spanning tree in $G$. A host edge $ab$ belongs precisely to the trees rooted in $N(a)\cup N(b)$. The two neighborhoods are disjoint. Each cross pair of endpoints of independent edges has one common neighbor unless adjacent, when it has none. Thus a crossing without a connecting edge occurs in four rooted trees, each time between two leaf edges. A crossing with a connecting edge occurs in three trees. In two of them it is between a root edge and a leaf edge, and in the third between two leaf edges.

Count box parities between the complete-graph routes with common endpoint $v$, summing over $v$. Each root–leaf crossing contributes an odd pair consisting of one direct and one length-two route, since the two initial root edges cannot cross. This supplies exactly $2C_1$ pairs. There are $4C-3C_1$ leaf–leaf events. Each belongs to a unique pair of leaf routes in that root tree. In its box parity the two initial edges do not cross. Only crossings of one initial edge with the opposite leaf edge can cancel its parity. Every root–leaf event can affect at most $d-1$ such leaf pairs, one for each continuation along its root edge. Consequently the number $U$ of odd box pairs sharing a complete-graph endpoint obeys
$$U\ge\max\{2C_1,\ 4C-(2d-1)C_1\}\ge\frac{8C}{2d+1}.$$
Each pair sharing an endpoint has exactly one root. Its box parity can be subtracted before any vertex-disk toll is charged.

For completeness put $T=\binom n2-m$, and let $F_V(s)$ be the concave piecewise-linear function
$$F_V(s)=(2d-1)s-Vj(j-1)-2j(2s-Vj),\qquad j=\lfloor2s/V\rfloor.$$
For $s$ marked host edges with degrees $t_v$ at at most $V$ vertices, $(2d-1)s-\sum_v t_v(t_v-1)$ routes hit an odd number of them. Balancing integer degrees bounds this by $F_V(s)$. Applying it first at the crossing set of each host edge, then at the odd crossing set of each length-two route, gives twice the all-pairs odd-box count at most $A+T F_{n-1}((A-2C)/T)$, with $A=mF_{n-2}(2C/m)$. This is the earlier two-stage Jensen estimate. The independent odd crossing theorem gives
$$
Z(n)\le L+\tfrac12\{A+TF_{n-1}((A-2C)/T)\}-8C/115,
$$
where $Z(n)=\tfrac14\prod_{i=0}^3\lfloor(n-i)/2\rfloor$. Up to the asserted lower bound the two floor indices are at most one and three, respectively, so the right side is increasing even after the correction. At $145{,}386{,}712$ and the next integer, 230 times the right side minus 230 times the left is $-1{,}093{,}472$ and $1{,}440{,}422$. [Box estimate](../moore_crossing_parity_path_blocks_20261202/README.md) · [Schaefer and Štefankovič, independent odd crossing number](https://arxiv.org/abs/2611.21516)

## A two-page drawing from the 56 parallel branch paths

At any root, order its heads $0,\ldots,56$. Each has 56 leaves. Between two leaf branches the contacts are a perfect matching, by the unique route to the opposite head. Following successive matchings from branch zero through 56 partitions all 3,192 leaves into 56 paths of order 57. Assign head $t$ to a different path for $1\le t\le56$. The root and head zero form a two-site block. On the assigned path, the head can be attached to the leaf at position $t$. Cutting just before or just after it produces two path segments of lengths $(t,58-t)$ or $(t+2,56-t)$ including the head. Drop any empty segment. Split a segment of length $a$ into $\lceil a/11\rceil$ nearly equal consecutive parts. Choose the option with fewer parts, then smaller sum of squared lengths, then the first option at ties. This yields a spanning path cover as follows. [Root branch matching structure](../moore_rooted_trade_fibonacci_20261130/README.md)

| Path order | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Number | 1 | 2 | 2 | 2 | 2 | 8 | 16 | 82 | 152 | 70 |

Randomly order the $k=337$ blocks around the book spine and reverse each independently. All path edges can be crossing-free. For external edges use the two-page rule assigning the page by which of the consecutive residue intervals of lengths $(k+1)/2,(k-1)/2$ contains the sum of the block labels. For four distinct blocks the crossing probability is $p_0=Z(k)/(3\binom k4)$. For two disjoint edges with one shared block it is $u=(k-1)/(4k)$. Indeed the two label sums are uniform ordered *distinct* residues: for prescribed different sums the shared label $i$ can be anything except the two values whose doubles are those sums. The same-page probability is $(k-1)/(2k)$, and the independent reversal at the shared block supplies the other factor $1/2$. For two shared blocks the probability is $1/2$. [de Klerk, Pasechnik and Salazar, two-page construction](https://arxiv.org/html/1207.5701#S5.SS1)

Write $E=89712$ for the number of nonpath edges, $D_0=4019213296$ for their disjoint pairs, and $P_0=43659942$ for the bound on shared-block incidences of disjoint external pairs. These values follow from residual degrees $56,55,\dots,55,56$ in each block: subtract their within-vertex binomial sums from $\binom E2$ for $D_0$, and for $P_0$ sum degree products over two different sites in each block.

For two blocks of orders $a,b$, their interblock edges give sites of an $a\times b$ grid of pairwise Manhattan distance at least three. Distance one or two creates a triangle or square along the two original paths. For $2\le a,b\le11$ the integer replay gives the following bound: with $e$ edges between the two blocks and $Q_{ab}$ disjoint such pairs, $2Q_{ab}\le e(w_a+w_b)$, with
$$
(w_2,\dots,w_{11})=(1/2,1/2,3/2,13/6,3,111/26,11/2,120/17,17/2,266/25).
$$
For verification, enumerate the exact maximum grid packing by retaining the previous two row masks. In each row occupied sites have spacing at least three, in consecutive rows their column indices differ by at least two, and rows two apart have disjoint masks. For every $e$ up to the packing maximum, bound $Q_{ab}$ by $\binom e2$ less the minimum number of pairs sharing either endpoint, obtained by balancing $e$ degrees over $a$ and $b$ sites separately. Charging $w_a$ per incident external edge to each block and dividing by two gives $Q\le754573$ for the total double-block pairs.

There can also be nonpath chords inside a block. If there are $c$, the disjoint *external* pair count loses at least $c(E-1-112)/2$ from $D_0$, since each chord meets at most 112 other nonpath edges and a chord pair can be counted twice. Each chord can be drawn in one page and cross at most $9\cdot57$ edges, by charging to sites strictly inside its block interval. This cost is smaller than its saved $p_0(E-1-112)/2$. With $u>p_0$ and $1/2-2u+p_0>0$, the expected total is at most
$$p_0D_0+(u-p_0)P_0+(1/2-2u+p_0)Q.$$
Taking its integer part proves the upper bound.

## Simultaneous Petersen and Kuratowski routes

At any root take any loopless multigraph $F$ on a subset of the branch heads. If $\Delta(F)\le28$, it has a simultaneous realization in which each prescribed edge is a three-edge path through a leaf in each of its endpoint branches. Process the edges in any order. At most $2(\Delta(F)-1)\le54$ of the 56 possible matching edges are excluded by previously used endpoint leaves. Thus all edge paths have disjoint interiors. This includes a uniform subdivision of $K_{29}$ as well as any specified cubic Petersen template. No unused head is needed as an interior vertex.

For a physical flow consequence, take **three parallel copies** of every edge of a specified Petersen graph on ten chosen heads. Maximum degree nine satisfies the criterion. In each copy delete the three abstract edges at one marked vertex. Suppressing its three former degree-two neighbors gives $K_{3,3}$ with three stretched diagonal edges. The earlier integral grid circulation
$$Z=\begin{pmatrix}-2&0&2\\1&-1&0\\1&1&-2\end{pmatrix}$$
has zero row and column sums, energy 16 and extra diagonal energy 9. Give the corresponding current to every physical edge of each route. In the three copies there are three physical edges per template edge and three copies, so the actual extra, base and full squared energies are $81,144,225$. The lengths are $9,12,15$. Sharing terminal heads preserves current conservation. The spoke contraction of a single Petersen template gives a $K_5$ minor and retains its different flow metric, while a uniform topological $K_5$ is also available directly on any five heads. The physical length-three subdivision entails no ordinary induced Petersen claim. [Marked Kuratowski exits and energy decomposition](../petersen_kuratowski_flow_triangles_20261128/README.md)

The branch partitions have a separate symmetry constraint: in any rooted degree-57 chart their matching permutations generate a primitive, nonsolvable group on 56 leaves. This property concerns the permutations implementing the routes; it does not assume vertex transitivity. [Invariant-subspace and block-system proof](../moore_triple_obstructions_and_primitive_transport_20261202/README.md)

Run `python3 -B crossing_check.py` in this directory. It checks the integer bounds, simultaneous lane order, spanning path schedule, every small grid packing and marked flow data. No adjacency of a degree-57 Moore graph is assumed available.
