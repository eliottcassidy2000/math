# The nearest paired-tournament Moore codewords are exactly label transpositions

**PROVED, conditional on existence.** Fix 3,250 labels. For each degree-57 Moore graph let its two-graph record triples containing an odd number of its edges. Equivalently, store the entrywise product of two tournament sign matrices, up to vertex switches. The canonical sign selects the sparse Moore adjacency from the two complementary triple systems.

* The least distance in relative pair signs between distinct labeled codewords is **224**. Exactly the transpositions of two labels attain it. Every other pair of codewords differs on at least **242** canonical pair signs. Allowing vertex switches or converse of one observer gives the same minimum distance.
* The least distance on unordered triple bits is **702,464**, again precisely for transpositions. The changed triples identify the two swapped labels without either individual tournament or an initial orientation.
* Each codeword has exactly $\binom{3250}{2}=5{,}279{,}625$ nearest neighbors. Joining codewords at their least positive distance therefore recovers exactly the relabeling orbits.

Here a relative pair sign changes if exactly one of the two observers reverses that arc. The sign data can also be read with the first observer held fixed. The earlier exact correspondence with triple codegrees 112 and 3,136 leaves the existence of any codeword open. The previously established minimum for edits preserving a specified rooted tree was 112 **removed** edges. The argument here treats unrestricted labeled graphs and characterizes every edit of that size. [Two-graph equivalence](../moore_even_odd_pentagon_20261202/TWO-GRAPH.md) · [Earlier rooted bound](../moore_rooted_trade_fibonacci_20261130/README.md)

## Unrestricted contact changes

Suppose two distinct Moore graphs $G,G'$ on the same labels lose and gain $q$ edges each. Write $k_x$ for the number lost at $x$, $m=\max k_x$, and $s$ for the number of changed sites. We prove that **$q\le120$ forces a single transposition**. We use the established address-free estimates
$$q\ge85,\qquad s\ge\max\{114,1+2m,1+m(58-m),1+(57-m)^2\},\qquad 2q\ge s+m-1.$$
They require only girth five and the Moore equations. Together these imply $q\ge135$ for $m\le54$. [Address-free support inequalities](../moore_address_free_contact_bounds_20261130/README.md)

Choose $v$ attaining $m$, and write $X=N_G(v)\setminus N_{G'}(v)$, $Y=N_{G'}(v)\setminus N_G(v)$. Both sets have size $m$. First exclude $m=55$ at $q\le120$. Here $s\ge166$, leaving at most $2q-m-(s-1)\le20$ units of degree beyond one per other active site. Thus every $w\ne v$ gains at most 21 neighbors, and $K=\sum_{x\in X}k_x\le75$. The old neighbors in $X$ of any $w\ne v$ number at most one, since any two members of $X$ already share $v$. If $w$ gains $a_w$ neighbors in $X$, its new neighborhood contributes at most $\binom{a_w+1}{2}\le11a_w$ pairs of $X$. The site $v$ contributes none. The graph on $X$ had no old edges, so it has at most $K/2$ new edges. Every pair of $X$ must now either be an edge or have a common neighbor, which would require
$$\binom{55}{2}\le K/2+11K\le862.5.$$
The left side is 1,485. Thus $m\in\{56,57\}$.

For each $x\in X$ contract the old star $\{x\}\cup(N_G(x)\setminus\{v\})$ into one block. These stars are disjoint because $G$ has neither triangles nor squares. Keep every remaining vertex except $v$ as its own block. Retain just the **gained edges away from $v$**, joining their corresponding blocks and retaining multiplicities. Any two of the $m$ star blocks have distance at most two in the resulting graph. Indeed a path of length at most two between their centers in $G'$ avoids $v$. A retained edge on it is in the old star of its endpoint center, while each gained edge is available after contraction.

The number of retained gains is $q-m=m-1+b$, where $b=q-2m+1\ge0$ by connectivity of the marked star blocks. We need the following elementary count. If the $m$ marked blocks in a graph with at most $m-1+b$ edges are pairwise within distance two, $3m>2(m-1+b)$, and $m>2b+3$, the simple graph obtained by discarding loops and repeated edges has a marked vertex of degree one. Otherwise every marked vertex has degree at least two, and one has exactly two by the first inequality. Above baseline degree two at each marked vertex and zero elsewhere the total degree surplus is at most $2b-2$. The two neighbors of this degree-two vertex have total degree at most $4+2b-2$. Their distance-two ball therefore has size at most $1+4+2b-2<m$, a contradiction.

The neighbor of the marked degree-one block must be adjacent to every other marked block, apart from possibly itself. Set aside one such central edge per marked block other than the central one. At least $m-1$ edges have then been used, even if the center is unmarked. The remaining at most $b$ edges spoil at most $2b$ pendant marked blocks, including loops and multiplicities. At least
$$L=m-1-2b$$
marked blocks therefore have exactly one actual gained edge each, leading to the same central block.

For any two of these leaves the new path between their original centers must cross both pendant edges. Its length is at most two. Consequently both edges start at the actual leaf centers and end at the **same physical site** $w$ in the central block. Applying this argument to all pairs yields $L$ changes of $vx$ to $wx$, $x\in X$. Applying it in reverse gives $L$ changes of $w'y$ to $vy$, $y\in Y$. For $m=56$ the worst bounds at $q=120$ are $b=9$, $L=37$. For $m=57$ they are $b=7$, $L=42$. Both satisfy the two inequalities of the degree-one calculation.

The two physical sites must agree. If they differed, $v,w,w'$ and the other changed sites would require $2q\ge m+2L+s-3$. At $m=56$ the right side is at least 241, and at $m=57$ it is at least 253. Now transposing $v,w$ in the old graph makes at least $4L$ of the changed unordered pairs just found. Any transposition in a degree-$d$ Moore graph changes exactly $4(d-1)$ pairs, since the two sites have exactly $2(d-1)$ outside neighbors adjacent to just one of them. At $d=57$ the transposed graph and $G'$ thus differ on at most
$$2q+224-8L\le168<170.$$
Any nonempty disagreement between two Moore graphs needs at least $2\cdot85=170$ pairs by the address-free inequality. The transposed graph equals $G'$. This proves the claim and the distance gap. [Exact transposition footprint](../moore113_farey_elliptic_archive_20261201/README.md)

## Vertex switches and triple markings

Let $F=E(G)\triangle E(G')$. A relative vertex switch toggles a complete cut $C$ of size $a(n-a)$, $n=3250$. In either degree-57 graph the cut contains at most $(57+8)a(n-a)/n$ edges. Indeed the Laplacian has top eigenvalue $57+8$, and the squared norm of the centered shore indicator is $a(n-a)/n$. Consequently
$$|F\triangle C|-|F|\ge(1-260/3250)|C|.$$
Every nontrivial relative switch strictly increases the distance. With an additional global sign reversal, the complete graph minus a cut has at least $n(n-2)/4$ edges, while $|F|\le57n$. The complemented distance is strictly greater than $|F|$ as well. Thus the canonical disagreement is the unique minimizing relative gauge. All its vertex degrees are even since both graphs are regular. Any relative switch toggles all degree parities by the same bit because $n$ is even.

The triple disagreement is the set $\delta F$ of triples containing an odd number of changed pairs. If $e=|F|$, $d_i$ are its degrees, and $t$ its triangle count, elementary counting gives
$$|\delta F|=e(n-2)-2\sum_i\binom{d_i}{2}+4t\ge e(n-228),$$
using $d_i\le114$. For a non-transposition $e\ge242$, so the triple distance exceeds $702{,}464$. Complementing one triple system also gives a larger distance since $|\delta F|\le 57n(n-2)$. At a transposition the changed-pair graph is $K_{2,112}$ with 3,136 isolated sites. Exactly the triples containing one site from each of those three parts change, giving $2\cdot112\cdot3136=702{,}464$. Two sites in the same part never co-occur in a changed triple, while sites in different parts always do. The part of size two recovers the unique swapped pair. Finally the complete bipartite edit support is orientation-even in the Andersson sense: its unequal shores are preserved by every automorphism, so orienting every edge from the smaller shore to the larger gives an invariant orientation. This uses the actual minimizing support and is independent of the parity of an individual observer's tournament arcs. [Orientation sign on marked Moore pieces](../moore_even_graph_gluing_20261202/README.md)

Run `python3 -B moore_check.py` in this directory. It verifies all numerical inequalities for $85\le q\le120$ and reads the three parts back from the actual triple disagreements for all 45 Petersen and 1,225 Hoffman–Singleton label transpositions. The degree-57 claims follow from the proof.
