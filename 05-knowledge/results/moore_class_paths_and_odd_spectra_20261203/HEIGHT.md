# The ordinary height of every shifted degree-57 lift

**CONDITIONAL on existence.** Every tournament class produced by a degree-57 Moore graph in the size-3,251 two-tiling encoding has at least
$$
                  3126\cdot1450!>5.38\cdot10^{3959}
$$
ordinary directed Hamiltonian paths. The bound applies to each order and to all compatible fibres, irrespective of how many of the paths decode a Moore graph. The [earlier dense bounds](../moore57_oriented_supergraphs_20261202/TOURNAMENT.md) concern the different, size-3,250 completion with no index shift.

For comparison, every Hoffman–Singleton lift has at least three disjoint cyclic triangles: after deleting two such triangles, its [vertex connectivity of seven](ARITHMETIC.md) still leaves a strong tournament. The positive odd-cycle expansion of the Hamilton-path count therefore gives $H(T)\ge(1+2)^3=27$, including for the two classes whose filtered counts are 7 and 21. [Grinberg and Stanley, odd-cycle expansion](https://arxiv.org/abs/2307.05569)

Fix an order on the 3,250 graph sites. Split into two sets of 1,625 each. We first show that the crossing Moore edges contain a matching of size at least 1,563. Write $n=3250,d=57,m=1625$. The Moore adjacency has nonprincipal eigenvalues 7 and $-8$, by $A^2+A=56I+J$. For disjoint nonempty subsets $X,Y$ with no crossing edges, center their indicator vectors and apply the spectral norm bound 8. Squaring gives
$$
                  d^2|X||Y|\le64(n-|X|)(n-|Y|).
$$
By the bipartite matching theorem, a maximum crossing matching of size $r$ gives a vertex cover of size $r$. Remove this cover and let $X,Y$ be the surviving sites on the two shores. If $x=m-r$ and the cover uses $u$ sites in the first shore, the sizes are $m-u,x+u$. Their product is $mx+u(r-u)$ and the complementary product is $(n-m)(n-x)+u(r-u)$. Since $d^2>64$, it follows that $d^2mx\le64(n-m)(n-x)$. At $n=2m$, this gives $x\le\lfloor64n/(d^2+64)\rfloor=62$ and $r\ge1563$. The case $r=m$ already suffices.

Keep exactly $r=1563$ matched pairs. Each gives a backward arc from tournament position $j+1$ to position $i$ for a first-shore graph site $i$ and its matched second-shore site $j$. All pairs have disjoint tournament sites. Regard that directed arc as a two-site block. Among the other blocks at most 56 successors fail to accept a transition from its last site, and at most 56 predecessors fail to reach its first site. Indeed a forbidden transition uses another edge incident to the corresponding matched graph vertex.

Start a cycle of 113 blocks. Choose 112 distinct blocks forming a directed path greedily. For the final block there are at most 112 used positions and at most 112 failures of the two required links, fewer than 1,563. In a directed circle of $j$ blocks, any specified unused block can be inserted in at least $j-112$ gaps. Insert the remaining blocks in a fixed order. Distinct histories give distinct circles because one can remove the blocks in reverse insertion order. This produces at least $(r-113)!=1450!$ circles. Expanded into directed cycles on the same 3,126 tournament sites, they can be read from any one of their 3,126 sites to give distinct directed spanning words on this subset.

Finally insert the remaining tournament sites one at a time. A site can be prepended, appended, or inserted between successive sites of any directed path: if it cannot go at either end, the comparisons with the path change in the required direction somewhere. A deterministic insertion rule preserves the old vertex subsequence, so the different words extend injectively. This proves the bound. The proof counts neither a hypothetical graph nor its compatible boards by replacing them with the ordinary height.
