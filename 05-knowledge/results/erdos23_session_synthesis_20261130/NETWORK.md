# Maximum cuts, distance, and the square of a cycle length

Let a maximum cut of a connected triangle-free graph with at least one edge have crossing graph \(B\) and uncut edge set \(M\). Write \(m=|E|,\ N=|V|,\ \beta=|M|\). The spanning graph \(B\) is connected. Otherwise flipping all signs in one crossing component with a neighbor outside would gain at least one edge and lose none. Consequently every \(uv\in M\) has finite, even distance \(d_B(u,v)\ge4\), the lower bound coming from triangle-freeness. The same argument applies to positive edge weights. Zero-weight vertices in product-weight statements can first be removed.

## Distances obtainable from cuts

**PROVED.** If some maximum cut admits a nonnegative sum of cut semimetrics \(d\) with \(d(x,y)\le1\) on \(B\) and \(d(x,y)\ge3\) on \(M\), the Erdős bound holds. With separation four the proof is elementary at every density.

For every vertex subset \(S\), changing the signs on \(S\) gives
\[
 |M\cap\delta(S)|\le |E(B)\cap\delta(S)|.
\]
Multiply by the coefficient of this cut in \(d\) and sum. For separation \(a\) the result is \(a\beta\le m-\beta\). At \(a=3\) this suffices up to \(m/N^2=0.16\). Beyond this the large-order upper-density theorem applies by uniform blow-up, since \(2m/N^2>0.3197\). At \(a=4\) it gives \(\beta\le m/5\), and the independent-neighborhood estimate in [the cut-code proof](PACKING.md) suffices everywhere. For integer vertex multiplicities a classwise optimum exists by choosing a single best side for each class in succession. The same argument at the template level uses the edge weights \(w_xw_y\). For real product weights with the stated metric condition at an optimum, sum the weighted cut inequalities directly. The neighborhood estimate is weighted Cauchy–Schwarz, and the dense-case result at strictly greater density transfers by rational approximation and continuity of the minimum of finitely many class-cut costs. [Balogh, Clemen and Lidický](https://arxiv.org/abs/2103.14179)

In particular, suppose a rescaling of a finite \(\ell_1\) metric on the vertices lies between \(d_B\) and \(D d_B\). Each real coordinate difference is a nonnegative sum of threshold cut metrics. Divide by \(D\) and take \(a=4/D\). Thus distortion at most \(4/3\) suffices. This criterion inspects the *crossing graph of an optimum*, so a poor choice of spanning bipartite subgraph cannot be used to reject a graph.

There are examples beyond isometric embeddings. For a block \(K_{2,k}\), \(k=3,4\), put its two poles on opposite sides and a uniform \(\lfloor k/2\rfloor\)-subset of the rim on the first side. Independently randomize which pole is on the first side. Twice the mean cut metric gives pole distance 2, rim-pair distance \(4/3\), and pole-rim distance 1. Add one singleton cut of weight \(1/3\) per rim vertex. Distances now equal 2 on each same-part pair and \(4/3\) on each cross-part pair. The distortion \(4/3\) is sharp on either block. On a \(K_{2,3}\) restriction assign coefficient \(+1\) to each rim vertex and \(-1\) to each pole. For an elementary cut the sum of \(b_i b_j d(i,j)\) over unordered pairs equals \(t(1-t)\le0\), where \(t\) is the integer coefficient sum on one side. Therefore within-part distances sum to at most the sum across the six opposite-part pairs. Noncontraction forces their former sum to be at least 8, hence \(6D\ge8\). Distortions do not accumulate when blocks are glued at single vertices. Extend each block's cut coordinates constantly into every attached component with the value at its attachment. Distances add along the block tree. A crossing graph made of these blocks and isometric cut-metric blocks therefore passes the test.

**Failure boundary.** The Hoffman–Singleton graph has \(m=175\) and \(\beta=50\) by the eigenvalue and the displayed cut in [the packing proof](PACKING.md). Every optimal crossing graph has 125 edges, so its cut inequalities force \(a\le125/50=5/2\). No optimal cut can attain the proposed separation three on that graph. This is a limitation of the metric certificate even when the original conjecture has slack.

## A squared-distance inequality for weighted cacti

Ferudun proposes bounding the stronger quantity
\[
 \Gamma=\sum_{uv\in M}\big(d_B(u,v)+1\big)^2\le N^2.
\]
Since \(25\beta\le\Gamma\), an upper bound for one maximum cut per graph would suffice. [Ferudun, §7](https://arxiv.org/html/2606.28041v1#S7)

**PROVED.** In a full blow-up of any connected triangle-free cactus, an optimal classwise cut satisfies \(\Gamma\le N^2\). A cactus is a graph whose blocks are cycles or individual edges. The proof gives, for arbitrary positive class masses \(w_v\) of sum \(W\), the sharper estimate
\[
 \sum_{C\,\mathrm{odd}} |C|^2\min_{uv\in E(C)} w_u w_v\le W^2 .
\]
Bipartite blocks are fully cut. In each odd cycle block choose a minimum-product edge as its sole defect. Orient block colorings compatibly at the articulation vertices. The result is optimal because every odd block incurs its own minimum cost. Another block cannot shorten the detour between the ends of the defect edge. Its crossing distance equals \(|C|-1\). For integral multiplicities this also holds for every pair of clones of its endpoints, by projecting a walk to the template and by lifting the shortest path.

Root the block tree at a block of largest vertex mass \(S\). Each other block owns the vertices other than its parent articulation, of total mass \(s_i\le S\). These sets partition the mass outside the root. Write \(a=\min_{uv\in E(C)}\sqrt{w_uw_v}\) for an odd block of length \(g\). At the root, summing \(w_u+w_v\ge2a\) over cycle edges gives \(ga\le S\). Elsewhere, deleting the attachment leaves an even path with a perfect matching, so \((g-1)a\le s_i\). Since \(g\ge5\),
\[
 \Gamma\le S^2+\frac{25}{16}\sum_i s_i^2
 \le (S+\sum_i s_i)^2 .
\]
The last step uses \(s_i\le S\). With positive masses and more than one block the last inequality is strict. For one odd cycle it is an equality exactly at equal weights, including cycles of length seven and higher. Thus some graphs saturate this proposed intermediate inequality while having slack in the original problem. For disconnected graphs add the estimates over components. Distances and defect costs can change upon deleting edges of a blow-up, so only the original Erdős bound passes automatically to its subgraphs.

**Every optimum in a cactus blow-up.** On a positive weighted cactus, a maximum cut restricts to an optimum on each block. Indeed any better block coloring extends with each incident branch left as drawn or complemented. Consequently every classwise maximum cut has exactly the defect prices just proved. In a full integer blow-up even a fine optimum that splits twin classes obeys the same bound. Independently round each class to one of its two signs with its observed proportion. Each original class-pair cost is preserved in expectation, so every rounded coloring of positive probability is still optimal. Given a pair of defect endpoints and their common sign, any rounded crossing path between their classes lifts to the fine coloring by choosing an available clone of each intermediate sign. Weighting this comparison by the probability of choosing the common sign at the two endpoints, then summing over pairs and signs, shows that the fine detour sum is at most the expected classwise sum. This argument applies to any increasing price of crossing distance. With unit weights a maximum cut whose crossing graph is a tree already forces a cactus: the unique tree paths of two distinct defect edges cannot share a tree edge, since flipping one side of that edge would gain two edges at cost one.

For two-terminal systems of internally disjoint paths, the same squared-distance inequality survives multiple different detour lengths and positive weights. The proof prices both choices of the common terminal signs. [Weighted theta theorem](THETA.md)

## Distance in partial cubes and rectangular grids

Suppose the crossing graph is isometric in a Hamming cube. Summing its binary coordinate cut inequalities gives \(\sum_M d_B\le |E(B)|\). If its diameter is \(D\ge4\), monotonicity of \((x+1)^2/x\) on \([1,D]\) gives
\[
    \Gamma\le |E(B)|(D+1)^2/D .
\]
This proves \(\Gamma\le N^2\) whenever the displayed bound is at most \(N^2\). In particular this holds for *every* rectangular grid \(B=\mathop{\square}_{i=1}^r P_{l_i}\) with \(l_i\ge2\), with arbitrary defect edges compatible with the optimality of the cut. Grids use coordinate threshold cuts. Write \(N=\prod l_i\) and \(D=\sum(l_i-1)\). There are no defect edges for \(D\le3\). For paths the right side is \((D+1)^2=N^2\). For two factors, \(|E(B)|=2N-D-2\) and \(N\ge2D\). The difference \(N^2D/(D+1)^2-2N+D+2\) increases on this interval for \(D\ge4\); at \(2D\), multiplying by \((D+1)^2\) gives \(D^3-4D^2+D+2>0\). For \(r\ge3\), convexity of reciprocals gives \(|E(B)|/N=r-\sum 1/l_i\le rD/(D+r)\). For fixed sum the product is smallest with all but one side of length two, so \(N\ge2^{r-1}(D-r+2)\). It suffices that \(2^{r-1}(1-(r-1)^2/(D+1)^2)\ge r\). For \(r=3\) this holds at \(D=4\) and increases with \(D\). For \(r\ge4\) put \(D=r\); the sufficient inequality is \(2^{r+1}\ge(r+1)^2\), true at four and preserved by induction.

## Exhaustive finite check

**FINITE-EXACT.** For each order below, nauty's connected triangle-free graph6 census supplies one graph per isomorphism class. For each graph, the verifier scores every cut with one vertex fixed and measures shortest paths in every maximum cut. In all eight rows the number of violations of \(\Gamma\le N^2\) is zero. Counts in the cuts columns identify a cut with its complement only. Bipartite graphs have \(\Gamma=0\).

| Order | Graphs | Bipartite | Maximum cuts | Equality graphs | Equality cuts | Largest Γ |
|---:|---:|---:|---:|---:|---:|---:|
|5|6|5|10|1|5|25|
|6|19|17|25|0|0|25|
|7|59|44|97|1|7|49|
|8|267|182|462|0|0|50|
|9|1380|730|2649|1|9|81|
|10|9832|4032|20206|1|15|100|
|11|90842|25598|199191|1|11|121|
|12|1144061|212780|2640775|0|0|130|

Across the 1,246,466 graphs and 2,863,415 maximum cuts, the five equality graphs are \(C_5,C_7,C_9,C_{11},C_5[2]\). Each named graph attains equality by the cactus theorem, exhausting the table. An independent NetworkX graph-atlas enumeration reproduced every column at orders five to seven. The finite check stops at order 12. [Census verifier](gamma_scan.cpp)
