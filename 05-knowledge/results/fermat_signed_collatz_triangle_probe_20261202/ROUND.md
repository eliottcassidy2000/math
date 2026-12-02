# Recovering a locally transitive tournament from its raw cut entropies

**PROVED, with a finite-exact lemma on at most eight active vertices.** For each $n\ge6$, among labeled locally transitive tournaments on $n$ sites the complete table of whole-site cut entropies determines every arc up to simultaneous reversal. In particular it determines every labeled cyclic triangle with **zero** conditioned probes. Five sites have a counterexample. The promise on the input class matters. For unrestricted tournaments the [six-site adaptive result](../tournament_entropy_six_probe_panels_20261202/README.md) holds, and [larger full-table collisions](ENTROPY.md) can require many additional probes for the cyclic-triple pattern.

## The observable circle

Put distinct sites on a circle with no antipodal pairs and orient $i\to j$ when $j$ is less than a half-turn counterclockwise from $i$. On an odd modular clock $q$ this is the intrinsic test $0<[j-i]_q\le(q-1)/2$, using the given cyclic order and positive direction. Translation preserves the tournament and negation takes its converse. Unequal points on an even clock can be antipodal; an orientation using this comparison requires excluding those pairs. The [signed return experiment](RETURNS.md) uses six distinct iterates on odd clocks.

Identify antipodal positions geometrically and list the labels in their resulting cyclic order $C$ on a half-circle. Relative to a cutpoint and direction for this order, site $i$ carries a bit $a_i$ indicating which half of the original circle contains it. In increasing order the arc indicator at distinct sites is $[i<j]\mathbin\oplus a_i\mathbin\oplus a_j$. Label a consecutive edge of $C$ as marked when its two bits differ, with this condition reversed on the wraparound edge. The marked set $D$ has odd cardinality. It is independent of the cutpoint, since moving the cut past a site toggles its bit. Conversely the unoriented $C$ and marked edges $D$ reconstruct the tournament up to converse: open the order at any edge, propagate the bits from an arbitrary first bit, and use the arc rule. The other initial bit gives exactly the same orientation. Reversing the order gives the converse.

These are precisely the locally transitive tournaments, meaning that the in- and out-neighborhoods of each site are transitive. The half-circle condition gives necessity. Conversely, at a site $v$ reverse all edges between its in-neighborhood $I$ and its complement. The resulting tournament has source $v$. Both $I$ and the old out-neighborhood $O$ stay transitive. A new cyclic triangle with two sites $x\to y$ in $O$ and a site $z$ in $I$ would require $x\to z\to y$ before reversal. But then $v,x,z$ form a directed triangle of in-neighbors of $y$. The case of two sites in $I$ follows by converse. Thus the switched order is transitive and the removed switch exactly supplies its half-circle bits. Any such signed linear order is realized by choosing distinct positions strictly between zero and a half-turn, then moving sites with bit one to their antipodes.

## An exact cut formula

For a subset $S$ let $T$ be its complement, $c(S)$ the number of edges of $C$ crossing the cut, and $u,v$ the indicators that $D$ contains an edge internal to $S,T$, respectively. If $A$ is the binary tournament adjacency matrix, the raw cut entropy is
$$
 e(S)=\mathrm{rk}_2 A_{S,T}+\mathrm{rk}_2 A_{T,S}
      =c(S)-1+u+v+uv .
$$
This also gives zero for an empty side, since $D$ is nonempty.

For a nontrivial cut, put $k=c(S)/2$. There are $k$ cyclic runs of each color. Write $M=A_{S,T}$, so $A_{T,S}^{\mathsf T}=M+J$ over $\mathbb F_2$. Restrict the bilinear form for $M$ to the even-parity subspaces on both shores. Comparing consecutive $S$-run representative rows modulo constant vectors gives, up to addition of the all-ones vector, the indicators of the intervening $T$-runs. These $k$ disjoint nonempty indicators have exactly their full-sum relation modulo constants. The restricted rank is $k-1$. Its left radical consists exactly of vectors with even sum on each $S$-run; this subspace has the required codimension and differences of rows in a run are constant. The right radical is the corresponding $T$-run subspace.

Choose the order cutpoint between two runs. Two consecutive sites within an $S$-run have complementary rows on $T$ exactly when their connecting edge is marked. Thus the left radical pairs nontrivially with an odd vector on $T$ exactly when $u=1$. The analogous right condition is $v=1$. Eliminate the $k-1$ paired directions of the restricted form and adjoin one odd basis vector on each shore. The remaining matrix has form $\left(\begin{smallmatrix} b&w^{\mathsf T}\\z&0\end{smallmatrix}\right)$, where $z\ne0$ iff $u=1$ and $w\ne0$ iff $v=1$. Adding $J$ toggles just $b$ in these bases. The two remaining ranks sum to 1 if neither vector is nonzero, 2 if exactly one is, and 4 if both are. Adding $2(k-1)$ proves the formula.

## Reconstruction when at least four sites are needed to cover the marked edges

An entropy is odd exactly when **every marked edge crosses**. Consequently the odd cuts give all proper two-colorings of the marked graph. If this list is nonempty, two sites belong to the same marked component iff the XOR of their colors is constant on this list. That constant gives their relative colors. If the list is nonempty, $D$ is proper, since $D=C$ would be an odd cycle and have no two-coloring. Its components are paths and isolated sites. Their vertex sets and bipartitions are now known. The minimum vertex cover size $\tau$ is the sum of $\lfloor |P|/2\rfloor$ over these paths. If the list is empty, $D=C$ is an odd cycle. In this case $n\ge7$ and $\tau=\lceil n/2\rceil\ge4$.

Suppose $\tau\ge4$. The complement of any set $S$ of at most three sites contains a marked edge. The cut formula becomes
$$
 |S|-e(S)/2 = |E(C[S])|-\mathbf1_{E(D[S])\ne\varnothing}.
$$
For a pair this is one precisely for **unmarked** neighbors on $C$. These edges determine the marked degree of each vertex by subtraction from two. For a triple, remove the number of its known unmarked edges from the left side. The remainder is one precisely when the triple contains a two-edge marked path. There is no triangle in the undirected $C$ at these orders.

For a proper $D$, test a candidate pair in one marked component and in opposite color classes. A two-edge marked path containing both must use them as neighbors, since the ends of a two-edge path have the same color. Every marked edge incident to a degree-two vertex occurs in such a path. The sole remaining possibility is a whole two-vertex marked component, whose edge is already determined. If $D=C$ is an odd cycle, any adjacent pair occurs in two of the reported paths, a distance-two pair in one and every other pair in none. This reconstructs $C,D$ in both cases by explicit formulas.

## The eight small marked configurations

When $\tau\le3$, $D$ is proper. The odd cuts identify its active set $B$ of vertices with a marked neighbor. For distinct $i,j$ with $i$ inactive, the correction $u+v+uv$ is independent of its color. Therefore
$$
 e(\{i,j\})-e(\{i\})-e(\{j\})+e(\varnothing)
       =-2\,\mathbf1_{\{i,j\}\in C}.
$$
This recovers every edge incident to the exterior of $B$. Subtract their cut contributions from $e(S)+1$ for each $S\subseteq B$. The result is the cut size of $C[B]$ plus the correction $u+v+uv$ computed from $D$ on $B$. Each site's degree in $C[B]$ is also known by subtraction from two.

Only eight ordered-by-size lists of nontrivial component sizes are possible. For the finite lemma, fix the known bipartition on each component. Enumerate the alternating paths on its specified sites up to path reversal. To form $C[B]$, add a partial matching of the free path endpoints. A resulting cycle is admissible only when it is the whole graph on $B$ and has at least six sites. This list contains every original configuration. The following exact counts are of different labeled pairs $(C[B],D)$ for each fixed partition and bipartitions. In each row their signatures (degrees and all reduced cuts) are distinct.

| Component sizes | 2 | 2,2,2 | 2,3 | 2,3,3 | 2,5 | 3,4 | 4 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Distinct configurations and signatures | 1 | 45 | 5 | 45 | 42 | 28 | 4 | 72 |

The size lists are exhaustive because paths on $b$ sites cost $\lfloor b/2\rfloor$ in the cover and contribute $b-1$ marked edges, with odd total. Permuting labels identifies each possible partition of the same sizes with the displayed template. This proves the finite lemma and completes the reconstruction. The finite calculation is independent of the ambient order. The calibrated orientation of one arc then fixes the remaining converse choice.

**Failure at five.** Mark all five edges of the projective cycle. Every singleton cut has entropy 2 and every two-site cut has entropy 4, whether the two sites are neighbors or not. All labelings of the regular five-tournament consequently share one raw table, although their labeled cyclic triples can differ. This is the small odd-cycle case where the three-site complement can lose its last marked edge.

Run `python3 -B round_check.py` here. The [standard-library replay](round_check.py) checks the 242 configurations, and separately compares the cut formula with literal binary matrix ranks on 21,588 cuts through eight sites. Its callable `decode(table)` returns one of the two converse orientations from the raw entropies indexed by subset bitmask, and is checked for every marked-edge pattern in a fixed circular order at orders six through eight.
