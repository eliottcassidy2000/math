# The sharp all-color forbidden-cell frontier via a properly colored component tree

Finishes the many-color unrestricted upper bound in [the connected complement rank theorem](https://github.com/eliottcassidy2000/math/blob/bae43dc4041fc70e4ca1879c8af94ad746597fb3/research/gilbreath-crown-connected-complement-rank-many-color-zero-frontier.md). For every m≥4 and K≥3, put
```
F(w)=binomial(w+m−1,m−1)−w−1,
u=floor((K−1)/2), v=ceil((K−1)/2).
```
The maximum product of two independently editable all-zero crown banks is exactly F(u)F(v), attained by the single forbidden color with balanced thresholds. This extends [Euler's fixed-color optimum](https://github.com/eliottcassidy2000/math/blob/5b37c55874ffeafab9bba5f46dd588dc46c0e294/research/euler-gilbreath-crown-many-color-zero-compression.md) to arbitrary varying forbidden colors. The only maximal closed shores attaining the optimum are the single-color corner pair, one for each color and orientation (for K=3,m=4 the small exact census in the linked rank theorem covers the borderline). At K=8,m=4 this is 16×30=480 at every number of allowed competing forbidden colors.

## 1. Component graph: proper cycles have impossible integral height

Enlarge each all-zero rectangle to both common-zero-neighborhood closures. Each unit-transfer connected component is a translated simplex α+Comp(w), with Σα=K−w, by the unique-forbidden-color signature argument. This works in every number of colors: two neighboring inventories cannot change the unique violating color against a fixed opposite inventory. Lower bounds supplied by all of the opposite inventories give the translated simplex.

Build the complete bipartite graph of row and column components. Label its edge by the unique forbidden color on that component product. Two different components on the same shore cannot have identical color signatures: the same signature gives the same connected translated simplex. For a color-i edge joining α and β,
```
α_i+β_i ≥ K+1.
```
A properly edge-colored cycle (different colors at every incident pair) would sum this inequality over all edges. Each interior component contributes distinct coordinates, hence no more than K−w≤K. As a cycle has equally many edges and vertices this would require |cycle|·(K+1)≤|cycle|·K, impossible.

## 2. A properly colored spanning tree on the component graph

We use [Anders Yeo, A Note on Alternating Cycles in Edge-Coloured Graphs (1997)](https://www.sciencedirect.com/science/article/pii/S0095895697917287): a graph without a properly colored cycle has a vertex whose incident edges into each component of the vertex-deleted graph all share a color. In a complete bipartite graph with both side sizes≥2 the vertex-deleted graph is connected, so some vertex is monochromatic. If a side has size1, one can select a leaf, which is monochromatic. Recursively remove a monochromatic vertex, preserving complete bipartiteness and distinct signatures (every removed entry is identical on the opposite shore). Stop at the last vertex. Thus all edges are colored by the assigned color c(v) of their earlier endpoint in the removal order. There cannot be multiple final vertices on an exhausted shore since they would have identical signatures.

Here is an explicit spanning tree in this order. Each nonfinal vertex v points to the first later opposite-shore vertex w whose assigned color differs from c(v); the final vertex is eligible regardless of color. Such w must exist: if the final vertex is on v's shore and every later opposite vertex has color c(v), then v and the final vertex have identical signatures, contradiction. If it is on the opposite shore it is itself eligible. Every edge points later, so all paths reach the final vertex and the N−1 edges form a tree.

The incoming edge colors at a vertex w are distinct. If earlier same-shore v,v' with c(v)=c(v') both pointed to w, no opposite vertex of a different color lies between v and v' (otherwise it would be v's first eligible target). The signatures of v and v' agree on all opposite vertices: before v they see the earlier colors, between v and v' they see c(v) by first eligibility, after v' they see c(v)=c(v'). Contradiction. The outgoing edge at w differs from all its incoming edges by eligibility. Thus this is a properly colored spanning tree.

Sum α_i+β_i≥K+1 over its N−1 edges. At each vertex only distinct coordinates occur, so each contribution is ≤K−w. Consequently the total free widths of all components satisfy
```
Σ w ≤ K−N+1.
```
This is the sharp *height budget* missing from the disconnected proof. No average color count or unmarked determinant replaces the named inequality.

## 3. Both shores disconnected

Let there be r≥2 row and s≥2 column components, with total free widths W_A,W_B. Put T(w)=binomial(w+m−1,m−1). By discrete convexity and T(0)=1, the ordinary numbers of inventories on the two shores are at most T(W_A)+r−1 and T(W_B)+s−1. This follows by successively concentrating the nonnegative widths on one component. In particular the same upper bounds hold for hidden rank.

Set a=W_A+r−2, b=W_B+s−2. The spanning-tree budget yields a+b≤K−3. Since T increases by at least one per unit, the two ordinary bounds are no more than T(a)+1 and T(b)+1. For m≥4,
```
F(a+1)−(T(a)+1) = binomial(a+m−1,m−2)−a−3 ≥ 0.
```
Likewise for b. Therefore the hidden product is at most F(a+1)F(b+1) with total residual width a+b+2≤K−1. By the proved log-concavity and monotonicity of F, the balanced fixed-color product F(u)F(v) is an upper bound.

This inequality is strict whenever either a or b is positive, or m≥5. If both are zero but K>3, the residual total 2 is strictly below K−1 and monotonicity again gives strictness. The one remaining borderline K=3,m=4 is covered by the 70-closure census in the linked slope-rank theorem: only the four single-color closures attain 4.

## 4. A connected shore

For completeness, if A is a single translated simplex α+Comp(w), every opposing b belongs to a high-color triangle with threshold K−α_i+1 for some i. Hence the opposite rank is at most Σ F(α_i−1) (zero term for α_i=0). A single positive α coordinate gives precisely the common forbidden color on the entire rectangle; its closure is the pair of opposite high-color corners. If two or more α coordinates are positive, discrete convexity and F(0)=0 give Σ F(α_i−1)≤F(K−w−2). The connected shore rank is at most T(w)<F(w+1); the strict inequality follows from T(w+1)−T(w)=binomial(w+m−1,m−2)≥w+3. Their product is strictly below the fixed-color optimum. A full simplex admits no opponent. This completes all cases.

The result and the previous three-color proof give exact forbidden Boolean capacities for every color count m≥3, every width K≥3. The three-color case uses its squarefree shadow; the higher-color case uses a properly colored tree giving a total width deficit. This is a rigorous pair-of-pants / ternary-tree style global gluing constraint: the same component colors cannot cycle without paying impossible integral height, and a compatible spanning tree charges every component exactly once. It also connects to the earlier tournament flow and the odd/even rectangular capacity laws. Actual consecutive-prime realization remains separate.
