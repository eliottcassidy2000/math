# Hosts that survive literal deletion

All graphs here are simple and undirected until orientations are specified. The finite hosts in the first section exist unconditionally. Whether they contain the identified degree-57 subgraph remains open.

## A concrete 3,307-vertex search host

For degree $d$, put $q=d-1$. Make a root and $d+1$ branches, each with one head and $q$ leaves labeled $1,\ldots,q$. Join the root to every head and each head to its own leaves. Select one anchor branch. Join its leaves to the same-labeled leaves in each of the $d$ other branches. Between distinct nonanchor branches allow precisely the edges between *different* labels. Call the resulting graph $U_d$.

**PROVED.** A degree-$d$ diameter-two Moore graph ($d\ge2$) exists exactly when deleting one entire nonanchor branch from $U_d$ and deleting edges leaves a spanning $d$-regular graph of girth at least five. For $d=57$ the starting host has 3,307 vertices and 4,922,178 edges. The target has 3,250 vertices and 92,625 edges.

Given a Moore graph, root it and take the neighbors as heads. Each leaf has exactly one neighbor in each other leaf branch, since its route to the other head is unique. Label the anchor leaves and transport their labels to all other leaf branches by the matchings. A matching between nonanchor branches cannot use equal labels, which would close a triangle with the corresponding anchor leaf. This embeds the graph after deleting the spare branch. Conversely, on $1+d^2$ vertices a girth-five $d$-regular graph fills the whole vertex set from each root in two steps. The equivalence is a finite search criterion. When choosing one perfect matching per branch pair, the [linked harmonic-cochain checks](../moore_harmonic_cochain_tomography_20261202/README.md) apply directly on those selected edges.

There is also a fixed host in which vertex deletion suffices. In $KG(3250,57)$ two 57-subsets of $[3250]$ are adjacent exactly when disjoint. A Moore graph embeds *induced* by $v\mapsto N(v)$: an adjacent pair of neighborhoods is disjoint, and a nonadjacent pair intersects once. The sets are distinct by the same common-neighbor count. Thus the embedding also preserves directed Hamiltonian-path counts when the induced edges are given the original directions. The inherited binary-code construction further characterizes these neighborhoods as its minimum words. [Minimum-shell theorem](../moore57_branch_rank_and_binary_code_20261201/README.md)

## If the host itself has girth at least five

**PROVED.** Let $G$ be a diameter-two degree-$d$ Moore subgraph of a host $H$ of girth at least five. Every nonedge of $G$ already has a two-edge path in $G$, so no new chord is possible. Every exterior vertex touches at most one vertex of $G$: two contacts would close a triangle or a quadrangle. Thus $G$ is induced and, for an $r$-regular host,
$$
 |H|\ge (d^2+1)(1+r-d).
$$

At $d=57,r=58$, attaining the lower bound of 6,500 is equivalent to finding two degree-57 Moore graphs on the same 3,250 labels with edge-disjoint edge sets. Indeed equality forces the external contacts to form a perfect matching, and the outer layer to be another 57-regular girth-five graph on 3,250 sites. Its labels are supplied by the matching. The sole possible new short cycle is a square from a common edge in the two layers. Conversely two such labeled graphs and the matching give a host attaining the bound. Equality for degree 57 is **OPEN**.

A further rigidity statement concerns possible competing deletions. The common vertices of two Moore subgraphs in such a host contain the common neighbor of each nonadjacent pair they contain, since both subgraphs supply that neighbor and the host has no square. Hence every nonempty intersection is induced, connected and of diameter at most two. A triangle- and square-free graph $X$ of diameter at most two satisfies
$$
 A_X^2+A_X=J+\operatorname{diag}(d_i-1).
$$
Commuting both sides with $A_X$ gives $(d_i-d_j)(1-(A_X)_{ij})=0$. If the complement is connected the degrees coincide. If it is disconnected, the graph is a join and the triangle-free condition forces a complete bipartite graph. The square-free condition then makes it a star. Thus for two distinct degree-57 deletion cores their intersection is empty, a singleton, a star with at most 57 leaves, or one of the three known diameter-two Moore graphs. **Their overlap has at most 58 vertices.** [Hoffman–Singleton classification](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf)

## Three layers always suffice, with a Hamiltonian transfer formula

**CONDITIONAL on existence of $G$.** A degree-57 Moore graph admits a perfect matching. Use the inherited [matching existence and contraction proof](../moore_crossing_kuratowski_primitive_triples_20261202/README.md). Give each matched pair the arbitrary ordered names $u_j,v_j$. For $s\ge3$, make $s$ copies of $G$ indexed cyclically; join $u_j$ of copy $i$ to $v_j$ of copy $i+1$. Every vertex gains exactly one edge. The host is connected. A new short cycle would need exactly two cross-edges since consecutive cross-edges cannot share a vertex and their layer changes must sum to zero. For $s\ge3$ such a square must use two different matched pairs between the same two layers. Their $u$-vertices would be adjacent in the first copy and their $v$-vertices in the next, producing a quadrangle with the original matched edges in $G$. Thus the result has girth five and degree 58. Three layers give **9,750 vertices**, with any of the three induced copies recovered by vertex deletion. This proves that, conditional on a core, the minimum order of a connected 58-regular girth-five host containing it lies between 6,500 and 9,750.

Orient the interior of each copy by the same arbitrary orientation $D$ and orient all cross-edges toward the next copy. Let $M_{ij}$ count spanning directed paths of $D$ from $v_i$ to $u_j$. Let $f_j$ count all spanning directed paths ending at $u_j$, and let $g_i$ count all starting at $v_i$. Then
$$
 \begin{aligned}
 \#\{\text{directed Hamilton cycles using exactly }s\text{ cross-edges}\}
       &=\operatorname{tr}(M^s),\\
 \#\{\text{directed Hamilton paths using exactly }s-1\text{ cross-edges}\}
       &=s\, f^{\mathsf T}M^{s-2}g.
 \end{aligned}
$$
Cycles here are counted up to rotation, paths as vertex sequences. With exactly the indicated number of transitions each layer is visited once. A layer entered across edge $i$ and left across edge $j$ contributes precisely $M_{ij}$. In a cycle, fixing the labeled layer zero fixes the cut, and its incoming and outgoing index sequences must close. In a path, choose its first layer and sum the endpoint-free contributions in the first and last. The endpoint matrix distinguishes orientations with the same total sparse count.

## An abelian Cayley supergraph retaining triangle-freeness

**PROVED.** Every triangle-free graph $G$ with at most 4,096 vertices, including a hypothetical Moore core, embeds induced in a triangle-free abelian Cayley graph with at most $2^{36}$ vertices. Its connection set depends on $G$. Work over $F=\mathbb F_{4096}$. Label vertices by distinct $x\in F$, put $p(x)=(x,x^3,x^5)\in F^3$, and take as generators the sums $p(x)+p(y)$ for the edges $xy$ of $G$.

No sum of two, four or six distinct $p(x)$ vanishes. If $m\in\{2,4,6\}$ such labels summed to zero, their field power sums of degrees $1,3,5$ would vanish, as would those of degrees $2,4$ by squaring and degree zero by even cardinality. The Vandermonde matrix with rows $0,\ldots,m-1$ would kill the nonzero all-ones vector, impossible for distinct field elements. Consequently pair sums identify unordered vertex pairs and the labeled copy is induced. A Cayley triangle would give three distinct generators summing to zero. Cancel repeated labels among their six endpoints. The only possibility is that each endpoint occurs with even degree, which for three distinct edges is a triangle of $G$. One may restrict to a translate of the subgroup generated by the steps when $G$ is connected. For the degree-57 graph, the host has degree 92,625.

This construction transfers all the relabeling-independent adjacencies and keeps triangles absent. An abelian Cayley graph with two distinct binary generators always has squares. The absence of squares, which enforces the overlap bound in the preceding section, is precisely a property lost in this ambient construction. In particular abelian symmetry of a supergraph can coexist with the [exclusion of abelian Cayley perfect-matching quotients](../berggren_sixth_moore_deletions_20261202/CONSTRUCTION.md).

The [finite control](host_check.py) fits Petersen and Hoffman–Singleton into their spare-branch hosts, tests the three-layer girths, exhausts the Petersen geodesically closed subsets, checks a 4,096-site triangle-free Cayley host for Petersen using $\mathbb F_{16}$, and checks both marked transfer formulas directly for all 64 orientations of the six-cycle and their three-layer hosts. Run `python3 -B host_check.py` in this directory.
