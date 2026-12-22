# Erdős 151: strict Hall from seven-vertex links

**Theorem.** Every finite K4-free graph of maximum degree at most 7 admits a red/blue edge coloring with no monochromatic triangle. More generally, this holds if repeated deletion of vertices whose current open links are bipartite leaves a core of maximum degree at most 7. Consequently these graphs satisfy Erdős #151, at every order.

Let beta(G) be the maximum size of a set containing no ambient maximal clique of size at least two, and H(n) the minimum independence number among n-vertex triangle-free graphs. A triangle-free spanning subgraph F containing at least one edge of every ambient maximal clique has alpha(F) <= beta(G). In a K4-free graph, take the red edges of the stated coloring and add all edges belonging to zero triangles. This is such a selector; thus beta(G) >= H(n). The unrestricted problem remains open. In fact the universal selector strategy cannot hold for all K4-free graphs by Folkman's triangle-Ramsey construction ([original problem and reference](https://mathweb.ucsd.edu/~erdosproblems/erdos/newproblems/K3FreeSubgraphInK4FreeGraph.html)); the numerical inequality is weaker.

## 1. Peel the bipartite links

If G[N(v)] is bipartite, any valid coloring of G-v extends: color the incident edges at v according to a bipartition of the link, independently on each component. A new triangle has its two v-edges different. Thus it suffices to color the residual graph, where every open link is a nonbipartite triangle-free graph on at most seven vertices.

Every shortest odd cycle is induced and has length five or seven. For length seven there are no other link vertices. For length five there are at most two extra vertices. Each extra has at most two nonadjacent neighbors on the five-cycle, and if the extras are adjacent, their cycle attachments are disjoint. Hence every link vertex has degree at most four. If a link vertex r has degree four, it is on the five-cycle and is adjacent to both extras. The extras are nonadjacent; each has at most two neighbors, and the two cycle neighbors of r cannot attach to either extra by triangle-freeness. Thus all four neighbors of r have degree at most two.

Call the number of triangles containing an edge its page count. The link result at *both* endpoints proves:
- every edge has at most four pages;
- in any triangle incident to a four-page edge, both other edges have at most two pages.

## 2. Contract the light dual

Use the exact light elimination of [Heraclitus](https://github.com/eliottcassidy2000/math/commit/db1bab5cd22acd5fdea92c4738e8cdad084a3630). Triangle nonmonochromaticity is a Boolean NAE (not-all-equal) constraint. An edge in one or two triangles is light; one in three or four is heavy. Make the dual graph on triangles connected by the two-page edges. Contract a spanning tree in a component, complementing all literals of one triangle as needed (NAE is invariant under global complement). The contraction identity is

    exists z: NAE(z,A) and NAE(not z,B) iff NAE(A,B).

Here A and B are the remaining literal lists. Indeed, if both lists are constant with the same value, the requirements on z conflict; otherwise they can be met. It works even if the lists share variables. The contracted clause has t+2 literal occurrences for t triangles. Any remaining private light variable occurs once, or an unused dual edge occurs twice; if it occurs with opposite signs the clause is automatically satisfied. If its occurrences have the same sign we can choose that variable to satisfy the clause regardless of all other variables (there is at least one other distinct variable, since each light variable occurs at most twice and t+2>=3). Thus components with a private light edge or a cycle impose no heavy constraints. A tree without private light edges gives a signed NAE clause on heavy occurrences only. If a name occurs in both signs discard the clause; otherwise merge repetitions. Back-substitution recovers all light colors.

## 3. Why compressed clauses have enough distinct names

A singleton dual tree is literally an all-heavy triangle and has three different names. Every nontrivial residual tree has at least four different heavy edges, before or after merging repetitions. Here is the geometric proof.

Every leaf triangle has two heavy edges and a light rim. Its heavy pair is different from that of every other leaf (two incident edges determine their triangle). If there are at most three heavy names, the two or more distinct leaf pairs share a heavy edge. Their union therefore consists of three distinct edges forming a three-edge star, a three-edge path, or a triangle (the latter would have a heavy rim, impossible).

In the star case, the next triangle across any leaf rim cannot contain a heavy edge: that would force the original common center and reproduce the same triangle. Every such neighbor is an all-light triangle of degree three in the tree. Hence there are at least three leaves; since only three leaf pairs are available, there are exactly three leaves and precisely one degree-three interior vertex. It must be adjacent to all three leaves, because each leaf's neighbor has degree three. Its rim triangle together with the common center is K4.

In the path case let the names be ab,bc,cd. The only possible leaf pairs are (ab,bc) and (bc,cd), so the tree is a path. Across rim ac of abc the next triangle must contain a heavy edge (if all-light it has degree three), and must be acd. Across its light rim ad the next triangle must similarly be abd. The edges already give K4. Both possibilities contradict K4-freeness. This proves the distinct-name claim.

## 4. Strict Hall from the exact joint budget

For each nontrivial normalized clause C, put charge 1/|C| on each incident heavy variable. A three-page edge receives at most 3*(1/3)=1, a four-page edge at most 4*(1/4)=1: the latter cannot occur in a singleton three-clause by Section 1. A heavy edge has no more clauses than pages, since the triangle components partition its page occurrences.

For any nonempty family S of clauses, total charge is |S| and each variable in N(S) carries at most one unit. Hence |N(S)|>=|S|. In fact equality is impossible.

If equality holds, each variable in N(S) consumes its full charge. A three-page variable must occur in three distinct three-clauses of S, each an actual all-heavy triangle; a four-page variable must occur in four distinct four-clauses of S. No tight clause mixes the two types. There is no spare occurrence or merged duplicate.

* Three-page tight family: Choose an endpoint v of one of its edges. The link vertices w corresponding to tight edges vw are closed under all link adjacencies: each of the three pages of vw is a literal triangle in the tight family, so the corresponding other v-edge is tight. This gives a cubic connected component of G[N(v)]. Such a component cannot exist in our residual link. A cubic triangle-free component has at least six vertices and even order, so on at most seven it has six vertices. If it is bipartite, it leaves at most one vertex for a nonbipartite component. If nonbipartite, its induced five-cycle leaves one extra vertex with at most two neighbors, contradicting cubicity.
* Four-page tight family: all heavy names of each tight clause have four pages, with no repeated occurrence. A tight four-clause therefore comes from exactly t=2 triangles (t+2=4), each with two heavy edges. This contradicts Section 1: a four-page edge can never share a triangle with another heavy edge.

Thus |N(S)| > |S| for every nonempty clause family.

## 5. The extra representative is a constructive proof for every sign pattern

Strict Hall suffices for any signed NAE system, even without geometric information. Match each clause C injectively to one variable r(C). Construct a directed dependency graph on the variables, with arcs from r(C) to every other variable of C. From each matched representative there is a path to an unmatched variable. Otherwise its reachable set R consists entirely of matched representatives; their represented clauses have all their neighbors in R, contradicting strict Hall.

Choose one outgoing arc from each representative decreasing distance to the unmatched set. The resulting dependencies are a forest, directed to unmatched roots. Assign the roots arbitrary bits and work back along the forest. Assign each representative so its literal differs from the literal of its selected successor in its clause. These two opposite values satisfy the entire clause regardless of other bits. Back-substitute light colors and restore peeled vertices. This proves the theorem by explicit construction; no cycle-sign or determinants need to be guessed.

In particular a minimal K4-free graph with no two-edge-coloring of this kind must have a vertex of degree at least eight and every link nonbipartite. The argument is independent of n. If H(n)<=8, every K4-free graph also satisfies #151: when Delta>=H(n), a maximum open neighborhood itself is safe, since each clique in it extends by its center; otherwise Delta<=7.

## Archive dictionary: three separate techniques

- [September fence pinwheels and sector identity](https://github.com/eliottcassidy2000/math/commit/57eb9dd9cce128474211d5306ab8fde2d00c1a2f): a boundary count only becomes decisive when one keeps the arrangement of its local incidences. Here the leaf-rim geometry and the forbidden cubic link component exclude equality in a scalar capacity inequality.
- [July tournament flip-rank and the balanced-cut breakdown](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0): a bit-count lower bound misses the shape of the realizing subcube. The corresponding repair here is to choose one named representative per clause and require a reachable free bit. Strict expansion generates a forest of dependencies rather than merely paying the number of bits.
- [July lonely-runner primitive overlap kernels](https://github.com/eliottcassidy2000/math/commit/367a7644bc1ac3011f9877646a19e1575595d098): the primitive relation, rather than a multiple of it, indexes the actual resonance. Here the normalized signed clause, not the raw repeated boundary, measures distinct bit supply; equality forces the raw and normalized counts to coincide. This is a methodological analogy, not an inference between the two theorems.

The next rung is degree eight. A five-page edge still has only light neighbors in its pages by the same induced-five-cycle argument, but a four-page edge can interact with heavy edges. The charge should therefore depend on placement and repetition in the actual light-dual component, rather than only compressed arity. This is a concrete test of whether higher-degree geometry still forces an escaping dependency forest.