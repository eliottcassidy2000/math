# Signed Tseitin width is exactly line-graph pathwidth plus one

Extends the signed-local-measure theorem of [the 000176 session](https://github.com/eliottcassidy2000/math/commit/d587d282a88613697deb91c4171394b1ce51890a). Restrict to connected loopless finite graphs with at least one edge and odd total Tseitin charge. Write δ(A) for the edge cut. The peer's Walsh obstruction is first impossible order
\[
 B(G)=\min_{\emptyset=A_0,\ldots,A_t=V}\max_i |\delta(A_i)\cup\delta(A_{i+1})|,
\]
where successive sets differ in one vertex, possibly revisiting vertices.

**Theorem.** B(G)=pw(L(G))+1, and an optimal walk toggles every vertex exactly once. This also holds with parallel edges counted separately. Thus the signed obstruction is a literal interval-layout resource, not merely a reachability calculation on 2^n masks.

## Proof
Use node searching on the line graph L(G) (vertices are physical edges of G, adjacency means sharing an endpoint). From any flip walk of budget k, maintain searchers on δ(A). All unoccupied edge-vertices inside A are clean; possible robber positions are only edges entirely outside A. At a flip v first occupy the union of the old and new cuts, i.e. the old cut plus every incident edge of v not already in it; then release searchers not in the new cut. During the flip every incident edge of v is occupied. Thus every newly interior edge is cleared, and exterior and interior unoccupied edges cannot be adjacent in L(G). The invariant survives either sign of flip. Start with A empty and finish with A=V; no robber survives. The number of searchers never exceeds k. The node search/pathwidth theorem gives pw(L(G))+1≤B(G); see Kinnersley's [vertex separation theorem](https://www.sciencedirect.com/science/article/pii/002001909290234M) and Kirousis–Papadimitriou's node-search equivalence referenced there.

For the reverse direction, in any path decomposition of L(G) the edges incident to each vertex v form a clique and hence share a bag b(v), by the Helly property of intervals. Order v by b(v), breaking ties arbitrarily. At the flip of v every crossing edge not incident to v spans that bag, since its interval contains the selected bags of its earlier and later endpoints. Every incident edge also belongs to that bag. Thus each flip costs at most the maximum bag size. This constructs a monotone optimal walk, proves equality, and removes the need for backtracking. Isolated vertices cost zero and can be appended; the empty-edge case is separately B=0.

The graph-only hypothesis matters: for hyperedges of size>2 the Walsh odd-incidence cut need not separate the two shores.

## Closed families
For K_n every order has peak n−1+floor((n−1)^2/4), because with i earlier and n−1−i later sites the nonincident crossing count is i(n−1−i). K4 gives 5, K5 gives 8. This bound concerns physical arc slots; it is unchanged by orienting K_n as any tournament.

For K_{n,n}, a left-shore flip after i left and j right vertices costs n+n(i+j)−2ij−j. Interchanging shores gives the corresponding right-flip formula. At i+j=n−1 minimizing over i,j gives ceil(n²/2)+floor(n/2) regardless of flip orientation. Alternating shores realizes that peak: left flip at i=j=h costs n+2nh−2h²−h; right flip after i=h+1,j=h has equal quadratic by reversal symmetry (or substitute swapped i,j). Maximizing these two quadratic sequences yields the stated formula. K3,3 is 6 and K4,4 is 10.

All 1094 labeled nonempty simple graphs on 2 through 5 vertices independently checked by subset minimax DP versus BFS at increasing budgets on the full flip cube, including disconnected graphs for the purely combinatorial equality. Exact finite equality, not a claim about PSD/LS widths or a polynomial-hierarchy separation.

## Three archive bridges
* [Quiver mutation star flips](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/04-computation/tournament_quiver_mutation.py): the star is a whole clique in the line graph. The cut-union tariff counts it without double charging previously live edges.
* [Fourth seam two-apex treewidth/pathwidth split](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/seam-fourth-two-apex-treewidth-pathwidth.md): this new formula selects the *line-graph* pathwidth, not either old width on the seam itself.
* [Forward-edge polynomial palindrome](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/04-computation/palindrome_Dk_theorem.py): reverse a vertex order and every closed edge interval reflects, preserving the bottleneck exactly, even on nontransitive orientations.

The natural next comparison is signed vs nonnegative locality on bounded-degree graphs: signed is a linear edge-frontier width; tree-like nonnegative gluing may save space. This establishes an exact layout dictionary, not a proof of Chan–Pak or general PH noncollapse.
