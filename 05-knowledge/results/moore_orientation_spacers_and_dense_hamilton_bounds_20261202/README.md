# Three Hamiltonian readings of the missing Moore graph

Assume \(G\) is a degree-57 diameter-two Moore graph, with \(n=3250\), \(d=57\), \(m=92625\) and nonprincipal eigenvalues \(7,-8\). This is conditional on existence, not a construction. See [the Hoffman–Singleton classification and open case](https://arxiv.org/abs/2606.29183) and the repo's [harmonic matching test](../moore_harmonic_cochain_tomography_20261202/README.md).

## 1. Orient just the Moore edges

For an orientation \(D\) count directed spanning paths, with directions distinguished. The minimum is **zero**: make two nonadjacent vertices sources. If the undirected graph has even one spanning path, **one** is attained by orienting every edge from earlier to later in that path's order. The path makes its order the unique topological order. Neither traceability nor the exact maximum over orientations is assumed or proved here.

For an upper bound, add one dummy vertex with incoming and outgoing arcs to every vertex of \(D\). A directed Hamiltonian path becomes one cycle cover on this augmented graph, with the dummy on the spanning cycle. Apply [Brégman's permanent inequality, via Radhakrishnan's entropy proof](https://doi.org/10.1006/JCTA.1996.2727). If \(g(t)=\log(t!)/t\), the log bound is \(g(n)+\sum_i g(d_i^++1)\). The sequence \(g\) is discretely concave: write \(a=\log(t+1)-g(t)\ge\log2\) by AM–GM and compare the two increments \(g(t+1)-g(t)\) and \(g(t+2)-g(t+1)\); the former is at least the latter because \(2a/(t+1)\ge\log(1+1/(t+1))\). The \(d_i^++1\) sum to \(n(d/2+1)\). Balancing gives
\[
H(D)\le(3250!)^{1/3250}
       \bigl((29!)^{1/29}(30!)^{1/30}\bigr)^{1625},
\]
whose base-ten logarithm is about \(3493.4331\).

If \(h(G)\) counts undirected Hamiltonian paths modulo reversal, the fair random orientation satisfies \(\mathbb EH(D)=h(G)/2^{3248}\). The second moment keeps actual overlaps: for ordered spanning paths \(P,Q\) whose directions agree on every shared edge, sum \(2^{-2(n-1)+|E(P)\cap E(Q)|}\); incompatible pairs contribute zero. Thus a second-moment argument must see the common directions, not just the lengths. The range cannot be inferred from the Moore eigenvalues or the upper bound alone.

## 2. Reverse exactly the Moore edges in a transitive tournament

Fix **any** vertex order. Orient nonedges forward and edges backward. Write \(T\) for the resulting tournament. Its ordinary count is odd, and satisfies
\[
                     H(T)>10^{3227}.
\]
The upper bound below has base-ten logarithm about \(8692.4528\). This concerns all vertex orders, not just a selected encoding.

### A universal packing floor

If \(T[S]\) is transitive, then \(G[S]\) is the inversion graph of the base order and the transitive order of \(T[S]\). Orient inversions in base order. An incoming and outgoing edge at one vertex would give a chain of two inversions and hence close a triangle of \(G\); this is forbidden. Thus \(G[S]\) is bipartite. Every independent set in \(G\) has size at most \(400\): for its centered indicator \(x\), use \(x^\top Ax\ge-8\|x\|^2\) and the fact that its uncentered edge quadratic form is zero. This gives \(57|S|/n\le 8(1-|S|/n)\) for an independent \(S\). A transitive \(T[S]\) therefore has at most 800 vertices. Greedy directed-triangle removal gives at least \(\lceil(3250-800)/3\rceil=817\) disjoint triangles.

The [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569) says \(H(T)=\sum_{\mathcal P}2^{|\mathcal P|}\) over vertex-disjoint directed odd-cycle packs of lengths at least 3. Hence this one packing already makes \(H(T)\ge3^{817}\). There are far more packs than the subsets of one packing.

### Count the many choices before extending a pack

Consider an induced subset of size \(s\), with order positions inherited. If \(e_i\) counts Moore edges crossing the cut after position \(i\), then its tournament triangle count is exactly
\[
 \sum_i e_i-|E(G[S])|-\sum_{v\in S}\binom{d_S(v)}2
               +2\sum_{v\in S} d_S^-(v)d_S^+(v).
\]
Here \(d_S^-(v),d_S^+(v)\) are its Moore neighbors earlier/later in the base order. Count a contribution when an outer backward edge spans a third vertex. A two-edge wedge with the middle vertex as its hub adds one if both edges are inner, and subtracts one if one edge is outer. These are all possibilities because the Moore graph has no triangles. The two negative terms together cost at most \(sd^2/2\).

On the full set, centered cut indicators and the eigenvalue \(7\) give \(e_i\ge50i(n-i)/n\). The full tournament thus has at least \(C_0=82,741,200\) directed triangles. A vertex is in at most \(\Delta=d(n-2)+m=277,761\) directed triangles: each has a Moore edge incident to it or a Moore edge on the other two vertices. After deleting \(3j\) vertices this gives \(C_0-3j\Delta\).

For a deeper bound, work on each cut of the remaining \(s\) vertices. On the original centered space \(A+\tfrac12I\) has norm \(7.5\). The two cut sides of sizes \(i,s-i\) are disjoint in the original graph. Therefore the cut has at least
\[
 \frac{57.5}{n}i(s-i)-7.5\sqrt{i(s-i)(1-i/n)(1-(s-i)/n)}
\]
edges. Bound the square root by \((1-s/(2n))(s/2-(s-2i)^2/(4s))\), using AM–GM on the two centered factors, then \(\sqrt{1-u}\le1-u/2\). Summing and subtracting \(sd^2/2\) gives
\[
 Q(s)=\frac{460s(s^2-1)-15(2n-s)(s-1)(5s+2)-24nd^2s}{48n}.
\]

Take \(r=657\). At each step \(0\le j<r\) there are at least \(c_j=\max(\lfloor Q(n-3j)\rfloor,C_0-3j\Delta)\) triangle choices. Every selected \(r\)-pack can be extended to exactly 817 triangles. Fix such an extension for every ordered \(r\)-pack and allow any subset of the 817 minus \(r\) added triangles. An output pack has at most \((817)_r\) ordered \(r\)-prefixes, regardless of the choices of extension. Counting with weights \(2^{|\mathcal P|}\) gives
\[
 H(T)\ge \frac{2^r3^{817-r}\prod_{j<r}c_j}{(817)_r}
         >10^{3227}.
\]
The comparison is exact with integers in the audit. This is substantially stronger than counting a single set of disjoint triangles. For an alternative constructive control, a maximal matching in \(G\) leaves at most 400 uncovered vertices. Select 1083 matching edges, give each a distinct third vertex and order each triple to be cyclic in \(T\). Either one or two Moore edges can be made cyclic by a suitable order. This produces a labelled full triangle packing, but is weaker as a count than the universal estimate.

### A dense upper bound exploiting the transitive reference

If the transitive row (including the arc to the dummy) would have size \(j\), the actual row lies in \([\max(1,j-57),\min(n,j+57)]\). These sizes sum to \(n(n+1)/2\). For even \(n=3250\), put \(c_j=1625\) for \(j\le1625\), otherwise 1626, and clamp \(c_j\) to the allowed interval. This vector maximizes the concave sum \(\sum_j g(s_j)\) over the integer constraints. Its sum is correct by reflection, and any possible transfer from a larger entry to one smaller by at least two is blocked at an interval endpoint, so the clamped vector is a maximum by discrete concavity (equivalently separated increments with a common threshold). The same dummy permanent bound has logarithm \(g(n)+\sum_jg(\operatorname{clamp}(c_j))\), or about \(8692.4528\) in base ten. No claim that either bound is attained is made.

## 3. Hosts larger than the Moore graph

**Low-degree host.** A connected proper supergraph containing \(G\) must have maximum degree at least 58: some Moore vertex has at least one extra incident edge. A false twin of a Moore vertex gives a 3251-vertex diameter-two host with maximum degree 58 by adjoining a vertex with the same neighbors but not joining the two twins. For an induced false-twin blow-up at maximum degree 58, one can clone at most two original sites. Indeed any two nonadjacent sites have a common Moore neighbor, whose degree would rise by two. Thus the cloned sites form a clique, of size at most two. Cloning both ends of an edge attains 3252, where each clone pair of adjacent sites is connected completely across the pairs. This is sharp in that blow-up class, not among all diameter-two hosts.

**Hamiltonian host that measures path covers.** Leave the sparse orientation \(D\) unchanged on its old vertices and add \(k\) independent spacers, with arcs both ways between each spacer and every old vertex. Mark the requirement that the two path ends are old vertices. The number of Hamiltonian paths in this directed host under that endpoint rule is exactly
\[
 k!(k+1)!\,p_{k+1}(D),
\]
where \(p_j(D)\) counts unordered covers of all old vertices by \(j\) disjoint directed paths, including singletons. Remove the spacers to recover the path pieces, then count the orders of pieces and spacers. The number of spacers needed in the worst orientation is exactly \(\alpha(G)-1\le399\): [Gallai–Milgram](https://acta.bibl.u-szeged.hu/29471/) gives a path cover with at most \(\alpha(G)\) pieces; orienting out of a maximum independent set supplies \(\alpha(G)\) sources and forces at least that many pieces. Refining the cover by cutting edges lets a fixed pool of 399 spacers work in every orientation. Delete the spacers to get the sparse orientation back. This is a bidirectional directed host, not a tournament.

**Keep both readings in one polynomial.** For the order-based \(T\), attach \(x\) to each Moore arc and \(y\) to each non-Moore arc. The Hamiltonian path polynomial is \(\sum_P x^{\#\mathrm{Moore}(P)}y^{\#\mathrm{non\!-\!Moore}(P)}\). Its \(x^{3249}\) coefficient is the sparse Hamiltonian count for this very orientation; its value at \((1,1)\) is the large odd tournament count. A backward-only sparse orientation is acyclic, so the top coefficient is **one** precisely when consecutive old labels form an undirected Moore Hamiltonian path, and otherwise **zero**. This isolates exactly the information a raw tournament count discards. Retaining the marked coefficient is essential; the unweighted tournament count cannot be substituted for it.

## 4. Finite controls

The audit enumerates all sparse orientations of \(C_5\) (totals \(0,1,5\) with multiplicities \(20,10,2\)) and Petersen (totals **every integer 0 through 7**, with multiplicities \(26480,2880,1200,800,480,48,640,240\)). Petersen has 120 undirected Hamiltonian paths modulo reversal. In the dense interpretation, the \(C_5\) counts are \(5,11,13,15\). For Petersen, all 30,240 different labelled reversal boards give 4,291 distinct counts spanning **1,233 to 13,901**; each extremum appears twice among those boards. The fixed edge-and-vertex decoder therefore does not identify one tournament Hamiltonian count even for the known 10-vertex Moore graph.

Run **node audit.js**. The degree-57 graph is not part of the executable check; the exact integer test verifies the numerical evaluation of the conditional inequalities.
