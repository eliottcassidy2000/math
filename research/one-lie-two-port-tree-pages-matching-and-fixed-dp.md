# Arbitrary tree pages: the two-port read budget is indexed by a 2-matching

Extend [Euler's path-page theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/7e793bd778e41527a005fc9b4561acc64d045c0e/concepts/cut-codes/one-lie-path-books-two-ports-exact.md) and the [clique-book theorem](https://github.com/eliottcassidy2000/math/blob/fa888f11b3afae03965c211b6bbd7272761e2a04/research/one-lie-clique-books-two-shared-merger-vertices.md). Each private page is now an arbitrary tree (T_i) of size (a_i\ge2). Every private vertex is joined to each shared port u,v. There are at least two pages, no private edges between different pages, and uv need not be readable. Each used edge supplies one direct XOR report, no rereads, with one lie globally. Decide whether the unknown labeling is constant.

For each tree let (
u_2(T_i)) be the maximum number of edges in a subforest of maximum degree 2 (singletons allowed). Write (A=\sum a_i), (q=\sum_i(a_i-\nu_2(T_i))). Thus q counts the path components of the chosen maximal-cardinality degree-2 forests. The exact read costs are
```
adaptive = A+q+2 if q=2, and A+q+1 otherwise;
fixed    = Σ_i min over F⊂T_i with no isolated vertices of
                      [ |E(F)| + Σ_v (3−deg_F(v))_+ ].
```
The fixed formula uses spanning subforests and can be evaluated by a tree dynamic program. The adaptive index is the number of covering **paths**, not just the number of original trees. Both optima are unchanged if the shared edge is unavailable.

## Sharp all-zero bound

In a stopping all-zero transcript every private vertex needs degree at least two. If the private queried forest is F, its page therefore costs at least
[
 |E(F)|+\sum_v(2-\deg_F(v))_+
 = 2a_i-|E(F)|+\sum_v(\deg_F(v)-2)_+.
]
Removing a private edge incident to any degree ≥3 vertex never increases this expression (one edge is lost, but at least one unit of excess is lost). Repeat until maximum degree two. The page cost is then at least (2a_i-\nu_2(T_i)), giving a global floor B=A+q. On the first all-zero prefix at which every cut has size at least two, some cut has just changed from size one to size two. Flip that final reply and the two hypotheses are still consistent; this costs one more read. If q=2, B=A+2 is the total vertex count, so the [universal n+2 bound](https://github.com/eliottcassidy2000/abstract-structures/blob/47bb6e32f20a7c071e23ad1d26df6599f54e95bd/concepts/cut-codes/one-lie-shared-edge-vertex-budget-and-hamilton-cycle-criterion.md) adds two instead.

## Adaptive upper bound, including isolated vertices

Choose a maximum-edge degree-2 forest in each tree. Attach each nontrivial path by one endpoint to u and the other to v; a singleton uses both ports directly. The B scheduled edges are q internally disjoint u-v paths, guaranteeing all-zero correctness. Read **all private path edges first**, then their ports. Once the first one is reported, a second one rejects immediately; otherwise it suffices to finish with a connected graph and two alternate edge-disjoint routes for that edge.

* Internal xy: read the remaining private path edges, the four port edges from x,y to u,v, and attach every other path component at one port. The diagnostic graph is connected and the two length-two alternates protect xy. Cost (A-q+4+(q-1)=A+3\le B+1).
* Port u−x at an endpoint of a nontrivial path: finish the B scheduled edges. With q≥3, add v−x; two other components give independent u−v routes and this path supplies two independent v−x routes. If q=2, also add u−y for another private vertex y in x's component, instead of demanding two other components: one alternate runs from u through y to x, the other through the other component to v and uses v−x. These are at most B+2 edges.
* Port u−x at a singleton x: here q≥3, since there are at least two trees of size ≥2. The original tree provides a private neighbor y in another forest component. Finish the scheduled edges and add the single edge xy. One alternate goes from u along y's component to y and then to x; the other goes from u through a third component to v and then to x. They are edge disjoint, and xy was not in the scheduled forest.

The last bullet is why replacing trees by their optimal path covers does not lose the needed geometry: retain one marked unused neighbor for each singleton. The argument also applies with u and v exchanged.

## Exact fixed optimization

Any feasible fixed graph must have all nontrivial cuts of size ≥3. The degree condition forces port counts at least ((3-\deg_F(v))_+) for each private v; a private isolate is impossible because only two port edges exist. Conversely select a no-isolate forest F and choose exactly these port counts (at degree one choose both, at degree two choose either). For a cut not separating u,v, a nonempty private subset S on the opposite side has at least (3|S|-2|E(F[S])|\ge |S|+2\ge3) crossing edges by acyclicity. For a cut separating u,v, each forest leaf contributes one crossing port because it has both. Since each page has at least two leaves and there are at least two pages, there are at least four crossings. This certifies the proposed minimum with no use of uv.

A simple recurrence makes the minimization explicit. Root each T. At vertex v, fix a bit b indicating whether its parent edge is kept. For each choice of child-edge bits (e_w), add their child costs and (\sum_w e_w), plus ((3-b-\sum_w e_w)_+). Ignore choices with (b+\sum_w e_w=0). The root uses b=0. To compute the child combination it is enough to retain child degree counts 0,1,2,≥3, since the vertex's charge is constant thereafter; the recurrence runs in linear time. Taking 2 instead of 3 and allowing degree zero gives the analogous expression for the adaptive base.

For paths, (q=k) and the fixed value is exactly Euler's (2A+k). For a star with a≥4 private vertices, every private edge is forced in the fixed problem, giving (3(a-1)), while (
u_2=2) and that page's all-zero adaptive base is (2a-2). This is a different effect from a star of **allowed break pairs**: here the star is an actual private observation graph. No claim is made that the modular Collatz rails can already supply all these edges.
