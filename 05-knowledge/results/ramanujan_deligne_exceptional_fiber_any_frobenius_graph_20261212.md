# Deligne companions: Frobenius graphs realized as exceptional fibers

**Theorem.** Let G be a finite nonempty connected simple graph and F an automorphism. For every sufficiently large finite field k=F_q (of any characteristic), there is a normal projective k-surface X with one singular point x∈X(k) and a projective resolution Y→X whose reduced exceptional fiber E at x satisfies:

- every geometric component is a projective line; E has only geometric transverse nodes;
- its dual graph, with the action of arithmetic Frobenius, is (G,F), including edges whose branches Frobenius exchanges;
- Y is a blowup of the projective plane at finitely many closed points, so the construction does not manufacture nontrivial geometric monodromy on Y.

The bound on q is simply that the parameter affine line has enough closed points of each degree, one per vertex orbit of that size. This strengthens the parallel [rail-grid realization of arbitrary degree banks](https://github.com/eliottcassidy2000/math/commit/104e669b9200f66e47548d317ed51078b703243a) and the [two-rail example](https://github.com/eliottcassidy2000/each-problem/commit/10b3f093f0437e445134cc56faebed2ed626b384): it prescribes the incidence and branch action, not just the degrees in which points exist.

## Explicit graph-to-surface construction

Assign distinct closed points of A¹_k to the vertex orbits, with the indicated degrees. Index their geometric parameters t by the individual vertices in an F-equivariant way. In P² take the lines
```
L_t : X+tY+t²Z=0.
```
Any three coefficient rows have nonzero Vandermonde determinant, in arbitrary characteristic. Thus there are no triple intersections, and intersections of pairs are distinct. Blow up the pair intersections for all unordered pairs that are not edges of G, as a finite Frobenius-stable reduced set. The remaining intersections yield exactly G, with branch action exactly the prescribed action on endpoints. To make the surface contraction uniform, also blow up finite sets of private closed points on the lines, outside every intersection and stable under Frobenius; there are arbitrarily many such points over each orbit field. Then each strict line C_i is still P¹ over its orbit field but has −C_i²>max(1,deg_G(i)). The local blowups at private points create no new intersections between chosen strict transforms.

For clarity, here is the projective contraction. Choose an ample divisor H over k on Y. Over the algebraic closure write M=(C_i·C_j)=−D+A, with D positive diagonal and A the adjacency matrix, and h_i=H·C_i>0. The rational vector c=(D−A)^{-1}h is positive, since D^{-1}A has row sums <1 and the inverse is its convergent positive geometric series followed by D^{-1}. It is Frobenius-invariant. The rational divisor L=H+Σ c_i C_i therefore defines, after clearing denominators, a line bundle over k. It vanishes numerically precisely on the chosen components and has strictly positive intersection on every other curve, since H is ample and distinct curves have nonnegative intersections. Also L²=L·H>0, so L is nef and big. (The equalities here are for the rational divisor prior to scaling.)

[Keel's criterion, Theorem 0.2 and Corollary 0.3](https://arxiv.org/pdf/alg-geom/9703003#page=2) applies because the exceptional locus of L is the reduced curve E with multidegree zero there. Indeed over the algebraic closure, the bundle is trivial on each normalized component and is glued by finitely many nonzero scalars in the algebraic closure of a finite field, hence becomes trivial on E after a power. Semiampleness descends from a finite extension by base change and surjectivity of evaluation, or one may use Keel directly over k. After Stein factorization we obtain a projective birational contraction to a normal surface, an isomorphism away from E: bigness yields a generically finite map and the Stein factor has the original function field; no other curve can occur in a positive-dimensional fiber. Connectedness of G makes E one fiber as a reduced set. Its image is k-rational since H⁰(E,O_E)=k (the geometric components are proper and connected by edges). The image cannot be regular: locally a proper birational morphism of smooth surfaces is a sequence of point blowups, and the last blowup over that point would leave a geometric (−1)-curve. All the chosen strict transforms have self-intersection at most −2. See [surface factorization](https://stacks.math.columbia.edu/tag/0C5Q).

## Exact counts, availability, and a zeta-function blind spot

Let V_m count the vertices fixed by F^m. Let S_m count the edges fixed with both endpoints fixed, and I_m the edges fixed with their endpoints swapped. Counting on the normalization and then passing to E gives
```
#E(F_(q^m)) = (q^m+1)V_m − S_m + I_m
           = 1+q^m V_m − tr(F^m | H_1(G,Q)).
```
At a split rational node the normalization counts two points, and at a nonsplit rational node it counts none. These are the opposite signs in the first line. The second line is the chain-complex trace identity for a connected graph: the trace on oriented edge chains is S_m−I_m, and the trace on H_0 is 1. Thus
```
Z(E,T) = det(1−TF | H_1(G,Q)) / [(1−T) product_i (1−q^(d_i) T^(d_i))],
```
where d_i run over vertex-orbit sizes with multiplicity. Equivalently the extension degrees with a point are precisely the union of multiples of all vertex-orbit and all unordered-edge-orbit lengths. If a vertex is fixed, a rational point on its normalization gives a point on E. With no fixed vertices, a rational point of E must be a fixed node.

If one retains all edges between different vertex orbits and none inside any orbit, the dual graph is complete multipartite. Cross-orbit nodes have degrees lcm(d_i,d_j), with gcd(d_i,d_j) nodes of that degree for the pair of orbits, so no new degree rays enter. In contrast, retain the interior edge of the two-element orbit in the 2-and-3 grid: its branches are exchanged but its node is rational. The same component degrees {2,3} now give every read degree. This is a one-edge example of why the zero-dimensional strata cannot be discarded.

Even *all point counts* can forget how the branches are glued. Start with fixed vertices r,s and exchanged pairs (a,a′),(b,b′). Keep the four edges from r to the exchanged vertices and the two edges from s to a,a′. In chart A add rs and aa′; in chart B add ab and a′b′. A adds a rational split and a rational nonsplit node, whose signed traces cancel at odd m and sum to two at even m. B instead adds one orbit of length two, with exactly the same signed traces in every degree. The two fibers have the same zeta function but their dual graphs are not isomorphic: r has degree five in A and maximum degree is four in B.

These results realize arbitrary finite divisibility banks in actual geometry and identify when a marked node changes them. They do not construct distinct global companions; a prescribed local read bank and global descent are different tasks. There is a related archive lesson in the [Kummer torsor overlap](https://github.com/eliottcassidy2000/math/blob/344d133a619a2c3da76ae3d2d602170526d67754/05-knowledge/results/absolute_shtuka_kummer_torsor_overlap_20261209.md): forgetting the common frame of local comparisons can lose the gluing datum even when each individual comparison agrees. Here the retained datum is the pair of branches and their permutation at a node, not a shtuka.

[Replay](https://github.com/eliottcassidy2000/math/blob/1b2bbf8514ab7a02a4abb3d106a709f9a42a2b55/05-knowledge/results/replays/exceptional_fiber_graph_frobenius.mjs) checks affine and infinite line points over exact characteristic-two fields and the signed-node count over 960 equivariant graph/degree cases. The replay checks the finite incidence/count formula; projective contraction is proved separately above.
