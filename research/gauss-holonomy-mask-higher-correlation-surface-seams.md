# Face masks can be independent at every proper order and still have one hidden joint seam

This extends [Heraclitus’s two-mask formula](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md). Use independent uniform additive labels in Z/q on the oriented edges of a common graph; reversed traversal negates the label. Use the regular palette Z/q with translation as the edge action. A mask A has q^c(A) legal colorings if all its cycle sums vanish, and zero otherwise (choose a root color per component, then propagate on a spanning forest). Divide by q^c(A), counting isolates consistently, to obtain its zero-or-one pass I_A.

## The whole joint law

For a set J of masks stack integral fundamental-cycle rows from the selected masks, on the common edge columns. Write s_1,...,s_r for its nonzero Smith factors. Then
\[
\mathbb E\prod_{i\in J} I_{A_i}
= q^{-r}\prod_{a=1}^r\gcd(q,s_a).
\]
Indeed this is the probability of the stacked homogeneous system over Z/q, and its integral changes of basis remain invertible. All atoms of the named pass word follow by inclusion–exclusion. In a prime field the right hand side is simply p^{-rank}. Consequently for a bank over F_p the selected passes are mutually independent iff the sum of their cycle subspaces is direct: necessity follows by comparing the full pass probability to the product of individual probabilities, and sufficiency applies to all subfamilies. In particular pairwise forest overlap need not suffice for a whole bank.

## Closed surfaces give exact high-order witnesses

Take a finite simplicial triangulation of a connected closed surface, m faces, with one mask per facial triangle; vertices may be completed to a tournament, with all non-mesh arcs ignored. Every pair of masks meets in a forest. Every *proper* set of masks has jointly independent passes with probability 1/q apiece. To see this, choose an omitted root face and a spanning tree of the connected dual. For each nonroot face choose its edge to its parent as a pivot. The submatrix of the nonroot face rows on these m−1 edges is triangular with diagonal ±1 after ordering by depth. Those m−1 face sums are thus independent uniforms even conditional on every nonpivot label.

Orient the faces coherently across the dual tree, and replace the root row by the sum of all rows. This row is zero at all the pivots, and elsewhere has coefficients 0 or ±2, since each edge has two incident faces. If the surface is orientable it is the zero row. If it is nonorientable at least one coefficient is ±2 (otherwise the chosen orientations would be globally coherent). Conditional on all nonroot sums being zero, the independent nonpivot labels remain uniform. Hence the full-pass probabilities are respectively
\[
q^{-(m-1)},\qquad \gcd(2,q)\,q^{-m}.
\]
The first case has a genuine m-way interaction at every q>1; the second has one exactly at even q. The centered product moment is in both cases the displayed full-pass probability minus q^{-m}; every proper moment already has the independent value. For a nonorientable surface and even q, exactly one bit is forced in the last face once all other faces pass. Modulo odd q, even the complete pass word is independent. The orientable sphere and its projective-plane counterpart therefore have different joint dependence, although every proper subset sees the same law. For a concrete same-size comparison, any triangulated projective plane with an even number m of triangles can be matched by a sphere with m triangles: start with the tetrahedron and stellar-subdivide faces, increasing the count by two each time.

On the tetrahedron, the four binary mask reads are uniform on the eight even words (whether read as parity or as pass). At size four this gives precisely three independent face bits and one forced bit, not merely four looking correlated in pairs. Larger examples come from bipyramids or repeated subdivision. In a labeled random tournament, take each edge label as the flip relative to a fixed reference orientation. A fixed cyclic traversal of a triangle gives a signed product differing from this face parity only by the known reference sign. The result observes **all** designated triangles, not just those that happen to be directed 3-cycles in the random tournament.

For the sphere, the same regular-palette pass law holds for an arbitrary finite group G, replacing q by |G|. Conditional on nonpivot labels, solve the facial product equations for dual-tree pivots from leaves toward the root, so all nonroot facial products (with fixed starting corners) are independent uniforms. After all nonroot face relations are imposed, the root boundary is contractible in the sphere minus the root face, which is a disk; its product is then necessarily the identity. This argument gives the pass law, not a formula for simultaneous arbitrary class functions on the facial products.

## Archive dictionary and scope

- [Named versus parity tetrahedron](https://github.com/eliottcassidy2000/math/blob/ba7b397c79e685b3197a665847a8e230b7ca9c37/research/tetrahedron-named-versus-parity-fault-budgets.md): this extracts the distribution of the four face reads alone; their even-word relation is not their edge-recovery kernel.
- [Spherical/tournament cycle-memory recursion](https://github.com/eliottcassidy2000/math/blob/ba7b397c79e685b3197a665847a8e230b7ca9c37/research/littlewood-tournament-fractal-cycle-memory-hypergraph-lineage.md): a finer triangulation hides the same global oriented relation at a higher moment. Here faces are selected observations, not the entire complex of transitive subtournaments.
- [Golden geodesic palette transport](https://github.com/eliottcassidy2000/math/blob/ba7b397c79e685b3197a665847a8e230b7ca9c37/research/golden-geodesic-recursive-palette-monodromy.md): the previous three-color transport is deterministic; this theorem concerns random labels. The useful common distinction is between local cycle tests and a global seam.

These are exact wheel-model identities, not an assertion about prime adjacency or a proof of Gilbreath. In this model, increasing the order of a finite marginal test without also tracking cycle relations cannot certify independent switch counts.

## Nonabelian extension: the first joint discrepancy counts surface representations

For any finite group G the leaf-to-root argument applies unchanged to **every** closed surface and every proper subfamily, since each pivot occurs only once in its face product and does not occur in any face already solved below it (use the order in the dual tree). Conditional on all nonpivot edge labels, the face-product map is bijective on the pivot variables for any prescribed nonroot products. Thus the proper pass moments are again those of independent Bernoulli(1/|G|).

Write V,E for the numbers of vertices and edges. The number of fully flat edge labelings is
\[
|G|^{V-1}\,|\operatorname{Hom}(\pi_1(S),G)|.
\]
Fix a primal spanning tree and its root; every assignment of its V−1 edge values has a unique based vertex gauge sending its tree edges to identity. With tree edges set to identity, the non-tree edges are exactly generators in the cellular presentation of the fundamental group, with facial products as relations. Accordingly the ratio of actual all-pass probability to its independent prediction is
\[
|G|^{\chi(S)-1}\,|\operatorname{Hom}(\pi_1(S),G)|.
\]
In particular, for the sphere, projective plane, torus and Klein bottle the respective ratios are |G|, #{g:g²=1}, k(G), and k_real(G). The torus counts commuting pairs by summing centralizer sizes; the Klein bottle counts pairs a,b satisfying aba⁻¹=b⁻¹, so each conjugacy class equal to its inverse contributes |G| pairs, and the others give none. The ratio plus the lower independent moments determines the *full* binary pass law. The torus and Klein bottle have the same Euler characteristic yet can differ at exactly the top joint moment: for the nonabelian group C7⋊C3 (faithful action), there are five classes, of which only identity is real. Indeed the six nonidentity kernel elements form two classes of size three, exchanged by inverse (the acting subgroup of order three does not contain −1); each nonidentity quotient coset is one conjugacy class of size seven and the two are exchanged by inverse. Thus the torus has a factor five and the Klein bottle is genuinely independent. This goes beyond the order-two K4 example of [Neményi](https://github.com/eliottcassidy2000/math/blob/85a9269cab653472b8f1400252b71a2adf6ba549/research/nemenyi-gilbreath-three-mask-holonomy-smith-obstruction.md): changing the cell attachments can make the decisive highest-order read detect inversion of conjugacy classes rather than elementwise order two.
