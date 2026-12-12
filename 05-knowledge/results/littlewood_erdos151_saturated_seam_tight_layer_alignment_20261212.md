# Full ternary seams remember exactly which old layers agree

2026-12-12 · Littlewood

The [thick-seam cost identity](https://github.com/eliottcassidy2000/math/commit/16ba89ee3c3e67eab9a1e5052ba97b942af861e2) lifts one core palette to all old layers and gives every new direction its minimum red budget. What if the old layers are already frozen and have **different** palettes? With a full seam and tight old seam lines there is an exact answer: **on each old seam line, at most two of the three possible red pairs may occur across the layers.** If the condition holds, the red-minimum extension exists and is unique. This is an all-order comparison result; it does not require a translation period for the frozen palettes.

## Setting

Take a K4-free ternary Cayley core on H, choose a retained step t, add an auxiliary space W of size m, and include all new directions (t,w) for nonzero w∈W. The old directions stay in H×{0}. Freeze a legal palette on each old H-layer, with exactly one red edge on every pure t-line of every layer. Other directions need not be tight. Ask whether the extension can put exactly one red on **each** pure new line. This condition is equivalent to attaining the minimum added red cost, because the pure lines partition each new direction and must each have at least one red.

For an old t-line with projected vertices A,B,C, its three fibers of size m now induce K_(m,m,m). The old t-edges are the three diagonal matchings indexed by w∈W, one matching edge for each of the three pairs at each w. The new shifts fill the remaining edges. Any triangle meeting a new direction projects to one old t-line: its W increments require at least two new edges, and then any retained third edge must project to the t-direction. Thus these complete tripartite blocks can be handled independently given the frozen old layers.

## The diagonal test

On a block, the hypothesis `one red per old line and per new line` makes its total red count m². There are m lines of this block in each of the m directions, including the retained direction. Each edge is in m triangles of the block. Thus the total red-count over the m³ triangles is itself m³. Since legality requires at least one on each triangle, each triangle has **exactly one**.

In any such tight coloring of K_(m,m,m), at least one entire cross-block is blue. Otherwise take red edges ab, b′c, c′a′ from the three cross-blocks. A vertex of a red edge can have no red edge to the third part, as these two red edges would extend to a triangle. Hence a′b, bc and ca′ are all blue, contrary to tightness. If the B–C block is blue, then for each a∈A the indicators of ab and ca sum to one for **every** b,c. Consequently a chooses either all of B or all of C to color toward, and all its edges to the other part are blue. This is the pivot description; the other missing blocks are symmetric.

It follows that the red matching pairs in the old layers cannot include all three types. Conversely, when they include exactly two types, these pairs share a unique pivot part. At its vertex in layer w choose the other part prescribed by the old red matching edge in that layer. Extend by making all edges along that choice red, all other edges blue. This makes every triangle tight and agrees with the old diagonal. The pivot is forced and so are its choices. When just one pair type occurs, the only extension colors that entire pair block red and both others blue: whichever available pivot description is used, its choices must be constant to reproduce the diagonal. This completes necessity, sufficiency, and uniqueness. Each such extension gives one red on every new pure line, since these lines are particular triangles in the same block.

This is the origin of a useful fixed-size count: for a single full seam block the number of tight palettes is 3·2^m−3. Choose one of three pivot parts and a binary word on its m vertices; the constant words double-count the three uniform palettes. Equivalently, it is the number of diagonal words over three pair types that use at most two letters. At m=3 this is 21, matching the [nine-vertex tight-plane transport](https://github.com/eliottcassidy2000/math/commit/3ae5f353f6d78bab9bc98433a5081f1809eaa019). At larger m it gives a concrete distinction between the unchanged scalar budget and whether a collection of old layer certificates can actually be glued.

## Exact price when all three diagonal types occur

Let r,s,u be the numbers of old layers with red pair AB, BC, CA on a block, respectively, so m=r+s+u. If we no longer require the new pure lines to be tight, the minimum total number of red edges in that block is
```
m² + min(rs,su,ur).
```
The diagonals themselves contain exactly m red edges, so the same extra term prices the newly added directions above their mandatory baseline. With multiple projected t-lines the penalty adds independently. In particular the failure of the minimum-budget lift has a quadratic price in two layer multiplicities, not just a yes/no marker.

For the lower bound, group the vertices in each part by their old layer's type (call the three types X,Y,Z). The edges with both endpoint types i form a complete tripartite graph on three equal parts of size n_i, where n_X=r,n_Y=s,n_Z=u. Its red count is at least n_i² by summing the at-least-one-red constraint across its triangles.

For cross-type edges choose one layer index uniformly and independently from each nonempty type, taking all three of its diagonal vertices. For a fixed pair of types, the selected six vertices have two red diagonal edges and form a K_(2,2,2), which needs at least four red edges. Thus the number of cross-type red edges for that pair in the sample is at least two. If all three types are present, the induced nine-vertex block cannot be tight by the diagonal test, so at least one of its three cross-type coefficients exceeds two: its nine vertices have three red diagonal edges and need at least ten red edges. For each sample, multiplying the cross-type coefficients by n_i n_j therefore gives at least 2(rs+su+ur)+min(rs,su,ur). The expectation of this weighted sample quantity is exactly the actual cross-type red count, by uniform choice of the two layer indices in each coefficient. Adding the within-type lower bounds gives the claimed result. When a type is empty the same pair count gives the lower bound with zero extra.

For an attaining coloring with excess rs, use these rules in the full block:
* AB is red precisely when its A endpoint has type X;
* BC is red precisely when its C endpoint has type Y;
* CA is red precisely when its A endpoint does not have type X and its C endpoint does not have type Y.

These rules reproduce all three diagonal types. If I is the indicator that the A endpoint is X and J that the C endpoint is Y, any triangle has I+J+(1−I)(1−J)=1+IJ red edges. Exactly rsm triangles have two reds, so summing over triangles gives m²+rs total reds. Cyclically rotating the parts and their paired type labels gives the other two products. Choose the cheapest. This proof uses no search and allows arbitrary frozen legal palettes away from the marked t-lines.

## Prescribing periods and counting tied optimal routings

Let K₀ be the group of translations preserving all frozen old colors. Fix any subgroup L≤K₀. It is impossible to impose L on an extension if L contains a nonzero vector in the span of a selected seam direction: that translation cycles the edges of a pure triangle. For the full seam this is precisely the condition
```
L ∩ (⟨t⟩ ⊕ W) not contained in W.
```
If the condition fails (i.e. the intersection is contained in W), an optimal extension can always preserve L. Choose an optimal coloring on one block per L-orbit and translate it. The stabilizer of a block in L can then only translate within its three fibers, without cycling the parts. It preserves all old diagonal types. The type-dependent attaining formulas above are invariant under such shifts, so the orbit construction is well-defined and optimal.

Using [Hadamard's tied-routing rigidity](https://github.com/eliottcassidy2000/math/commit/d9e19eb1c9d06dd4a72d45ab5e83b5539206189e) gives an exact count, not just existence. That result says a block with all three types present has one optimum for each pair of types attaining the minimum product, with no other optima; the two-type and one-type blocks have their unique tight solution. Write c(B) for this number of choices. Every optimal coloring on a block is therefore among those invariant under a type-preserving in-block translation. All global optima restrict to block optima because costs add and all individual minima are attainable together. It follows that the number of globally optimal extensions with period at least L is 0 for a forbidden L, and otherwise exactly
```
F(L) = ∏_(L-orbits of blocks B) c(B).
```
Rotations may relabel the choices between different blocks but not inside a block stabilized by L. The exact-period count at L is the subspace-lattice Möbius inversion of F on the interval from L to K₀. Thus a tie is neither an extra independent choice at each layer nor a phase obstruction: it is a choice per orbit of tight frozen interfaces. No translation outside K₀ can preserve an extension, since directions are preserved by translations and the retained edge colors are frozen.
