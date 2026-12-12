# Diamond intervals are edit posets; opposite rays give square tableaux

The [exact diamond metric](https://github.com/eliottcassidy2000/math/blob/14c8f713367479b83da4b11b3fb35ef2253891e1/05-knowledge/results/nemenyi_isogeny_flag_diamond_exact_distance_rational_diameters_20261212.md) says how many elementary changes are required between two marked routes. Here we keep the coordinates, in the spirit of the [fixed-path tiling cube](https://github.com/eliottcassidy2000/math/blob/11c1e532aa08a2af2b402c5028c65aff14a66364/07-reflections/the-tiling-hypercube.md): they give an exact description of all shortest edit orders. The compatibility operation is intersection and union of completed edit sets, not a claim that every edit can be performed independently.

## The event poset

Take two walks X,Y of length m in a tree, with fixed common initial and final vertices. The graph of walks has one-time backtrack replacements as its moves. A shortest route of edits has length half the sum of the pointwise tree distances. At time t, list the parity-correct vertices along the tree geodesic from X_t to Y_t as v_t(0),…,v_t(r_t), where r_t=d(X_t,Y_t)/2. An edit event (t,j), 1≤j≤r_t, means the j-th advance along this list has occurred. A vertex in the metric interval must use one of these labels at every t: equality in the sum of the tree triangle inequalities forces every single pointwise triangle inequality to be equality. Conversely, every valid walk using these labels lies in the interval. No assumption on branch degree is necessary.

There is an explicit poset of the events:

1. The events at each time form their natural chain.
2. For each pair of consecutive times, use every forbidden pair of far components of two adjacent tree edges. The far components are the two components away from their shared middle vertex. Membership on both sides is forbidden since their distance is at least two. These tests suffice: any two nonadjacent vertices at consecutive times admit such a separator on their unique joining path.
3. On a single coordinate geodesic, membership in a component of an edge is constant, an initial interval, or a terminal interval (the side of an edge is geodesically convex). A forbidden pair involving a constant does not constrain the choices: if the constant is true, the other side is empty on that coordinate list because X and Y are both valid. Two terminal membership intervals cannot both be nonempty, since Y would violate the constraint; two initial ones cannot both be nonempty, by X. In the remaining case the terminal membership says one event e has occurred while the initial membership says another event f has not occurred. Forbidding the pair is precisely the prerequisite f<e.

The directed prerequisites cannot cycle: a shortest edit sequence exists by the pointwise distance theorem, and performs each listed event exactly once (each of its moves reduces the distance by one and must move toward Y in the changed coordinate). Its ordering respects all prerequisites and so witnesses acyclicity. Take their transitive closure as the poset P.

A set of events occurs at an interval vertex exactly when it is an order ideal of P. Indeed the coordinate-chain conditions make it an initial part of each coordinate list, and the adjacent-time prerequisites are exactly the tests for the chosen labels to form a walk. Its metric to another ideal is the size of their symmetric difference, by the pointwise metric restricted to the individual coordinate geodesics. Thus the interval is isometric to the ideal lattice, with meet and join intersection and union, and its shortest edit sequences from X to Y are exactly the linear extensions of P. Adjacent incomparable events can be interchanged; all linear extensions are connected by such swaps, because the first element of any desired order can be bubbled to the front past only incomparable elements, and the argument repeats. This describes coherence of **edit sequences for one fixed pair of marked routes**, distinct from coherence of the original kernel filtrations themselves. If the original routes are rational, this stays inside their fixed subtree.

## Diametral intervals

Take two length-2n closed routes going along different rays straight out and back. Their distance is n². Each pointwise geodesic lies in the common length-2n segment obtained by joining the ray endpoints through the root. Give this segment signed coordinates with the root at zero. Every length-2n returning walk on the line takes n positive and n negative steps, never leaving the segment, and automatically satisfies the coordinate interval bounds by |height|≤min(t,2n−t). Therefore the interval has exactly binom(2n,n) vertices.

A move exchanges adjacent +− and −+. Encode the word as a lattice path across an n×n square; turning a corner adds one cell. The two opposite paths bound the full square, so the poset is the product of two n-element chains. By the [Frame–Robinson–Thrall hook-length formula](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/hook-graphs-of-the-symmetric-group/B1533D44F5B1DBF6B6903C79AFFDCFEE), the number of shortest edit sequences is exactly
\[
(n^2)!\prod_{i=0}^{n-1}\frac{i!}{(n+i)!}.
\]
At n=3,4,5 the counts are 42, 24,024 and 701,149,020 respectively. At n=4 this is 24,024 minimal 16-move ways between the same two factorizations, not 24,024 distinct final maps or distinct target curves. The width of the edit poset is exactly n: each antidiagonal is an antichain and the n rows form a partition into chains.

## Replay

On the degree-three and degree-four trees at n=1,2,3, enumerate the returning walks. For each of 31,029 endpoint pairs, retain exactly the walks whose coordinates lie on the individual tree geodesics and encode their completed event sets (297,750 interval-vertex appearances). For each event intersect every observed completed set containing it to extract its prerequisite set. Exhaustive subset replay reproduced the interval precisely from these prerequisites. A separate dynamic program on nonincreasing row lengths validated the hook-length count through n=8.
