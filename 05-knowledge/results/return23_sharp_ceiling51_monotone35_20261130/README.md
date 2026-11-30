# A sharp floor-23 return theorem: ceiling 51, and the monotone counterexample 35

November 30, 2026. A move adds a vertex, deletes a vertex, or reverses a single arc. H denotes the ordinary Hamiltonian path count. This separates reachability of a **given** tournament from construction of a tournament with a prescribed integer count. The small-board atlas is exact computational evidence with a complete finite reduction. The barrier arguments are all-order.

## 1. The return theorem and the quantifier boundary

Fix the six-vertex 23-path seed with outgoing rows (14,60,56,48,33,1). Every tournament T with H(T)≥23 admits a path of elementary moves to that seed (up to relabelling) on which

    23 ≤ H(current) ≤ max(H(T),51).

The upper-bound algorithm uses only deletion and arc reversal; no insertion is needed. The constant 51 is optimal, **even allowing arbitrarily many insertions for the lower bound**. For every realized height at least 51 there is thus no need to exceed the starting height, although individual steps after a drop may go up.

Without a floor at 23 the reachability question is trivial: delete almost everything and insert a known 23 seed, or flip freely. Even with a floor, existence of a return with an arbitrary overshoot is easy: ordinally add a 23 seed as a new component and then delete the old board. The new assertion is the **sharp bounded overshoot**, and the significant failure of monotonicity in Section 4. Claiming a witness and a bounded-floor return for *every odd integer greater than 23* is equivalent to realizing each such integer by a tournament; this theorem does not construct those witnesses.

## 2. Bounded return via a finite complete system of cores

We use three established facts. Counts multiply under ordinal joins of strong components. Vertex deletion never raises H, for example by the [odd-cycle packing formula](https://arxiv.org/abs/2307.05569). A strong tournament has induced strong tournaments of every order from 3 up to its order ([Moon](https://doi.org/10.4153/CMB-1966-038-7)), and [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) is 5^((n−1)/3) at strong order n. We only need its consequences H≥9 at order five, H≥25 at seven, H≥43 at eight, and H>49 at nine or more. Counts are odd.

If one component has H≥23, choose that component if it has order at most seven; otherwise choose an induced strong seven. Delete only vertices outside the protected board; the floor is maintained. Within the protected board, keep deleting while H≥23. The replay checks every resulting vertex-minimal core: among orders at most seven there are 42 isomorphism classes of such cores, all found in the [23,51] sublevel graph. All reach the **same designated 23 seed** in this graph. The graph is formed by enumerating all Hamilton-framed tournaments at orders six and seven, merging distinct labelled frames of each isomorphism class, and testing every arc flip (including frame arcs) and every deletion. Every earlier order is below the floor. This is a full adjacency certificate, not scalar adjacency of heights: an edge ending at a height does not allow changing to an unrelated core of the same height.

If no component has H≥23, ignore singleton components. With at least three nontrivial components, retain three directed triangles, giving C3▷C3▷C3 at H=27. With two components both of order at least four, retain two strong fours, giving D5▷D5 at H=25, where D5 denotes the strong four of height 5. Otherwise retain a C3 and a strong five: if the second were only a triangle or strong four the original height would be at most 15. Every deletion outside the chosen board stays above the floor.

The replay verifies the following concrete connectors. Component order can be reversed by taking the converse, since all moves and heights commute with converse. The small-core graph then still reaches the designated target.

- For D5▷D5 (D5 rows 6,12,8,1), flip (0,2), flip (0,4), delete 2. The counts are 25→25→49→29, and the last board is in the certified order-seven graph.
- For C3▷S5 with S5 strong on five vertices, reshape S5 by internal reversals to the fixed strong five of framed mask 5. The entire labelled strong-five flip graph is connected (544 boards), and its heights run from 9 to 15. The joined height during this reshaping lies in [27,45]. Flip (0,4), then delete vertex 2, giving 27→51→27 on the resulting order-seven board. Framed masks use lexicographic pairs i<j with j≥i+2 and a set bit meaning the backward direction.
- For C3▷C3▷C3, reverse (0,3), giving a 17-path strong six followed by C3, total 51. Delete vertex 2 of the six to obtain a strong five of height 9 followed by C3, total 27. This is the preceding case via converse.

Each template has an explicitly certified next move and every core is small enough for exact replay. The rank-control analogue is not a bound for the original graph on all heights: it is a compact core certificate glued to a nonenumerative compression theorem.

## 3. Why 51 cannot be lowered

Start at C3▷C3▷C3. Suppose a trajectory stays within [23,49] until return to 23; the oddness of H makes 49 and 50 equivalent as ceilings. While there are at least three nontrivial components, their factor multiset must be (3,3,3) or (3,3,5), because a fourth factor 3 gives 81, and any other factor combination exceeds 49. Before reaching 23 the component count must drop below three.

Deletion or a within-component flip cannot achieve that drop while keeping the floor: the other two components would have product at most 15. If an arc reversal instead merges old components, two joined nontrivial components contain a triangle through each flipped endpoint, so the new component contains the witnessed flipped C3▷C3 of height 17. If one old component remains separate, the total is at least 17·3=51. If all three merge, the new strong component has at least nine vertices and height >49 by Busch. This reasoning permits arbitrary singleton pads between the components.

An insertion cannot split existing components. If it merges two old nontrivial components then the resulting component has at least seven vertices (including the new vertex), height at least 25, and the remaining nontrivial component contributes a factor at least 3. If it merges all three the new component has at least ten vertices and height >49. Thus the first transition out of the three-component region is impossible below 51, proving the claimed optimality.

## 4. The literal monotone version fails already at 35

A nonincreasing vertex insertion can only insert a singleton strong component: any inserted vertex in a nontrivial strong component lies on a directed triangle, contributing a positive new summand. A reversal between old components involving a nontrivial component adds a triangle and destroys no old odd cycle, so strictly increases H. For two singleton components, reversing a cross arc creates a triangle if any component lies between them; otherwise it just exchanges adjacent singleton positions. Thus on a nonincreasing trajectory **nontrivial components cannot be merged or enlarged**, even if arbitrary insertions are allowed. Singleton pads may simply be erased from the trajectory.

Every height-35 tournament has a single nontrivial core of height 35: its only possible nontrivial product is 5·7, and 7 is absent (strong order five or greater already has height ≥9, and the smaller strong orders have heights 3 or 5). Strong order eight or greater has height ≥43, so all its cores occur in the exact order-seven network. The replay finds two isomorphism classes of height 35 and neither belongs to the backward basin of 23 when edges are restricted to **nonincreasing** height (neutral moves are retained). By the component argument this exhausts every possible monotone trajectory, even with arbitrarily many inserted vertices. Hence 35 is not merely a bad representative: it is an actual counterexample to the per-value monotone version. All other odd heights from 25 through 49 have at least one monotone witness in the same atlas.

## 5. What the three sources suggested

- The [Grand RH folding project](https://github.com/long-mathematics/grand-riemann-hypothesis) distinguishes rigorously bounded-support positivity from global support, and at level 23 separates an exact finite-part identity from the missing determinant estimates. Here the analogous danger is treating a finite numerical height graph as global before proving protected-core compression. The compression, not a shared numeral, is what closes this argument; the project's open RH bounds are not used.
- The [Ramanujan–Petersson technical report](https://github.com/AxiomMath/RamanujanPetersson/blob/main/TechnicalReport.pdf) goes from power sums to geometric traces and back to root bounds. The analogous useful change of representation is from a single height to the collection of genuine oriented cores and move witnesses, then back to a uniform numerical ceiling. A mean or an unsigned walk count would miss the fact that both height-35 cores are outside the monotone basin; we explicitly keep the neutral arcs and check the backwards basin.
- The [rank-32 paper](https://github.com/AxiomMath/erh-preprint/blob/main/rank32/rank32_paper.tex) obtains exactness by combining 32 independent points, a class-group/Selmer upper certificate of 33, and parity. Here the explicit routes give the upper bound, the component barrier gives the lower bound, and oddness removes the gap between continuous levels 49 and 50. This comparison uses their method of joining different kinds of certificates, not their analytic hypothesis as an input.

For a general realized floor s there is at least a computable finite universal reset ceiling. Keep an induced strong board of order m with 5^((m−1)/3)≥s if there is a large component; otherwise keep k disjoint triangle components if there are that many, with 3^k≥s. If neither applies all nontrivial components together have order at most (m−1)(k−1) and singleton pads can be deleted. This bounds the protected board by max(m,3k,(m−1)(k−1)). Attaching the s-seed by ordinal join then gives a finite uniform ceiling and a return above the floor. The reusable next question, like the earlier square-sum transfer, is to find *sharp* escape templates rather than just a bound. It still does not construct all requested integer heights.

Run node replay.js for the complete bounded sublevel certificates and the explicit connectors.
