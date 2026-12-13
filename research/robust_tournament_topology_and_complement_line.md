# The robust topology spectrum of a blue or black tournament line

**All-order theorem.** A marked complement line is exactly one step in robust reachability after taking the dual topology, even when its topological behavior needs n−1 physical arc reversals to realize. The cyclic-triangle flux is the signed separation of two endpoint topology thresholds. The construction is independent of line color, while a blue address supplies an explicit reflection identifying the underlying dual board.

## 1. A literal chain from indiscrete to discrete

Let λ_T(x,y), for distinct vertices, be the minimum number of arcs one must delete to make y unreachable from x. It equals the minimum outgoing cut size over sets S containing x and excluding y: deleting all exits suffices, and after any successful deletion the set reachable from x has lost all its former exits.

At integer k≥0 put x≼_k y if x=y or λ_T(x,y)≥k. This is a preorder: for every deletion of fewer than k arcs, concatenate the surviving paths. At k=0 the relation is universal. Let τ_k be the family of upward-closed sets. As k increases it is a nested chain of finite Alexandrov topologies from indiscrete to discrete. At k=1 it remembers the ordered strong components and their suffix unions. In a transitive board, with an order i<j, λ(i,j)=j−i (the direct arc and each distinct one-intermediate path; use a cut taking the suffix from i but omitting j for the upper bound, or take the set {i}∪{j+1,…,n}). Backward connectivity is zero. In particular the ordinary reachability topology of a transitive board is a chain, not discrete; later thresholds give the discrete end.

If d_v is the outdegree, any cut has size
```
c_T(S) = Σ_{v∈S} d_v − binom(|S|,2).
```
Hence the entire tower depends only on the labeled score vector. Conversely, swapping x and y bijects the two families of opposite cuts. In each paired comparison the substitution changes the cut size by d_x−d_y, so
```
λ_T(x,y) − λ_T(y,x) = d_x − d_y.
```
The topology tower recovers λ by threshold lookup and the labeled score vector by this difference identity and Σd=binom(n,2). The same assertion after relabeling is an exact dictionary of unmarked tower types and sorted score sequences. A converse identifies a tower with its dual, not necessarily with itself.

## 2. Exact blue/black complement-line step

Use the [explorer convention and old flux law, THM-785](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md): retain a directed Hamiltonian spine P from a to b and complement every off-spine arc. Write U for this complement and D=Tᵒᵖ. In passing from D to U only the reversed spine arcs turn back, and the score vector changes by +1 at a and −1 at b, with zero change at interior vertices. Thus on **every** cut
```
c_U(S) − c_D(S) = 1[a∈S] − 1[b∈S].
```
It follows that every λ changes by at most one, while λ(a,b) increases by exactly one and λ(b,a) decreases by exactly one. In topology form this is the exact one-step interleaving
```
τ_(k−1)(D) ⊆ τ_k(U) ⊆ τ_(k+1)(D)   (k≥1).
```
Each complement line, blue or black, satisfies this after dualizing. Blue means the spine reflection is an explicit anti-isomorphism of T and hence identifies D with T in marked reflected coordinates. Black does not guarantee such a witness. Neither color says that the two thresholds change in the same direction.

The added reachability a≼b appears at k_+=λ_D(a,b)+1. The removed b≼a disappears at k_−=λ_D(b,a). Their signed separation is
```
k_− − k_+ = d_T(a) − d_T(b) − 1 = C₃(U) − C₃(T).
```
The last equality also follows directly from C₃=binom(n,3)−Σ binom(d_v,2) and C₃(D)=C₃(T). In particular a triangle-neutral complement line exchanges the two endpoint relations at the *same* threshold, giving incomparable marked topologies at that level, not an unchanged topology. Repetition, multiplicity and which physical line was used remain marked data; the tower does not recover them.

This refines the [ordinary reachability star](https://github.com/eliottcassidy2000/abstract-structures/blob/d4c1738bd34ee8b82e1e9d9a414fc521f8504432/marked-tournament-projection/reachability-star-and-cut-geodesics.md), not the same construction: the star retains only level one, where one member of each complement line is strong because it has the backward outer chord.

## 3. How many literal arc reversals does the topological step cost?

From D, the minimum number of single-arc reversals to realize **any** marked tournament with the same complete tower as U is exactly the shortest directed path distance from b to a in D, equivalently a to b in T.

Indeed, the tower requires precisely the one-unit degree gain at a and loss at b. Reversing the arcs of a shortest b-to-a path in D achieves this. Conversely the set of arcs of D reversed by any valid transformation, still viewed in their original orientation, has net outflow +1 at b, net outflow −1 at a, and zero elsewhere. It contains a directed b-to-a path: otherwise the vertices reachable from b in that arc set would have total net outflow +1 but no outgoing arc. Consequently at least the shortest path length many flips are necessary. These constructions preserve the original vertex marks. They are not a claim about relabeling distances.

The gap between topological distance one and physical cost n−1 holds in every order: take the spine arcs forward and all longer chords backward. This is blue (its tiling is fixed by reflection). The order along the spine can increase by at most one per directed arc, so the shortest forward path between the two ends uses n−1 arcs. The distance theorem does not claim that a shortest lift is monotone at every individual topology threshold.

## 4. Where the tower loses information

Sorted cut geometry is an exact score encoding, **not** an exact Hamilton-path encoding. On seven vertices take circulants with step sets {1,2,3} and {1,2,4} mod 7. The latter is Paley(7). Both are regular, hence all off-diagonal λ equal 3: every cut of size s has s(7−s)/2 exits and a singleton realizes 3. Nevertheless the exact Hamilton-path counts are 175 and 189. This is a straight subset-DP census: initialize F({v},v)=1, extend F(S,v) by one unit of state weight to each vertex w outside S with v→w, then sum over endpoints at full S. In particular this tower alone cannot drive a proof of the Chan–Pak Hamilton-path realization conjecture.

The odd/even split is also literal at the maximum of C₃. In the odd regular case n=2m+1 it is a single indiscrete-to-discrete jump after threshold m, by the same s(n−s)/2 count. At even n=2m≥6, write H and L for score m and m−1. Every nontrivial cut with both sides of size ≥2 has at least m exits: for the smaller side of size s use its outgoing (or the complementary incoming) semidegrees to get s(2m−s−1)/2≥m for 2≤s≤m. The two endpoint singleton cuts thus give λ(x,y)=m precisely when x∈H and y∈L, and m−1 otherwise. At level m the preorder has just the comparabilities H→L; below it is indiscrete and above it discrete. This even two-layer formula excludes n=4, where a two-by-two cut can have a single exit.

## Replay and archive ledger

An exact replay checked all 1,098 marked tilings at orders 3–6 (82 blue and 1,016 black), with ordered-pair threshold and triangle-flux assertions. For all 74 marked tilings through order 5 it also exhaustively minimized over the sets of arcs reversed on the dual board and recovered the directed shortest path length. The maximum for these orders is n−1. [Replay](robust_tournament_topology_replay.js).

- [June S675 weighted boundary audit](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/07-reflections/metagraph-blue-black-even-odd-s675.md): a color assignment belongs to the physical line, not just an aggregated node pair. Retain the original marked line before dualizing.
- [October scale-credit chart and three-presentation census](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/scale_credit_and_tournament_compression_20261021a.md): a cancellation-free finite observable and Hamilton path presentations are distinct. Here the two order-seven circulants are an exact collision of the observable.
- [November weak-cut scaffold](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/tournament_weak_cut_symmetry_20261129/README.md): least outgoing cut for each size uses score prefixes. The marked endpoint constraint here replaces the global minimum with two linked forced-endpoint minima. Their difference, unlike a single global score statistic, is invertible.
