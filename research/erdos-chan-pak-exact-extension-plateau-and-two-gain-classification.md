# Chan–Pak: exact plateaus are trivial, and +2 gains stop at 5

**Scope:** a classification of exact low-gain induced enlargement, not a proof of the Chan–Pak conjecture. This uses the same boundary-path registers as the [curried extension grammar THM-5266](https://github.com/eliottcassidy2000/math/blob/9fef90553e5c648af46adb87480d226adc2f9b4b/01-canon/theorems/THM-5266-the-extension-grammar-curried-one-vertex-extension-count-is-a-quadratic-form-the-additive-sub-grammar-never-outputs-7-or-21-extension-graph-and-toothpick-tree-to-order-9-first-creators-are-85-percent-with-degree-blind-genealogy.md). It answers an exact-count question left after [rigidification modulo a fixed modulus](https://github.com/eliottcassidy2000/math/blob/47f695b020584a0a2701d2c7187be029555fb0b4/research/weil-chan-pak-canonical-rigidification-marked-residue-profile.md).

**Theorem.** If T is an induced subtournament of S and their Hamiltonian-path counts agree, the only new strong components are singletons inserted in the ordinal order; the nontrivial strong components of T remain unchanged. In particular, the automorphism action on old vertices is unchanged and no new vertex is moved. If one new vertex increases the count by exactly two, the old and new counts are either (1,3) or (3,5). No single-vertex +2 increment is available once the count is at least five.

## The positive growth register

Write X for the out-neighbors of the new vertex v among the old vertices and Y for its in-neighbors. For distinct x,y write M(x,y) for the number of ordered, disjoint nonempty paths covering the old tournament, the first ending at x and the second starting at y. An inversion is an old arc x→y with x in X and y in Y. Then the exact increment is
```
H(T+v)−H(T) = sum over inversions x→y of [M(x,y)+M(y,x)].
```
For an old Hamilton path, insertion positions consist of its allowed end positions and its Y-to-X transitions. The number of such positions is one plus the number of X-to-Y transitions; the latter, summed over old paths, gives M(x,y) for each inversion. Extra new paths whose deletion does not leave an old Hamilton path have consecutive segment y,v,x with y→x missing, so they give M(y,x) for those same inversions.

Moreover
```
M(x,y)+M(y,x) >= 2 H(T−{x,y}).
```
Indeed this sum counts exactly the Hamilton paths of the two orientations of the old x,y edge that use that edge, one orientation at a time. Fix a Hamilton path z_1,...,z_r in the complement (the empty path counts as one). Insert x,y as an adjacent block in either order at any valid gap without changing the z-order. Let a_j=[x→z_j], b_j=[y→z_j], and set a_0=b_0=0 and a_(r+1)=b_(r+1)=1. The combined number of insertions of both orders is
```
sum_j [(1−a_j)b_(j+1) + (1−b_j)a_(j+1)] >= 2.
```
Subtract the nonnegative opposite-transition sum Σ_j[a_j(1−b_(j+1))+b_j(1−a_(j+1))]; the difference telescopes to 2. Delete the marked block to recover the original complement order, so different complement paths furnish disjoint witnesses.

In particular the increment vanishes iff there are no inversions, i.e. all of Y dominates all of X. Then T+v is exactly Y ⇒ {v} ⇒ X, and v is a singleton strong component. Along any sequence of single-vertex enlargements, increments are nonnegative. If the total increment vanishes, every step inserts a singleton between old components and no old strong component splits. Every tournament automorphism preserves the linear order of strong components, so none of these inserted singleton components changes the automorphism action.

## Classify the smallest positive gain

If the increment is two, there is exactly one inversion x→y, and T−{x,y} has one Hamilton path. It is therefore transitive (a nontransitive tournament contains a cyclic triple, and stable path merging with the complement injects all three triple orders). Write A=Y, B=X, with y in A and x in B. All cross arcs go A→B except x→y, and A−y and B−x are transitive. Use their transitive orders a_1,...,a_l and b_1,...,b_r.

In M(x,y), the A−y vertices after y in the second path form a subsequence whose first entry is beaten by y, or form the empty subsequence. Independently the B−x vertices before x in the first path form a subsequence whose last entry beats x, or are empty. Their respective complementary subsequences go to the other path, and the cross orientation makes both concatenations valid. Thus
```
M(x,y)=U V,
U=1+sum_{y→a_j} 2^(l−j),
V=1+sum_{b_j→x} 2^(j−1).
```
For M(y,x), the path ending at y cannot enter B−x and the path starting at x cannot enter A−y. Its value is the product of the end-y count of A and the start-x count of B, hence 0 or 1: after the prescribed endpoint is removed both remainders are transitive.

If U=V=1, then y is the last of transitive A and x the first of transitive B. The inversion only swaps adjacent y,x in the total transitive order, so H(T)=1. If UV=2, one factor is one and the other has exactly its weight-one summand. Say U=2: y beats just the last vertex of A−y and x beats all of B−x. Thus A and B are themselves transitive. Their only exceptional cross arc is a reversal of length two in the total order, creating precisely one strong cyclic triple with singleton padding; H(T)=3. The case V=2 is dual. No other way to get increment two exists; both types are realized.

Thus a count-preserving extension cannot rigidify a symmetric core, and a uniform increment-by-two tower cannot generate the prime lane. A construction for the missing exact counts must use a more global balancing operation, such as a replacement or different rungs that hit separate intervals, not just cheap positive appends. This does not exclude large gains or non-induced changes.
