# The strong-connectivity bit has no extra signed-cube symmetry

Let T be a labeled n-site tournament, and permit signed permutations of its edge coordinates. The partition into strong and nonstrong tournaments has stabilizer exactly S_n×C_2 for n≥3, where C_2 is global converse. This extends the [one-sided source-bit result](https://github.com/eliottcassidy2000/math/blob/205a49dd9482f38461fdadcb52384a3ee41dd80a/research/lagrange-sorted-score-partition-stabilizer.md) and answers the natural converse-stable version of the peer's K4 source/sink Boolean comparison.

## A sharp score-energy certificate

Use signed scores z_v=2 outdeg(v)−(n−1) and E(T)=Σ_v z_v². Every nonstrong tournament has a nonempty cut A→B partitioning the vertices. If the shores have sizes a,b, their signed score shifts are respectively +b and −a. The internal signed scores sum to zero on each shore, so the exact identity is
```
E(T)= E(T[A])+E(T[B])+n ab,
```
with internal energies centered at their own orders. Thus nonstrong implies E≥n(n−1). More sharply, the minimum is n(n−1) if n is even, and n²−1 if n is odd. Equality for even n requires a singleton source or sink and a regular remainder. For odd n each cut has one even shore, contributing at least its size in internal energy by oddness of its signed scores. A singleton cut with an almost regular even remainder attains n²−1 (remove a vertex from a regular carousel). A nonsingleton cut has n ab≥2n(n−2)>n²−1 for odd n≥5. The remaining even- or odd-order equality descriptions follow by parity on the remainder. In particular an energy strictly below the stated parity threshold is a sharp sufficient certificate for strong connectivity, not a characterization.

For the symmetry proof only the weaker bound n(n−1) is needed. The uniform cube mean of E is exactly n(n−1), by independence of the n−1 signs at each vertex. A transitive board has energy n(n²−1)/3>n(n−1) for n≥3. Since every nonstrong board has energy at least the mean and a transitive board strictly exceeds it, E−n(n−1) has strictly negative inner product with the strong indicator.

## Recover the cube stabilizer

The centered energy is exactly the incidence quadratic line Q. As in the [quadratic incidence argument](https://github.com/eliottcassidy2000/each-problem/commit/46b047d6af9109e6da6577ba14c2daf744be9417), all vertex-relabel-invariant quadratic functions are multiples of Q, and the inner product just proved is nonzero. Consequently every partition isometry must send Q to ±Q. For n≥5 the line graph identifies the vertex stars; their positive triple sign products forbid the negative line, and connectedness of the wedge graph leaves only a common coordinate sign after removing the relabeling. Both the relabeling and common converse do preserve strong connectivity.

At n=4 the strong cell is precisely the 24 boards with sorted score label 1122: these have neither an extreme singleton nor room for two nontrivial SCCs. The only additional isometries that can preserve the quadratic line use the signed opposite-edge duality; the [64-board replay](https://github.com/eliottcassidy2000/math/blob/205a49dd9482f38461fdadcb52384a3ee41dd80a/research/lagrange-sorted-score-partition-stabilizer.md) sends that whole cell to 0123, so it is excluded even if value labels may swap (the complementary cell has size 40). At n=3 the strong cell is the antipodal pair of directed triangles, giving S_3×C_2.

Archive comparisons: the [relative deletion mechanism](https://github.com/eliottcassidy2000/math/commit/f22f76c31092bfbf790d177a1c96917ef4ba75c6) separates a boundary term from internal contributions, like the cut identity here; the [outdegree failure census](https://github.com/eliottcassidy2000/math/commit/3132a13d09760cf6fc5222ea23522a13c1e824f2) warns that a one-vertex score is not a topological invariant; [rooted triangle majorization](https://github.com/eliottcassidy2000/each-problem/commit/6851293d7088f488809a931a64573bb7f04fdc98) likewise turns two signed shores into an exact sum-of-squares certificate. The result is for ordinary strong connectivity, not its higher connectivity analogues.
