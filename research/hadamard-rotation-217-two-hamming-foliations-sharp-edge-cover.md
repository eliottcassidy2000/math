# Two Hamming foliations cannot save a cube slice (rotation 217)

Source [217 hypercube slicing](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000217-hypercube-slicing-lower-bound/README.md), pure geometry only.

Let two marked centers c,d of the n-dimensional binary cube define Hamming layers; a hyperplane in either family has normal with all coefficient magnitudes equal to 1, with signs determined by the center. It cuts edges precisely between two consecutive Hamming levels (if its threshold lies strictly between them). Then any cover of every edge using only these two parallel families needs at least n hyperplanes, exactly the trivial one-family n construction. More strongly, there exist n actual distinct witness edges, one at every layer of each family. This rules out a saving from combining two *opposite* all-coordinate clocks, at every dimension.

Proof. Translate the first center to 0; let Hamming distance of the centers be k. For any edge, the two lower level indices i,j lie in {0,...,n-1}. If its varying coordinate is among the k differing positions, then there are a ones in the other k-1 different positions and b ones in the remaining n-k positions, so
    i=a+b, j=k-1-a+b.
Otherwise a counts ones in the k differing positions and b in the n-k-1 remaining positions, giving
    i=a+b, j=k-a+b.
A given pair (i,j) can thus be physically realized exactly when one of these simple rectangle formulas admits the appropriate integer a,b.

We exhibit a perfect matching of the two sets of n indices, inductively. If k=0 the indices agree for every edge. If k=n they are reversed. If k>n/2 replace the second center by its complement; this reverses its layer indices j→n−1−j and replaces k by n-k, so it suffices to handle k<=n/2. Select the k edges from the first rectangle with b=0 and a=0,...,k-1. Their pairs (i,j)=(a,k-1-a) cover the same first k slots on both axes.

Fix k of the n-k common coordinates to1, which is possible since k<=n/2. The residual cube has n-k coordinates, the centers still differ in exactly k, and every residual edge's two indices are both shifted by k relative to its residual indices. Apply induction there to get n-k actual edges covering the remaining indices k..n-1 on both axes. These are distinct from the first group. The induction is finite and effectively uses the subtract-and-complement Euclidean algorithm on the address lengths. Each permitted hyperplane slices at most one of the constructed witness edges in its own family, so at least n are necessary. This is a physical witness proof, rather than an average counting estimate.

Finite check: built the bipartite admissibility graph by the two rectangle formulas for all n=2..24, all k=0..n; independent augmenting path computation gave matching size n in every case (322 boards). No claim is made for three Hamming foliations, unequal coefficient magnitudes, or arbitrary hyperplanes.

Archive roots: [exact square gauge and torus parity tariff](https://github.com/eliottcassidy2000/math/commit/f7da44ec063591e07fd4daa136bf3f04d25c23cb), [balanced consecutive CRT width](https://github.com/eliottcassidy2000/math/commit/369a49becc67aeece10ebe9d8b36885b7777c56a), [marked matrix two-shore residual](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb). Compare Euclid's moving-prefix motif caps: here too a choice of perspective cannot remove an actual marked edge demand, and the witness sets recurse instead of being mere cardinalities. For n=6 the cube has 64 vertices, and the minimum remains six cuts regardless of the relative placement of the two marked centers. This is independent of the 64 tournament-tiling labels.
