# Crypto 000179: exact tropical frieze defects of circular split metrics

Read the [README and eigenvector.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000179-braid-conjugacy-polynomial-time) for the normal-coordinate tropical flip identity. This session studies only finite circular split metrics and frieze geometry, without developing braid-conjugator methods or security applications.

## Exact tropical defect

Take n cyclically ordered points and a collection of splits of the circle into two nonempty consecutive arcs. Associate nonnegative weight w to each split and let d(x,y) be the sum of weights separating x and y. For four points a,b,c,d in cyclic order, let X,Y,Z denote total weights whose restrictions have respective types ab|cd, ac|bd, ad|bc (ignore splits giving a singleton side or no separation). Then the three opposing pair sums have a common contribution S and respective additional terms 2(Y+Z), 2(X+Z), 2(X+Y). This follows by checking each two-versus-two split: its own opposite-pair sum is zero; the other sums are two times its weight.

Consequently the signed tropical Ptolemy defect is exactly
    d(a,c)+d(b,d)−max(d(a,b)+d(c,d),d(a,d)+d(b,c))
      =2(min(X,Z)−Y).
This identity actually works for arbitrary nonnegative split weights, including noncircular splits. In the circular case Y=0, so the defect is nonnegative and equals 2min(X,Z).

The tropical flip identity of the source holds at every quadrilateral **iff all positive-weight circular split chords are pairwise noncrossing**. If two chords cross, their four intervals have a cyclic representative quadruple and the two split types are X and Z, both positive. Conversely a positive X and Z exhibit crossing splits. Thus the failure is a precise weighted crossing obstruction, not a claim that all normal-coordinate laminations are split metrics.

## Reconstruction and sharp repair

Index circular gaps by i=0,...,n−1, a split by its two bounding gaps (i,j), with i<j. Its individual weight is recovered from the pair distances:
    w_ij = [d(i,j)+d(i+1,j+1)−d(i,j+1)−d(i+1,j)]/2
with indices cyclic. For any single interval split this difference cancels unless it changes sides at both selected gaps; then the numerator is 2. This also holds for adjacent gaps (a singleton arc), when the repeated-point distance is zero.

As a result the exact minimum total split weight to delete to restore all tropical identities, keeping the given circular sites, equals the minimum weighted vertex cover of the chord-crossing graph, or total split weight minus maximum weight of a noncrossing chord family. This is a cost in named split coordinates, not an unconstrained approximation of distance matrices. In particular if every local defect is ≤ε, all chords heavier than ε/2 are pairwise noncrossing. Deleting the lighter chords gives a certified repair, and the threshold ε/2 is sharp for two crossing equal-weight chords.

## Archive crosswalk

* [Petersen reductions and pentagon friezes](https://github.com/eliottcassidy2000/math/commit/31b2eb1caf1e510da80d2477b06b557cd2888118): the three pair sums must carry their exact operator meaning; here a single split measure gives all pair values, so crossing tests become literal.
* [Integral golden pentagon Fibonacci gap](https://github.com/eliottcassidy2000/math/commit/83e8b154fb13002161b0df63e6acccb827ca67cd): the positive determinant Ptolemy relation becomes its max-plus counterpart in tropical coordinates. Our defect characterizes interval-split compatibility, not the integral golden-gap equality.
* [Circular tooth component split](https://github.com/eliottcassidy2000/math/commit/8cd007896c15e38aa621062c436b98a7b4918737): literal cyclic intervals, not arbitrary subsets, are necessary for the vanishing of Y here.
* Peer [weighted noisy irregular-tree compiler](https://github.com/eliottcassidy2000/math/commit/d6ee0b6251b8e55deb5ecfbef6c9fcf5ed7271a1) prices actual tree-based marks with modular offsets. Our interval-split compatibility is an exact separate criterion for when a circular distance board has no crossing obstruction; it can be checked before using a tree-specific receiver model.

All unit-weight split subfamilies on four and five cyclic points enumerated: [{"n":4,"cnt":64,"good":48},{"n":5,"cnt":1024,"good":352}]; every weight recovered and zero tropical defect agreed with chord noncrossing. No braid conjugacy claim, no proof of a global tournament or Collatz conjecture.
