# The smallest universal puncture of a binary character address is a four-flat

**PROVED.** Let \(P\) be a nonempty subset, without repetitions, of a binary affine space \(V\). Suppose that for every pair of affine functions \(\ell,m:V\to\mathbf F_2\) the number of points of \(P\) where \(\ell=m=1\) is divisible by four. Then \(|P|\ge16\), with equality if and only if \(P\) is an affine four-flat.

This is a sharp support-level form of the count tests in [protected character-cube gluing](absolute_shtuka_character_cubes_exceed_coarse_ceiling_20261210.md). It concerns **all** affine factors. It does not assert that a particular lattice chart requiring fewer tests has the same minimum.

## Proof

Any affine hyperplane slice of \(P\) has size divisible by four (take \(m=1\)). A slice of size four is impossible: choose an affine function distinguishing two of its points. Its intersection with the slice would then have between one and three points, contrary to the hypothesis. The same applies on the other side of the hyperplane.

Any set with at least two points has an affine cut with both sides nonempty, by separation. Each side must have at least eight points. A singleton also violates the condition by taking both functions constant one. This proves the lower bound.

At size sixteen, every affine cut nonconstant on \(P\) must have side sizes \(8,8\). Translate one point of \(P\) to zero, and let \(W\) be the linear span of the translated set. Every nonzero linear functional of \(W\), extended to the ambient space, is nonconstant on the translated set. Therefore all nontrivial Fourier coefficients of its indicator on \(W\) vanish. Fourier inversion makes the indicator constant on \(W\), and it is one at zero; hence \(P\) is all of \(W\) after translation. Its size gives dimension four. Conversely, the common-one set of two affine functions restricted to an affine four-flat is empty or has codimension at most two there, and so has size divisible by four.

## Consequence for repairing one address collision

Inside an \(n\)-dimensional affine address, \(n\ge4\), delete a proper support \(P\) through the collision and retain the complement. The full address passes the test, so the deleted and retained supports pass simultaneously exactly when one of them does.

* For \(n=4\) a nontrivial split is impossible by the size bound.
* For \(n=5\) the two nonempty supports must have sixteen points each. Both are four-flats, so the remainder cannot distinguish all affine functions on the original five-dimensional address.
* For \(n\ge6\), deleting a four-flat through the collision is optimal for the universal condition. The remainder has \(2^n-16>2^{n-1}\) points, so it is not contained in any affine hyperplane; restrictions of the original affine functions to the remainder stay independent.

Thus dimension six is the first dimension at which a **proper** puncture of this kind can preserve both universal pair counts and the full affine address of the remainder. The weaker [private-point independence test](absolute_shtuka_overlapping_character_cubes_20261210.md) can handle some collisions without deleting anything when a common row is available. Neither argument by itself identifies all prescribed trace tests in a multi-color detector.
