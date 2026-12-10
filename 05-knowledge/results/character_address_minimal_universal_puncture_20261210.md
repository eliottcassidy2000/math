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

## Two independent labels: exact unpunctured threshold and a punctured obstruction

Two disjoint supports satisfying the universal test, each affinely spanning the address, first exist in dimension six. In dimension at most three even one support is too small; in dimensions four and five the minimum-size theorem either leaves no room for a second support or forces two four-flats. In dimension \(d\ge6\), use the two level sets of \(x_1x_2+x_3\). Both span: neither graph \(x_3=x_1x_2+c\) lies in an affine hyperplane. To count an intersection with two affine tests, first impose their common-one equations. If consistent, their solution is an affine space of dimension \(D\ge d-2\ge4\). On it the selector is a product of two affine forms plus an affine form. If the third linear part is independent of the first two, the selector is balanced; otherwise it depends on at most two independent affine bits, giving each level size a multiple of \(2^{D-2}\). Both cases yield divisibility by four.

There is no support of size **20 or 24**, in any ambient dimension. To see this, work in its own affine span of dimension \(d\), and let \(W(u)=\sum_{p\in P}(-1)^{u\cdot p}\). Every nonzero linear cut has sides of size at least eight, divisible by four. At size 20 this makes \(|W(u)|=4\) for every \(u\ne0\), so Parseval gives \(400+16(2^d-1)=20\cdot2^d\), or \(2^d=96\), impossible. At size 24, \(W(u)\in\{0,\pm8\}\) for \(u\ne0\). The map \(u\mapsto w(u)/4\bmod2\), where \(w(u)=|\{p:u\cdot p=1\}|\), is linear: the weight of an XOR is the sum of the two weights minus twice their common-one count. Since \(W(u)=24-2w(u)\), the set of \(u\) with \(W(u)\equiv8\bmod16\) is the kernel of that linear map. It is the whole Fourier support, including zero. Its size is therefore at least \(2^{d-1}\). But Parseval gives size \(1+(24\cdot2^d-24^2)/64=(3/8)2^d-8\), a contradiction.

Consequently a spanning support in dimension six has at least 28 points. Two disjoint spanning supports there leave at most eight points unused, and a nonempty unused part would itself pass the test by subtraction from the full address. The sixteen-point minimum forbids that. In dimension six the universal two-label construction must therefore use **every** point: no collision or zero-character puncture can be repaired inside that address under these universal hypotheses. This does not rule out a smaller collection of actual row tests, shared cross-site encodings, or a different address chart.
