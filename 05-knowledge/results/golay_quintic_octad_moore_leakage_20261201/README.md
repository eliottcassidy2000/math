# The fifth pin, a 240-root octad, and a conditional degree-57 obstruction

The [five-pin Leech calculation](../dehn_corner_packing_leech_zero_sections_20261201/README.md) locates the first imbalance in a unique completing triple. That same triple supports an actual \(S_5\) action, not just a coincidence of thresholds. The octad also contains a literal 112-root family, which can be compared with the 56 slots of the hypothetical Moore graph. The comparison gives a quantitative obstruction to using a fixed root geometry for all transports.

## 1. Five pins and the real \(S_5\) quotient

Fix a five-set \(P\) of Golay coordinates. Its unique octad \(O\) is \(P\sqcup X\) with \(|X|=3\). Among the octads avoiding \(P\), the coordinates in \(X\) occur 32 times each and the other 16 live coordinates occur 33 times each. The fifth pin is the first time the incidence formula asks whether a *specific* sixth coordinate belongs to that one octad: uniformity of the Witt 5-design ends at precisely that check.

By the [Mathieu octad stabilizer](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/griess2.pdf) (see also [Brouwer's octad-graph description](https://aeb.win.tue.nl/graphs/M24.html)), the stabilizer of \(O\) in \(M_{24}\) restricts on \(O\) to \(A_8\) with kernel \(2^4\). Every symmetry stabilizing \(P\) stabilizes \(O\), since completion is unique. Its image on \(P\sqcup X\) is exactly
\[
\{(\sigma,\tau)\in S_5\times S_3:\operatorname{sgn}\sigma=\operatorname{sgn}\tau\}.
\]
An arbitrary permutation of the pins can be extended to an even permutation of the octad by choosing the appropriate parity on \(X\). There are three extensions on \(X\) for each pin permutation, hence image order 360 and full stabilizer order \(16\cdot360=5760\). Fixing all of \(X\) pointwise still leaves \(A_5\) on the pins. The octad incidence test itself only identifies \(X\) as a set, and does not order its three members.

This gives the exact link to the general quintic: \(S_5\) appears on the actual five marked coordinates, and its nonsolvable \(A_5\) persists even after all three completing coordinates have been distinguished. The six order-5 subgroups of \(S_5\) act as six possible Sylow labels under conjugation, the same six-sheet permutation action as in the repo's [quintic resolvent](../monogenic_pentagon_resolvent_20261128/README.md): the 24 five-cycles fall into six sets of four generators. None of this constructs a quintic field from the pins. It gives a shared permutation action; in [Galois theory](https://web.northeastern.edu/dummit/teaching_fa20_5111/fieldthy_4_galois_theory_v1.50.pdf) the additional hypothesis is that the action is actually the Galois action on roots. Nor does the \(S_5\) action cause the numerical balance break, whose proof is the sixth-coordinate incidence described above.

This also sharpens the earlier [E8 tournament-automorphism boundary](../../../01-canon/theorems/THM-868-e8-bridge-score-lattice.md): automorphism groups of tournaments have odd order (and are solvable by Feit–Thompson). Neither the nonsolvable pin action nor the required nonsolvable Moore sheet transport can be an intrinsic symmetry group of an individual tournament. These groups can act on a family, a set of markings, or a transport system; those are different objects.

## 2. 240 inside a single octad and across all 24 coordinates

Restrict the [Leech minimal vectors in the coordinate construction](https://arxiv.org/pdf/2102.08163#page=2) to those supported in \(O\). There are exactly
\[
4\binom82=112 \quad\text{two-coordinate vectors},\qquad
2^7=128 \quad\text{eight-coordinate vectors}.
\]
The all-nonzero family contributes none. Rescale by \(1/\sqrt2\): the vectors are \(\pm e_i\pm e_j\) and all \((\pm\tfrac12)^8\) with even minus parity. This is the actual 240-root \(E_8\) system inside the marked Leech section, not roots of squared norm 2 in the ambient Leech lattice. The unscaled vectors have squared norm 4. In four coordinates the analogous two-coordinate family gives the 24 roots of \(D_4\). Three disjoint octads partitioning the 24 coordinates give an orthogonal copy of \(\sqrt2 E_8^{\oplus3}\) of index \(2^{12}\) in the unimodular Leech lattice: each block has covolume \((\sqrt2)^8=16\). Such partitions are the lines in the [octad geometry](https://aeb.win.tue.nl/graphs/M24.html).

In the [15–112–113 construction](../triple_15_112_113_20261201/ARITHMETIC.md), Euclid parameters \((8,7)\) give
\[
15+112+113=2\cdot8(8+7)=112+128=240.
\]
Here the even leg matches the \(D_8\) root count, and primality of 113 is not needed for that equality. It is the same split as \(2\cdot8\cdot7+2^7\) in the actual root coordinates. The original area is also \(7\cdot120\), where 7 is the inradius and 120 the semiperimeter. The 120 antipodal pairs of the \(E_8\) roots, the 120 permutations of the five pins, and the triangle's semiperimeter are three readings of 120; no canonical equivariant identification of these sets is asserted. Another exact reading of 240 is the first nonconstant coefficient of \(\Theta_{E_8}=E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n\), using the squared-norm-over-two grading; see [Zagier](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.1007/978-3-540-74119-0_1/fulltext.pdf#page=34).

## 3. A 56-slot \(D_8\) frame necessarily breaks in an exact Moore chart

The [prior Moore transposition](../moore113_farey_elliptic_archive_20261201/README.md) uses 112 changed contacts and the spectrum gap 15, while 113 comes from the degree formula \(2d-1\). This accounts for the triangle on the Moore side without a root system. The root system supplies a concrete *testable encoding*: label the 56 leaves per branch by the 56 antipodal lines of \(D_8\), and ask the interbranch permutations to preserve that geometry.

Distinct \(D_8\) lines are nonorthogonal exactly when their two-coordinate supports meet in one coordinate. The two lines on each support therefore have identical neighborhoods. Conversely supports sharing a coordinate are adjacent and cannot be open-neighborhood twins; different disjoint supports can be distinguished by a third support meeting just one, using one of the unused coordinates. Thus the 28 pairs are intrinsic to this line geometry. Preserving it preserves a nontrivial system of blocks, incompatible with the [primitive holonomy theorem](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md).

**Quantitative version.** In *every* such branch labeling of an exact degree-57 chart, at least **36 source pairs split** across the entire collection of matching links (each unordered link counted once, in either direction). Thus at least two links fail pair preservation. The proof does not assume that other structure on the \(D_8\) lines is respected.

Let \(X\) be the leaf adjacency on the direct sum of centered 56-sheet spaces. The Moore identity restricted to that direct sum is \(X^2+X=56I\): the head contribution and all-ones blocks vanish on centered fibers, and there are no intra-branch leaf edges. For each branch project onto pair-constant centered vectors, of dimension 27. Let \(P\) denote their joint projection (rank \(m=57\cdot27=1539\)) and \(B=PXP\) viewed on its image. The branch-diagonal blocks vanish, so \(\operatorname{tr} B=0\); its eigenvalues \(b_j\) lie in \([-8,7]\). Compression gives
\[
\|(I-P)XP\|_F^2=\sum_{j=1}^m(7-b_j)(b_j+8).
\]
Subject to these bounds and zero trace, the concave sum is minimized at an extreme point with at most one \(b_j\) not at an endpoint. For \(m=1539\), the extreme spectrum is 820 copies of 7, 718 copies of \(-8\) and one 4. The minimum is 36. Equivalently the general rounding term is \(r(15-r)\), with \(r=8m\bmod15\).

A split source pair loses squared projection \(1/2\), by following its unit pair-constant vector into the target branch and projecting onto target pairs. An intact pair loses zero. The centering does not change the leakage because constants map to constants. A link and its inverse break the same number of pairs (each intact source pair corresponds to exactly one intact target pair). Thus the sum of the two directed contributions is exactly the number of split pairs on that link. Summing proves the lower bound. At most 28 can split on one link, giving the assertion about two links.

This rules out using the octad's 112-vector frame as a universally respected geometry for Moore contacts, even though the degree and Pythagorean identities fit exactly. It does **not** decide the unrestricted existence of the Moore graph; matchings can break the frame. The useful next question is whether actual partially completed boards can distribute this leakage across available links without violating the overlapping radius-two tests.

Run `node verify.js` to replay the pin restriction counts, the intrinsic twin pairs, and the finite trace-rounding and matching calculations.
