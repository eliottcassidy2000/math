# Exact physical triangle-read cost of a symmetric 2-by-3 square

[Euler's overlapping-square table](https://github.com/eliottcassidy2000/abstract-structures/blob/f6e7ad5a13ace7f2b1c34c0b0dc72cd5bdec4352/research/golden-geodesic-two-overlapping-scale-dependent-read-squares.md) shows that F−1 extra *parity reports* suffice to recover the other route across F coarse face orbits. What if the extra read is restricted to one actual fine triangle, with no independently supplied row parity?

Fix F≥2, identical nonempty binary masks A,B on each old face, and fine potentials modulo their common constant. Assume both masks have odd weight, as in the geodesic model. The known data are the coarse A potential modulo its constant. The physical oracle answers in one consistent raw representative, with no known, pinned fine coordinate supplied for free. Flipping that representative by a global constant changes neither coarse output. Then the exact minimum number of clean individual fine-triangle reads needed to recover the coarse B output is

    F · min(|B|, |A symmetric-difference B|).

This holds for fixed or adaptive read schedules. If A≠B, no such bank can correct even one wrong physical answer without rereading or using extra kinds of reports, even if it reads all fine triangles.

## Clean lower bound in the same gauge

On a given parent, partition fine positions by the column (A_j,B_j). To determine B modulo the coarse constant globally, any single-parent invisible change that changes B on that parent but keeps A unchanged is forbidden. In particular:

- Every (0,1) position must be read, since flipping it gives such a change.
- Either every (1,0) position or every (1,1) position must be read, since flipping one of each also leaves A unchanged and changes B.

Neither variation changes any other parent, so its B discrepancy is nonconstant. These conditions cost at least |B minus A|+min(|A minus B|,|A intersect B|) on *every* parent, which gives the stated bound. This argument also holds on the all-zero transcript of an adaptive decoder: if its path has missed either condition, the indicated alternate tape follows the identical path. To attain the bound, either read B on all parents directly, or read A symmetric-difference B on all parents and add the already known coarse A report. The latter addition is well-defined in the common coarse quotient. No explicit physical gauge read is required; the same consistent representative can be used throughout a transcript.

## Noise lower bound

If B minus A is nonempty, the two globally inequivalent targets can differ in just one physical position with the same exact coarse A data. Otherwise A≠B and both are nonempty, so B is a proper subset of A; take one position of B and one of A minus B on a single parent. The two target tapes then differ at two positions while agreeing on coarse A. In either case there exists a full vector of physical answers at distance at most one from both tapes. Every adaptive no-reread sub-bank of that ambiguous report sees exactly the same transcript, so correction is impossible. This does not prevent a redundant bank of named compound parity queries.

## Exact 2-by-3 census

Using the signed sorted triples in Euler's table, weight each triple by its number of distinct permutations and apply the formula. Among all 64 pairs of symmetric choices the distribution of per-parent clean costs is

    0:1, 3:23, 6:6, 9:26, 12:1, 18:1, 24:5, 27:1.

The histogram is the same in either read direction, but not the cost for an individual pair. For instance if A is the center-then-corners mask (orbit −133) and B is the full corners composite in the other direction, then knowing A costs 27 physical reads per old face to recover B; knowing B costs only 3 per old face to recover A. The particular direction of useful advice matters, even though the logical discrepancy rank is F−1 in both directions.

## Three archive transfers

- [Eight-plane joint saturation](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/research/eight-plane-prism-and-node-joint-two-primary-saturation.md) requires actual mixed classes rather than coordinate-only candidates. Here the invisible pair uses both column types and survives the coordinate A report.
- [Ferrers ternary loss and Zeckendorf carry](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) distinguishes a carrier count from a named preimage. Here a discrepancy rank counts freely programmable parities, not the physical sites needed to compute them.
- [Wide Witt mark banks](https://github.com/eliottcassidy2000/math/blob/8d01f47a70ac7eb8604bbcbd7fd0cc8137dd1fa3/research/project11-witt-wide-mark-banks-dual-product-stopping.md) gives a dual-space test for whether a probe adds information. The local test above is its elementary binary analogue: determine whether the remaining column span contains a change of type (0,1), not just whether the bank grew.

This applies only to the symmetric linear masks and these physical queries, not the marked-ray or fivefold ordered reverse.
