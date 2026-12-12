# Optimal affine-line torsion gluing with distinct probes

Keep the full local four-cycle bank on each affine line of F_q^d, for q≥4 a prime power and d≥2. Let A be a finite additive palette with nontrivial A[2], D=2(q−2) the local code distance, and B the number of affine lines. Then the **exact minimum number of additional cross-line reads preserving distance D is (q−2)B**, even when every cross-line probe must be distinct. There is a linear-time decoder for fixed q and A.

The lower bound and cut characterization are [Euler's](https://github.com/eliottcassidy2000/abstract-structures/blob/b44995c38645ab1b0591cc0df5ad5943266c8b34/euler/AFFINE-LINE-TORSION-GLUING.md), following [Hadamard's local distance](https://github.com/eliottcassidy2000/math/blob/99973a284a95a6d388f2eeeee379040f538117db/05-knowledge/results/hadamard_tournament_palette_optimal_robust_affine_banks_20261212.md). The new step is an explicit Hamilton cycle of legal line contacts, with enough distinct measurements at each contact to meet the lower bound.

## A rainbow point cycle produces the line cycle

Identify F_q^d with the extension field F_(q^d); let g generate its multiplicative group, so g∉F_q. List the nonzero points in power order g^0,g^1,…,g^(q^d−2), cyclically. Each successive point pair lies on the line g^t L, where L=1+F_q(g−1). These lines are distinct: L does not contain 0, and if multiplication by λ fixes L, preservation of its direction forces λ∈F_q^*. If λ≠1, the difference λ·1−1 puts 1 in the direction, making L contain 0, a contradiction. Hence the multiplicative orbit has full size q^d−1.

Insert 0 between 1 and g. The two replacement lines F_q and gF_q contain 0, so neither was in the old cycle; they are distinct because g∉F_q. The new point cycle uses each point exactly once and all its consecutive pair-lines are still distinct.

Traverse those used lines cyclically. Consecutive lines share their common point in the original point cycle. For every unused line pick any one of its q points and assign it there. At each point insert all lines assigned to it between the incoming and outgoing used lines. They all contain the insertion point, so all consecutive contacts stay legal. This produces a Hamilton cycle on **all** B affine lines.

## Exact count and decoding

At each cycle contact, choose q−2 different leaf-edges from the first line through the shared point and any one leaf-edge from the other line through that point. This is possible because there are q−1 choices, and yields q−2 distinct probes. Different contacts use different unordered line pairs, so no probe repeats. On the unresolved line constants the resulting multigraph is the cycle with each edge of multiplicity q−2; its minimum cut is 2(q−2)=D. Euler's ledger now gives distance D exactly. Conversely every line must have cross-degree at least D by the singleton cut, so at least DB/2=(q−2)B cross-reads are necessary.

To decode when twice the number of corruptions plus the number of known erasures is below D, first recover every local line word modulo its A[2] constant. Subtract any local representatives from the cross-reads. The remaining predicted values are differences of constants on consecutive cycle vertices (sign is immaterial for A[2]). Fix one vertex constant to zero as a gauge and find a minimum disagreement assignment by dynamic programming around the cycle, pricing each edge by the observed q−2 residuals and ignoring erasures. The cross-code minimum cut ensures uniqueness modulo the global constant in the stated radius. This costs O(B(q−2)|A[2]|²) after local decoding, thus linear in the bank size for fixed q and A. In dimension one there is only one line and no gluing is needed.

**Dictionary:** A rainbow cycle in the point graph, colored by affine lines, lifts to a Hamilton cycle in the line-contact graph after unused colors are inserted at a common point. Here the point marks certify that every contact costs legal, physical probes rather than an abstract edge.
