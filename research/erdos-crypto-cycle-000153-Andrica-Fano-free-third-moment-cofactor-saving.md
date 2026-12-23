# 000153 — the Fano exclusion strictly improves the sharp scalar spectral tariff

Cycle 220/223. Independent arithmetic. The ideal degree3 two-moment Gram law of 152, 6/7 of eigenvalues2 and 1/7 at9, is precisely the Fano incidence block (2I+J). Actual rough triprime cores exclude Fano by 122. We now convert that named forbidden pattern into a STRICT positive spectral gain for every 3-regular full-rank basis.

Let B be a square triprime incidence basis with every row and column weight3, linear carrier and no Fano subgraph. Write G=B^TB=3I+A; A is a simple 6-regular column-intersection graph. If any vertex neighborhood is a clique, that vertex and its six neighbors are a saturated K7 component. The seven triples then have exactly seven prime labels, each occurring three times; by linearity they cover every pair once, giving the Fano plane (the unique Steiner triple system on seven vertices, also readily constructed by starting with three lines through one point). Hence each vertex has at most14 edges among its six neighbors, so tr A³≤28v, rather than scalar extremal30v.

Set R(x)=(9−x)(x−2)^2. Then R(3I+A)=−A³+4A²+11A+6I; tr R(G)≥2v. Removing one column from B then one row changes the Gram by a principal deletion and a rank-one term. Embed the cofactor Gram with one zero row/column; the difference from G has bounded rank≤3 and bounded operator norm≤18. For each power up to3, telescoping and the trace-norm bound gives an O(1) difference (all norms≤9). Thus the cofactor Gram M of order m=v−1 has tr R(M)≥2m−O(1).

Use the quadratic Q interpolating log at2 twice and9 once as in 152. The Hermite remainder, by the integral representation of log, is
Q(x)−log x=R(x) ∫_0^∞ dt/[(2+t)^2(9+t)(x+t)] ≥κ R(x),
κ=∫_0^∞ dt/[(2+t)^2(9+t)^2] = [1/9−Q'(9)]/49 ≈.003701524735.
The exact remainder follows from the third divided difference of −1/(x+t), which is the reciprocal product of the four denominators, integrated. The integral decreases with x, so its minimum over x≤9 is at9. Summing over cofactor eigenvalues, the gain over 152 is at least 2κm−O(1) in log det Gram, or κm in log absolute cofactor. Thus each cofactor is O((2^(3/7)9^(1/14)e^(−κ))^m), base≈1.5687924. The actual rough prime-core exclusion now reaches (0.3701185−η)log P vertices in this cubic-regular regime, using the same centered log-label argument.

This is a genuine gain from the Fano-free physical structure, rather than fitting a better scalar moment estimate. It applies specifically when the selected square basis is 3-regular. A whole guard bank need not admit such a basis; high-rank necessity remains open.

Roots:
* [Hadamard alphabet-six Fano resolution obstruction](./hadamard-alphabet-six-fano-triple-resolution-obstruction-20261223.md): named triple geometry excludes exact local resolution.
* [Tournament shifted Gram determinant triangle law](./tournament-minimum-variance-shifted-gram-determinants.md): local triangle restrictions force a higher spectral shape.
* [Hardy defect-star Pasch/Fano tiling lift](./hardy-crypto-note-047-defect-star-tilings-pasch-fano-lift.md): Fano obstruction occurs in a genuine local tiling class.
* Fermat's fixed-core cusp spectral deformation and Hadamard's fourth-moment wedge distinction inspire using the forbidden actual core's higher moments, rather than preserving only aggregate size and variance.

Andrica remains unresolved without a global coverage-to-core theorem.
