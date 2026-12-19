# A determinant-bounded thick core suffices, even in moving charts

Combine the [moving-chart theorem](https://github.com/eliottcassidy2000/math/blob/d15fb15ad6e2b61e014213807139c9d98ff672d5/research/cauchy-projective-determinant-moving-chart-compactness.md) with the independent [outlier strip](./hardy-projective-determinant-continuum-ellipse-optimum.md) and [primitive-line](https://github.com/eliottcassidy2000/math/blob/98ebb8bba34a8d85cc322998d9a56302637d9758/research/weil-projective-determinant-tightness-allows-outliers.md) bounds. No one integral bounded-radius chart for the whole board is needed.

**Criterion.** For every ε>0 suppose there are cores of size at least (1−ε)N whose pair determinants are O_ε(N), and whose normalized attaining-pair charts have row spacing tending to zero. Then the full board has liminf coefficient at least C=log(π/6)−1. The charts may depend on ε and N.

Indeed pass to one ε and its real chart. The image lattice has covolume 1/N; the normalized determinants are the original ones divided by N. Enclose the chosen core in a fixed centered disk of radius K in that chart. Enlarge the core by taking **all** points in the disk. The same vanishing mesh still holds, and the moving-chart density and integrability proof applies to the enlarged core: if its fraction is α, its normalized contribution is at least α²(C+log α)+o(1), by rescaling its own sample size. The exterior has contribution at least β²(C_local+log β)+o(1), β=1−α, by the unrestricted local lower bound, as in the outlier strip note.

For a fixed exterior primitive w, the points with signed determinant j/N lie on one progression of step w in the transformed lattice. Its length inside the disk is at most 2K, while |w|>K. Thus it contains at most **two** frame vectors. Combine the two signs of j: at most four partners at any positive determinant magnitude. Different projective directions give nonzero determinants. Consequently the negative cross contribution in the ordered N² normalization is at worst 8β: at threshold δ≤1, there are at most 4δN partners per exterior point; integrate δ=exp(−s) over s≥0 and count both pair orders. This constant is independent of the lattice distortion and K.

It follows for any fixed ε that the full coefficient has liminf at least the minimum over 0≤β≤ε of
`
(1−β)²(C+log(1−β)) + β²(C_local+log β) − 8β .
`
Send ε to zero. Thus a family improving the disk by a fixed amount needs more than a few arbitrarily large pair determinants or intermediate stretching. It must lack arbitrarily large determinant-bounded thick cores. Finite-row cores and finding a thick core in unrestricted near-minimizers are separate issues; the theorem does not solve either. The [first two rows](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md) already have their own stronger bound.
