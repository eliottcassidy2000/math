# Binary padding turns tree-count comparison into a Laplacian moment hierarchy

**PROVED.** Let G and H be fixed connected graphs with the same number n of vertices; let Q_m be the m-cube. Write Δ_j=(tr L_G^j−tr L_H^j)/n. If k is the first index with Δ_k≠0, then
    log[τ(G □ Q_m)/τ(H □ Q_m)]/(n·2^m)
      = (−1)^(k−1) Δ_k/(k m^k) + O(m^(−k−1)).
Thus any noncospectral pair has an eventual strict order in spanning-tree count under common binary padding. This order can be decided from the first n Laplacian moments by Newton identities. It requires no pointwise comparison of eigenvalues.

In particular more edges win eventually; at equal edge count the smaller sum of squared degrees wins eventually if it differs. At equal degree sequence, fewer triangles win eventually if their triangle counts differ. The final statement concerns the tree score after padding, not a general method for minimizing triangle multiplicities in Erdős #600.

## Proof and three coefficients

The Laplacian eigenvalues of a Cartesian product add. For J∼Bin(m,1/2), the normalized tree-log ratio is the expectation of
    (1/n) Σ_i [log(2J+λ_i(G))−log(2J+λ_i(H))],
omitting the common zero terms if J=0. This follows from the eigenvalue form of the matrix-tree theorem, since the order n·2^m cancels. For J<m/4 its contribution is exponentially small: the difference is bounded for every nonnegative integer J with the zero convention. On the rest expand log(1+λ/(2J)); the first surviving coefficient is (−1)^(k−1)Δ_k/k and the remainder at order k is O(m^(−k−1)) uniformly. The centered variance of 2J is m, so Taylor expansion on this range gives E[(2J)^(-k);J≥m/4]=m^(-k)+O(m^(-k−1)). This proves the hierarchy.

For the first three orders, putting Y=2J−m gives E Y²=m, E Y⁴=3m²−2m and all odd moments zero. Expanding on |Y|≤m/2 (the discarded tails again contribute exponentially little) gives
    E[(m+Y)^(-1)] = m^(-1)+m^(-2)+3m^(-3)+O(m^(-4)),
    E[(m+Y)^(-2)] = m^(-2)+3m^(-3)+O(m^(-4)),
    E[(m+Y)^(-3)] = m^(-3)+O(m^(-4)),
with the truncated-expectation convention. The remainders follow by retaining enough terms to remove odd powers by symmetry and using E Y⁶=O(m³). Therefore the normalized ratio is
    Δ₁/m + (Δ₁−Δ₂/2)/m² +(3Δ₁−3Δ₂/2+Δ₃/3)/m³+O(m^(-4)).
For interpretation, tr L=Σ degree, tr L²=Σ degree²+Σ degree, and tr L³=Σ degree³+3Σ degree²−6·(triangle count), by expanding L=D−A inside the trace.

## The exact-double retirement cores

Use the common 16-vertex pair from the [exact spectral comparison](https://github.com/eliottcassidy2000/math/blob/4ead7ddf42a56a5f5f2cda96dba2005ef51c128e/research/shannon-erdos600-exact-double-laplacian-dominance.md): the eight-cell core padded once, and the cubic 16-cell core. The sums of the first three powers of their spectra are respectively (72,400,2448) and (48,192,864). These follow exactly from the linear and quadratic factors; a quadratic pair with sum s and product t contributes s, s²−2t, s³−3st. Thus (Δ₁,Δ₂,Δ₃)=(3/2,13,99). For total host dimension d=m+3,
    log(τ_square/τ_cubic)
      = 2^(d+1) [3/(2d) − 1/(2d²) + 3/(2d³) + O(d^(−4))].
The leading term measures the edge gain, but the first finite-d correction is negative despite pointwise spectral dominance. This complements the [seam determinant and three-carrier split](https://github.com/eliottcassidy2000/math/blob/657977437da3da33defe7d6a15f5b155d1ad5386/research/erdos600-retirement-tree-three-carrier-seam-law.md): that decomposition records where determinant contributions originate, whereas low moments decide which differences persist through large binary padding. Neither statistic resolves [unrestricted Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean).
