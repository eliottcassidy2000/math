# Lattice-scale local limit for the tied Hamilton quartic bracket
2026-12-25. Continuation of the [quadratic-free rectangle lemma](https://github.com/eliottcassidy2000/math/commit/63a8819ebaf23c4c2c1c19f1bfba466dfee31761), whose original atom bound O(1/n) can be sharpened to its natural order n^(-3/2). This is *the quartic bracket*, not the full Hamilton edge derivative (higher-shell interval transfer still costs logarithms).

Keep the tied-row notation P={L=2}, M={L=−2}, O={L=0}; after freezing all nonrectangle signs, Y=Y0+Σ_(i∈P,j∈M) c_ij R_ij, where
c_ij=u_i+v_j−4A, u_i=4Σ_(k∈P)R_ik+2Σ_(k∈O)R_ik, similarly v_j for M.
Since u_i≡v_j≡2|O| mod4, every c_ij/4 is an integer. Define a_ij=c_ij/4, Z=(Y−Y0)/4=Σ a_ij R_ij and σ²=Σ a_ij². Thus Z is supported on the parity class of Σ a_ij mod2.

**Theorem.** With probability 1−O(n^−B) on the frozen signs and tied rows, for any prescribed B, the conditional law of Z admits the uniform local limit
sup_(s≡Σa mod2) |σ P(Z=s | frozen)−2 exp(−s²/(2σ²))/sqrt(2π)| = o(1).
In addition σ²≥c n³ on this event. Consequently the unconditional tied quartic bracket satisfies sup_z P(Y=z | tie)=Θ(n^−3/2), and uniformly P(Y∈I | tie)=O((1+|I|)n^−3/2) for integer intervals. The lower bound is for the maximal atom, not a prescribed value such as zero.

## 1. Uniform nondegeneracy at both scales
As in the rectangle proof, with exponentially high probability |P|,|M|,|O|≥c n and at least c n² coefficients have magnitude ≥c√n. Therefore σ²≥c n³. A union bound using Hoeffding on all u_i,v_j and on the tied A (conditionally sum of fair signs on O) gives max|a_ij|≤C_B√(n log n) with failure O(n^−B−2). Hence max|a|/σ=O(√log n/n).

For the new high-frequency estimate, condition on the original rows and on all frozen signs *except* P–O edges. Under this conditioning the u_i/4 are independent as i varies. Each is a deterministic shift plus one half of a sum of |O| independent fair signs. The v_j/4−A shifts are fixed. Define
X_i(t)=|M|^−1 Σ_j sin²(t a_ij).
For any t, the X_i are independent [0,1] variables over the P–O signs. Each has mean at least
(1−|cos t|^|O|)/2
because E exp(2it u_i/4) is a phase times cos(t)^|O|. This lower bound is uniform in every frozen shift. Put t0=c0/(√(n log n)), with c0 small enough for the earlier max-coefficient bound. On t0≤|t|≤π/2, the expectation is ≥c/log n. Hoeffding gives
(1/|P|)Σ_i X_i(t) ≥ c'/log n
with failure exp(−c'' n/log² n). Take a deterministic mesh of spacing n^−4 on [t0,π/2]. The derivative of each X_i is bounded by Cn using the deterministic bound |a_ij|≤Cn, so the same estimate holds on the entire interval by the union bound and Lipschitz interpolation. This is simultaneous over frequencies and all fixed v_j shifts. (Negative t follows by symmetry.)

## 2. Fourier local limit
Conditional characteristic function φ_Z(t)=∏cos(t a_ij).
For |t|≤t0, all |ta_ij| are bounded by a small absolute constant and
|φ_Z(t)|≤exp(−c σ²t²).
For t0≤|t|≤π/2, use |cos x|≤exp(−sin²x/2) and section 1 to get
|φ_Z(t)|≤exp(−c n²/log n).
Thus its integral over one parity half-period is O(1/σ) uniformly. For fixed u, log φ_Z(u/σ)=−u²/2+O(u⁴ max|a|²/σ²), uniformly on the good events. Since σt0≥c n/√log n→∞, dominated convergence of rescaled integrals (with the high-frequency estimate) shows that
∫_(−πσ/2)^(πσ/2) |φ_Z(u/σ)−exp(−u²/2)| du →0.
Parity gives φ_Z(t+π) = (−1)^(Σ a) φ_Z(t), so the Fourier inversion for admissible s doubles the half-period contribution and is zero for other s. Uniformity in s follows by taking the absolute integral error, yielding the displayed local limit.

For unconditional upper bounds integrate the conditional estimate O(1/σ) and the atypical probability, choosing B>2. Any interval covers at most 1+|I| integer lattice points. Conversely Y has mean square O(n³): conditional Q,U,K variance formulas in the [CLT audit](https://github.com/eliottcassidy2000/math/commit/de921378893786754370da50a858db6497a649c0) and E(A²|L)≤n give this by Cauchy–Schwarz. Chebyshev confines constant probability to O(n^(3/2)) integer points, proving a matching lower bound on the maximal atom.

Hadamard/Euler's full derivative tail bound transfers only a window of width O(n log^(5/2)n) in Y, hence the proved actual neutral bound remains O(n^−1/2 log^(5/2)n). A genuine full-gradient atom estimate requires more than the quartic local limit; one cannot replace the higher-shell perturbation by independent rounding.

Archive lenses: [named first-contact correction and carry labeling](https://github.com/eliottcassidy2000/math/commit/ef15f82a6575f8c2ad51d8022699ca2365f4b06c), [literal coefficient shape rather than score-class range](https://github.com/eliottcassidy2000/math/commit/223a79e08677127a0e9d774a9fa4b520699a5a88), and [Schur-style support shell](https://github.com/eliottcassidy2000/math/commit/509de8a2a82d242a1f82c7f4cce6c79038f79d88). The row/column cross rectangle is a direct tournament-to-binary-matrix structural dictionary. Conditioning retains exactly the variables needed to obtain a true full-lattice Fourier estimate, rather than a macroscopic characteristic bound.
