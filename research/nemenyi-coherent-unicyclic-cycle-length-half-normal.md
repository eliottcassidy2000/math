# Internal cycle length of a coherent unicyclic graph is half-normal

Refine the [signed dihedral unicyclic index](nemenyi-coherent-unicyclic-walsh-dihedral-cycle-index.md). For a uniformly chosen connected sign-compatible unicyclic graph on n vertices, let J_n be the length of its unique cycle. With c≈1.369862568 from the [signed Otter law](nemenyi-even-edge-tree-otter-cancellation-asymptotic.md),
\[
\frac{J_n}{\sqrt n}\ \xrightarrow{d}\ |N(0,2/c^2)|,
\qquad \frac{\mathbb E J_n^k}{n^{k/2}}\to
\frac{2^k\Gamma((k+1)/2)}{\sqrt\pi c^k}
\quad(k=1,2,\ldots).
\]
Thus the geometric cycle itself has scale √n, even though the total connected component uses n vertices and the stable pseudoforest has logarithmically many unicyclic components.

Proof: mark the length l in the signed dihedral index by y^l. The identity rotation contributes (1/2)Σ_{l≥3}y^l R(z)^l/l. Take k derivatives in y at y=1. Up to the finite l=1,2 subtractions, the result is
\[
\frac{(k-1)!}{2}\frac{R(z)^k}{(1-R(z))^k}.
\]
Indeed the k-th derivative of −log(1−yR) is (k−1)!R^k/(1−yR)^k.

Nonidentity rotations involve R(z^q) with q≥2, normally convergent also after multiplication by any fixed polynomial in l. Reflection contributions are convergent powers of R(-z²) with at most R(z)^2, hence remain analytic in z and R(z) near the critical point after the same marking. Their coefficients are O(ρ^−n n^−3/2), smaller than the marked identity contribution for every positive k. The subtraction of the first two finite cycle terms has that same lower-order property. With 1−R(z)~c√(1−z/ρ), singularity transfer gives the marked n-th coefficient
\[
\sim\frac{(k-1)!}{2c^k\Gamma(k/2)}\rho^{-n}n^{k/2-1}.
\]
Divide by the total unicyclic count ~ρ^−n/(4n), obtaining limiting factorial moments (and hence ordinary moments) 2Γ(k)/(c^k Γ(k/2)). The gamma duplication formula identifies them with the stated half-normal moments. The half-normal law is moment-determinate (in particular it has a moment generating function finite in a neighborhood of zero), and the moment sequence bounds imply tightness and distributional convergence.

In particular E[J_n]~(2/(c√π))√n≈.82381√n and E[J_n²]~(2/c²)n. This half-normal is not the Rayleigh law of some different labeled mappings; the signed dihedral identity has the explicit 1/(2l) cycle factor, which is decisive.

Three archive roots: [long cycle triviality near n−2](https://github.com/eliottcassidy2000/math/commit/9d4cd0bb62222f111c97822b681d776b265e2c00), [cycle-length nullspace correction](https://github.com/eliottcassidy2000/math/commit/f9d940b1125dc0a43634c035236e6106ad5c8753), [rooted tournament enumeration P(n)](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3). The theorem concerns connected unicyclic supports of the high Walsh endpoint; it does not identify the cycles of an actual infinite tournament or Collatz orbit.
