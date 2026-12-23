# Cubic kernel subdivision lengths have a chi/Dirichlet law

For the [fixed-surplus coherent graph species](nemenyi-coherent-graphs-fixed-surplus-cubic-kernels.md), condition on a fixed positive surplus s and choose uniformly a connected sign-compatible n-vertex support with n+s edges. With probability tending to one its kernel is cubic with E=3s edges. Give those edges a uniformly random order. Let J_i count internal degree-two vertices on the subdivided path corresponding to edge i, before attached trees are counted. Then
\[
n^{-1/2}(J_1,\ldots,J_E)\ \xrightarrow{d}\ L(U_1,\ldots,U_E),
\]
where
\[
L\sim(\sqrt2/c)\chi_{E+1},\qquad
(U_1,\ldots,U_E)\sim \operatorname{Dirichlet}(1,\ldots,1),
\]
independently, with c from the [signed Otter law](nemenyi-even-edge-tree-otter-cancellation-asymptotic.md). Here chi_k is the Euclidean norm of k independent standard normals. This is the exact degree-three-kernel analogue of the [half-normal unicyclic length law](nemenyi-coherent-unicyclic-cycle-length-half-normal.md).

## Marked generating function

Conditional on a fixed cubic kernel, the leading identity term is
\[
\frac{R(z)^{2s}}{|\operatorname{Aut}K|}
\prod_{i=1}^E(1-y_iR(z))^{-1},
\]
where y_i marks the internal path length at edge i. When a random order is used, symmetry of this leading expression makes all E coordinates exchangeable. The earlier proof discarded invalid simple subdivisions and nonidentity automorphisms because they reduce the number of free chains. This remains true after any fixed finite set of length derivatives: each differentiated freely variable chain adds its number of derivatives to its pole order; a forced finite-length or palindrome chain is bounded, and two identified chains still supply at most one pole plus the total number of derivatives on them. Thus every correction remains smaller by at least one power of 1−R.

For nonnegative integers k_i, put k=Σ k_i. Taking k_i derivatives in y_i gives leading extra multiplier ∏ k_i! R^k (1−R)^−k. The square-root expansion and coefficient transfer then show
\[
\lim_{n\to\infty}n^{-k/2}\mathbb E\prod_i (J_i)_{k_i}
=\frac{\Gamma(E/2)}{\Gamma((E+k)/2)c^k}\prod_i k_i!,
\]
independent of the cubic kernel. Ordinary mixed moments have the same limit since lower factorial orders vanish under this scaling. Noncubic kernel probabilities vanish by the earlier fixed-s asymptotic, and their marked moments also lose a pole, so the same law holds without fixing the kernel.

Summing via the multinomial theorem yields total path-length moments
\[
\frac{\Gamma(E+k)}{\Gamma(E)}\frac{\Gamma(E/2)}{\Gamma((E+k)/2)c^k}
=\frac{2^k\Gamma((E+k+1)/2)}{c^k\Gamma((E+1)/2)}.
\]
This is exactly the moment sequence of L=(√2/c)χ_{E+1} by gamma duplication. Independent uniform-simplex proportions have mixed moments Γ(E)∏k_i!/Γ(E+k); multiplying by the L moments recovers the full joint formula. These moments determine the distribution (the total length has a finite moment generating function near zero, and proportions lie in a compact simplex). Tightness and the moment argument prove joint convergence.

For bicyclic s=1, E=3, the total cycle-core subdivision length is asymptotically (√2/c)χ_4√n, and the three normalized chain proportions are uniform on the triangular simplex. The theta and dumbbell kernels retain probabilities 2/5 and3/5, independent of this limit. This is a concrete triangular-vs-cubic parallel with the degree-two to degree-three Moore themes, not a statement about existence of a degree57 Moore graph.

Archive roots: [Hilbert3 packing duality chi distribution](https://github.com/eliottcassidy2000/math/commit/91a62c4b02d1dc3cde83a11fc0dbdcba7e7ddafe), [Fibonacci IP / Euler characteristic / hypercube Morse](https://github.com/eliottcassidy2000/math/commit/131e9a0312c90813a75e809c5ce2a4c423047fac), [6/7 good-period phase interval](https://github.com/eliottcassidy2000/math/commit/01b56bd83865e486f83f4ed99ca549ddac98da9d). The path-length and defect-mass Dirichlet laws are different (parameters one here, 3s/2 in the fixed-surplus component split) and neither should be substituted for the other.
