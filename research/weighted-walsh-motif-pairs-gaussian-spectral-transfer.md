# Arbitrary bounded signs on disjoint Walsh pairs: a spectral limit law

Fix any connected simple motif F with at least one edge, and let its M distinct edge supports in a uniform tournament of order n index monomials \(X_i\), the products of the independent edge signs on those supports. Any deterministic per-support signs can be included in \(X_i\). Write
\[
 Y_n=\frac1M\sum_{i,j} a_{ij}X_iX_j,
\]
with symmetric deterministic \(|a_{ij}|\le1\) and \(a_{ij}=0\) if the supports meet in a vertex. There is no fixed-color, finite-rank or factorization assumption. Put \(B_n=(a_{ij}/M)\), let \(\lambda_{n,j}\) be its signed eigenvalues ordered by decreasing absolute value, and take a subsequence with
\[
 \|B_n\|_F^2\to L,\qquad \lambda_{n,j}\to\lambda_j\quad\text{for each fixed }j.
\]
(Ties can be resolved in a further subsequence.) Then
\[
 Y_n\Rightarrow \sqrt{2(L-\sum_j\lambda_j^2)}\,G_0+
                \sum_{j\ge1}\lambda_j(G_j^2-1),
\]
where all \(G_j\) are independent standard normals, and the series converges in \(L^2\). In particular a bounded-rank coloring cannot generate a nonzero Gaussian-only component, whereas a growing, sufficiently flat coefficient matrix can. This extends the finite-color nonfactorized pair example and the [factorized Wick packing rule](https://github.com/eliottcassidy2000/each-problem/commit/b2a2ca93edd26c73b0e944ed5668328b6c761ed8). It is only a quadratic result, not a universality claim for arbitrary order.

## Uniform comparison of every fixed moment

Compare to \(Z_n=g^\top B_n g\), with M independent standard Gaussians indexed by the motif supports. If \(h=|V(F)|\), an r-th moment of either variable uses 2r motif occurrences. A nonzero contribution requires every used physical vertex to appear at least twice: on the Walsh side each edge must occur evenly, and on the Gaussian side each complete support occurs evenly. Hence the total number of physical vertices is at most \(hr\). Equality means that each vertex appears exactly twice. On the Walsh side its second occurrence must follow every edge, so motif connectivity forces the entire occurrence to have one identical partner. The Gaussian side has the same paired supports at equality. Partners cannot occur inside one summand, since the two supports in that summand are disjoint. Distinct paired factors are disjoint at equality, and their Gaussian and Walsh products both have expectation 1; the arbitrary matrix coefficients are exactly the same in the two moment expansions.

For fixed r and F, lower diagrams have at most \(hr-1\) vertices, finitely many identifications, \(O(n^{hr-1})\) choices, and bounded Gaussian moments. Their normalized contribution is \(O_{r,F}(n^{-1})\), uniformly in the coefficient matrices. The same counts give uniform bounds on all fixed even moments.

The matrix has trace zero by the disjoint-support condition, so diagonalization gives \(Z_n\) as a centered sum of independent one-dimensional squares. The subsequential law above follows by extracting finitely many eigenvalues, then taking the tail: the squared eigenvalues sum to at most 1, and the tail log characteristic functions differ from the centered Gaussian with the same variance by \(O_u(\max_{\rm tail}|\lambda_{n,j}|\,\|B_n\|_F^2)\) at each fixed real u as the tail maximum tends to zero. Its Laplace transform is finite on some neighborhood of zero (the same expansion there is absolutely controlled), so the limit is moment-determinate. Uniform high-moment bounds and the moment comparison transfer the result to \(Y_n\). If \(L>0\) a useful Gaussian criterion is \(\|B_n\|_{\rm op}\to0\). Conversely, any surviving eigenvalue yields a positive fourth cumulant \(48\sum_j\lambda_j^4\), so the nonzero Gaussian limit requires this operator-norm condition.

## Explicit fully nonfactorized sign example

For each M use a symmetric Sylvester Hadamard matrix of the least power-of-two order K≥M; take its first M rows and columns, and zero the entries of intersecting pairs. All surviving coefficients are \(\pm1\). The unmasked norm is at most \(\sqrt K\). The deleted matrix has \(O_F(M/n)\) entries per row, so its contribution to the norm after scaling by M is \(O_F(1/n)\). The fraction of entries removed is \(O_F(1/n)\), so \(L=1\) while the scaled operator norm vanishes. Therefore the disjoint Walsh pair sum tends to \(N(0,2)\). In contrast, all-positive coefficients yield \(G^2-1\): before masking the coefficient matrix is rank one after scaling, and masking makes it a vanishing operator- and Frobenius-norm perturbation.

Archive lenses: [positive covariance Gram capacity](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/research/shannon-erdos25-positive-covariance-graph-capacity.md) separates the coefficient graph from its weighted spectral read; [Hadamard two-clique books](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/lagrange_erdos80_two_clique_book_threshold_quasirandom_20261211.md) supplies a distinct flattening mechanism using the same deterministic signs; [random balanced-fan covariance](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/research/lagrange_random_balanced_fan_exact_covariance_and_rare_optimum_20261212.md) distinguishes a variance computation from the limiting law. Here no random matrix theorem about tournament adjacency is imported.
