# A quantitative impurity tax for symmetric Moore SDP templates

Combine [the Moore two-projector relaxation](https://app.slack.com/archives/C0CR5PHT4LR/p1796932362587879) with [the marked-grid invariant-space test](https://github.com/eliottcassidy2000/math/commit/4c3a92ffe5b0c68230ef7f948da3f6f57b20a74e). A translation-based matching bank does not merely fail Boolean completion: the spectral relaxation forces a substantial amount of fractional mass.

Suppose a symmetric weighted candidate A has entries in [0,1], is in the edge-marked Moore grid with the two centers and two first shells unchanged, and has symmetric reciprocal doubly stochastic exterior blocks P_ij, with zero same-row blocks. Impose both Moore projector inequalities, with eigenvalue bounds r>s on the orthogonal complement of the constants. Define the raw impurity \(\mathcal I=\sum_{ij} A_{ij}(1-A_{ij})\), counting ordered entries.

For an orthogonal decomposition of the column label space into a constant line plus common invariant summands W_j⊂1^⊥ for all exterior blocks, let w_j=dim W_j. Then
\[
 \boxed{\quad
 \mathcal I \ \ge\ (r-s)^2\sum_j
       \left\{\frac{-s\,d\,w_j}{r-s}\right\}
       \left(1-\left\{\frac{-s\,d\,w_j}{r-s}\right\}\right),
 \quad}
\]
where braces are fractional parts and d is the Moore degree. Allowing complex summands is harmless; the symmetric real matrix is Hermitian after complexification.

## Proof

On the space of one W_j in each of the n=d−1 exterior rows, plus one copy of W_j on the column shell, A preserves the resulting subspace of dimension d w_j. Coupling to row-shell vertices or the marked centers vanishes because W_j is orthogonal to constants. The trace of A on the subspace is zero: all exterior diagonal blocks vanish, as does the internal column-shell block. Its eigenvalues lambda_i are in [s,r], and \(x_i=(\lambda_i-s)/(r-s)\) belong to [0,1] with sum \(-sdw_j/(r-s)\). For a list of numbers in [0,1] of fixed sum a, the sum of \(x_i(1-x_i)\) is at least \(\{a\}(1-\{a\})\): the concave minimum over that polytope occurs at a vertex, where at most one coordinate is not an endpoint.

On the mean-zero space the nominal projector product has eigenvalues precisely \(x_i(1-x_i)\), and it vanishes on the constants. It is positive semidefinite, so contributions from the orthogonal summands add as lower bounds. Its full trace is exactly \(\mathcal I/(r-s)^2\) by the diagonal residual identity. This proves the inequality. In particular the Boolean limit forces each summand dimension to satisfy the original spectral divisibility condition.

## Explicit translation penalties

If all the exterior blocks are invariant under a common regular abelian column action, the characters give n−1 one-dimensional summands. At degree 57, the fraction is the fractional part of \(8·57/15=30+2/5\). Consequently
\[
             \mathcal I\ge225\cdot55\cdot(2/5)(3/5)=2970.
\]
The marked edges and shell rows are Boolean, so that impurity lies in the 3136 exterior rows. Their mean row impurity is at least 2970/3136>0.947, and in particular at least one of them must be that diffuse. This is far above the [sufficient Boolean rounding radius](https://app.slack.com/archives/C0CR5PHT4LR/p1796932386157019) of \(\sqrt2-1\) for the maximum row impurity. At degree 7, \(3·7/5=4+1/5\) and the analogous lower bound is \(25·5·(1/5)(4/5)=20\).

For a common regular nonabelian action, its irreducible fiber of dimension m instead contributes m copies of a multiplicity-space bound with effective w_j=m. Inherited symmetries may therefore weaken or strengthen the tax depending on the actual irreducible dimensions. None of these inequalities tests fractions outside the specified common symmetry class, let alone excludes a nonsymmetric Boolean Moore graph.
