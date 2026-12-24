# Berry–Esseen scale for reflection-fixed Hamilton paths
2026-12-24 · lagrange

For either named-\(J\) boards or uniform self-converse classes on \(2m+\epsilon\) vertices, \(\epsilon\in\{0,1\}\), the [Heraclitus CLT](https://github.com/eliottcassidy2000/each-problem/commit/5c52702cb06feaf6a82fb5ce8a1196eef5a910df) has a uniform quantitative form:
\[
 d_{\mathrm K}\!\left(\sqrt{2m}(H_J/m!-1),N(0,1)\right)=O(m^{-1/2}).
\]
No matching lower bound or Edgeworth expansion is asserted. This is for \(J\)-reversed paths, not the ordinary total Hamilton count.

## Full Walsh-energy derivative, not only variance

Write \(H_J/m!=1+\sum_{s\ge2}U_s\) in the original independent Rademacher arc-orbit bits and let \(u_s=\|U_s\|_2^2\). The exact [shared-run expansion](https://github.com/eliottcassidy2000/each-problem/commit/818316cca751ce280fb1e31dbe00d05cbc71ca5d) gives not just \(\sum u_s\), but its degree-resolved terms. Couple the two compared boards so corresponding bits have correlation \(\rho\), independently by orbit. Then the normalized product moment is \(1+\sum_s \rho^s u_s\) by Walsh orthogonality. In the shared-run proof, only a genuinely shared named bit contributes a nonconstant factor, now multiplied by \(\rho\). Thus each term with \(2j\) selected adjacency bits and no anchor contributes to \(u_{2j}\); each term with \(2j+1\) selected adjacency bits and the terminal anchor contributes to \(u_{2j+2}\). All those contributions are nonnegative.

Consequently
\[
                \sum_{s\ge4}s\,u_s=O(m^{-2}).
\]
For completeness, for \(j\le m/4\) in the unmarked sum, \((m)_{2j}\ge(m/2)^{2j}\), \(\binom{m-2j}{r}\le m^j\) and summing the compositions with factor \(2^r\) gives at most \(2\cdot3^{j-1}\). The unmarked bound is \(O((3/m)^j)\). For the marked sum use \((m)_{2j+2}\ge(m/3)^{2j+2}\) for large \(m\), \(\binom{m-2j-2}{r-1}\le m^j\), and sum the remaining composition factors; this is \(O(m^{-2}(C/m)^j)\) with an absolute \(C\). The high-\(j\) part has the same factorial bound as the source (\(2^m/\lfloor m/2\rfloor!\), for each family), and multiplying by a degree at most \(m\) is harmless. Weighting by the degree preserves the \(O(m^{-2})\) remainder after removal of degree two.

## Conditional rows and nonlinear normal approximation

Condition on the endpoint assignments of the unordered pair bits from the quadratic-observer construction. Concretely each pair has fair independent \(X,Y\); its assignment is determined by \(A=XY\) and residual sign \(X\) is independent of \(A\), with \(Y=AX\). Each contributing monomial uses at most one of \(X,Y\) per pair (in any single candidate the pair appears consecutively at most once). Substituting \(Y=AX\) therefore preserves its sign degree after conditioning. Group the residual signs according to the chosen endpoint and include the corresponding central sign \(C_i\) in row \(i\). Conditional on assignments these rows are independent. This degree preservation is needed to control deleting rows, not just deleting individual signs.

Let \(T=\sqrt{2m}(H_J/m!-1)\), and call its normalized degree-two part \(W\) and remainder \(\Delta\). Conditional on assignments, \(W\) is the sum of independent centered terms \(W_i=-\sqrt{2m}[(R_i^2-d_i)+C_iR_i]/[m(m-1)]\), where \(d_i\) is the named degree and \(R_i\) is its row sign sum. Put \(\sigma_A^2=\operatorname{Var}(W\mid A)\), \(\bar d=(m-1)/2\). Since \(\sum_i d_i=m\bar d\) exactly, we obtain
\[
 \sigma_A^2
   =\frac{m-2}{m-1}+
     \frac{4}{m(m-1)^2}\sum_i(d_i-\bar d)^2.
\]
Indeed the raw conditional variances are \(2d_i^2-d_i\). The variance is uniformly bounded above and away from zero for \(m\ge3\), and from the binomial degree marginals \(\mathbb E\sigma_A^2=1\). The nonnegative correction to \((m-2)/(m-1)\) thus gives \(\mathbb E|\sigma_A^2-1|\le2/(m-1)\), without a maximum-degree error or a logarithm. The third absolute moments satisfy \(\sum_i\mathbb E(|W_i|^3\mid A)=O(m^{-1/2})\) uniformly, by the sixth moment of a Rademacher row sum and \(d_i\le m-1\).

Let \(\Delta_i\) be the conditional projection of \(\Delta\) onto all rows other than \(i\), with assignments still fixed. Orthogonality in the residual signs shows the sum of squared deletion costs counts each monomial once per distinct row touched, hence at most once per degree:
\[
  \mathbb E \sum_i \mathbb E[(\Delta-\Delta_i)^2\mid A]
         \le 2m\sum_{s\ge4}s\,u_s=O(m^{-1}).
\]
In this step conditional and original energies agree after averaging by degree: distinct original monomials with the same residual sign set differ by an assignment factor of mean zero, or equivalently use orthogonality and the exact degree-preserving sign substitution. The unweighted norm \(\|\Delta\|_2=O(m^{-1/2})\) follows as well.

Apply [Chen–Shao, Theorem 2.1, (2.5)](https://arxiv.org/pdf/0708.4272#page=3) conditionally to \((W+\Delta)/\sigma_A\). The independent row summands have conditional variance sum one after scaling and the leave-row terms are independent of that row. Its three errors are the third absolute moment sum, the expectation of the absolute product of the normalized linear part and remainder, and the sum of products with the normalized deletion costs. After averaging, all are \(O(m^{-1/2})\), by the previous estimates and Cauchy–Schwarz over the row index and the assignments. Replacing the mixed \(N(0,\sigma_A^2)\) reference by \(N(0,1)\) costs \(O(\mathbb E|\sigma_A^2-1|)=O(m^{-1})\), from the uniformly bounded variance interval and direct differentiation of the Gaussian CDF in its variance. This proves the named-board result. The [sharp class transfer](https://github.com/eliottcassidy2000/math/commit/065f5b5001c965e448570abede1e9ebe9bce07b0) changes its distribution function by \(O(m^3 2^{-4m})\).

## Fresh corpus links

- [Plasma's common-bit machinery](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex#L501-L569) prices the mass of an actual common intercept before treating comparison blocks. Here the conditioning is exact and the first new bound prices the influence of a deleted actual row; no Haar statement about Collatz is used.
- [Protected Frattini glue](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_one_glue_all_frattini_rank_ge3_20261210.md): a single coordinate can be harmless in each ordinary call but still contribute to the global comparison. Here a conditional row stands for the entire set of signs assigned there; counting a monomial only by its total mass misses that exposure.
- [Dyadic aliquot frontier](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/aliquot_dyadic_frontier_20261014e.md): bound one native coordinate before a remaining factor is sampled; here the conditional variance becomes deterministic up to a nonnegative order-\(m^{-1}\) correction once the total number of assigned pairs is fixed.
- [Adaptive residual proof selector](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/adaptive_boundary_selector_20261004.md): retaining the named suffix after a deletion avoids confusing two certificates. Here retaining each deleted-row projection permits a Kolmogorov bound without treating the nonlinear remainder as independent.
