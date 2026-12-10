# What Frobenius order tables and finite conductor budgets retain

## Full-split compression for nonfree modules and mixed exponents

[Euler’s prime-power compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796928740045389) holds also for arbitrary finite abelian groups, including unequal local cyclic degrees. Let the joint abelian Galois group have \(p\)-primary character group
\(G_p^*=\bigoplus_{\nu=1}^{n_p}\mathbf Z/p^{a_\nu}\), and let \(\ell_{i,p}\in G_p^*\) denote the \(p\)-part of each marked cyclic character. From the \(p\)-primary full-split subset table write
\[
 r_p(S)=\log_p|\langle\ell_{i,p}:i\in S\rangle|.
\]
Then the density of primes at which the \(p\)-part of the order in each marked quotient divides \(p^{b_i}\) is
\[
 p^{-\max_{S}\{r_p(S)-\sum_{i\in S} b_i\}} .
\]
For composite orders, multiply the resulting probabilities over \(p\), since a uniform Frobenius element of the joint abelian group has independent primary components. In exponent coordinates for a uniform cyclic degree \(p^a\), the threshold of divisibility by \(p^{k_i}\) corresponds to \(b_i=a-k_i\).

Here is a proof that does not assume free modules. Lift the \(\ell_i\) to row vectors in \(\mathbf Z_p^{n_p}\), and adjoin the diagonal rows \(p^{a_\nu} e_\nu\). The submodule size modulo the diagonal lattice is the total \(\sum a_\nu\) minus the minimum valuation of a full-size determinant of those augmented rows. For \(J\) a selected subset of marked rows, optimize over the complementary diagonal rows once and call the resulting log-size contribution \(g(J)\). Then \(r_p(S)=\max_{J\subset S}g(J)\). Multiplying marked row \(i\) by \(p^{b_i}\) reduces the contribution with row set \(J\) by \(\sum_{i\in J}b_i\). Because the penalties are nonnegative, maximizing with \(r_p(S)\) instead of \(g(S)\) gives the same maximum: an attaining minor can discard all unused rows. Finally \(p^{b_i}\ell_i\) annihilating Frobenius is exactly the specified order condition.

In particular subsets of size at most \(n_p\) suffice throughout; one never uses more marked rows in a determinant. This arity is sharp without additional assumptions: over \((\mathbf Z/p^a)^n\), compare the \(n\) coordinate characters with \(n-1\) coordinate characters followed by their sum (\(n\ge3\)). Every proper subset generates a free direct summand of the same rank in both configurations, but the entire collections have different full-split density. If only total full-split densities across all primes are supplied, their rational prime factorizations recover each of these primary log sizes.

## Arbitrary probe budgets reduce exactly to finite-field coding

The [prime-power balanced bank](https://github.com/eliottcassidy2000/math/commit/4503a5c7965de59760f625d13e15354964051d1e) optimizes every order shell at its natural projective length. For an arbitrary budget \(B\), the optimal **worst-case** Hamming distance of exponent words over \((\mathbf Z/m)^n\), with \(B\) marked rows, is
\[
             \boxed{\ \min_{p\mid m} d_p^*(B,n)\ },
\]
where \(d_p^*(B,n)\) is the largest minimum over nonzero messages for a \(p\)-ary linear \([B,n]\) encoder (zero permitted when injectivity is impossible). This concerns marked exponents, not collapsed order symbols.

For any given matrix of rows, its worst distance equals the minimum distance of its reductions modulo the distinct primes dividing \(m\). A nonzero message has some nonzero primary component \(p^{a-k}w\) with \(w\) primitive there. At every row where the reduction pairs nontrivially with \(w\bmod p\), that component and hence the composite evaluation are nonzero. Conversely, a message supported on a single primary component with order exactly \(p\) realizes the reduced code distance exactly. The reduced encoders for different \(p\) can be chosen independently and lifted together by CRT, giving the optimum formula. Arithmetic realization uses separate auxiliary prime conductors with cyclic degree \(m\) and prescribed marked Frobenius rows, as in the cited conductor construction. Repeated row directions represent distinct primes with the same coefficient vector, not repeat purchases or the same rational prime.

For example at \(m=p^a\) let \(N_a=p^{(a-1)(n-1)}(p^n-1)/(p-1)\) be the natural projective length, with distance \(d_1=p^{a(n-1)}\) in the smallest order shell. Adding \(r\le p+1\) rows with mod-\(p\) MDS geometry gives an increase of \(\max(0,r-n+1)\) in **each** shell (for \(r<n\) use \(r\) independent rows; otherwise use a Vandermonde arc including the possible point at infinity, with \(n\le p+1\)). Indeed any nonzero reduced form vanishes on at most \(n-1\) of the extra rows, and an annihilator of \(n-1\) independent rows lifts to a primitive form vanishing exactly on those rows, giving equality in each shell. This is optimal for the worst distance for \(r\le\min(p+1,p+n-1)\) by the linear Griesmer inequality: to improve \(d_1\) by \(z>0\) needs at least \(\sum_{i=0}^{n-1}\lceil z/p^i\rceil\ge z+n-1\) extra rows. When \(r<n\) it disallows any improvement. No claim of separately optimal higher-shell distances at arbitrary lengths is needed for the error-correction conclusion.
