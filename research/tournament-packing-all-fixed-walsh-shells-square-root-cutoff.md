# Every fixed packing Walsh shell has a square-root cutoff transition

In a uniform tournament of order n let \(J_K\) be the sum of \(2^{\#\text{cycles}}\) over the actual disjoint directed odd-cycle packs occupying at most K sites, including the empty pack. Write \(\mu=\mathbb E J_K\). The exact [even-run coefficient formula](https://github.com/eliottcassidy2000/each-problem/commit/a8502927cd4476a812ce765ac0e190935ccea6a5) says only disjoint even-edge path forests occur. The reported uniform first Wick remainder after the two connected terms is consistent with a larger hierarchy: remove **all exact Walsh coefficients of edge degree less than \(2m\)**, for a fixed \(m\ge1\), and let \(R_m\) be the residual.

Assume \(K=K(n)\to\infty\), \(K\le n\), and put \(t=K/\sqrt n\). Let \(G_j\) be independent standard normals associated to the signed \(2j\)-edge path sums. At \(t\to\tau\in(0,\infty)\),
\[
 \frac{R_m}{\mu n^{-m}}\Rightarrow
 \sum_{\substack{m_1,\ldots,m_m\ge0\\\sum j m_j=m}}
 \frac{(\sqrt2\,\tau)^{\sum m_j}}{\prod_j m_j!}
 \prod_j {\rm He}_{m_j}(G_j).
\]
At \(t\to0\), divide by \(\mu n^{-m}t\) instead and the limit is \(\sqrt2 G_m\). At \(t\to\infty\), divide by \(\mu n^{-m}t^m\) and the limit is \((\sqrt2)^m{\rm He}_m(G_1)/m!\). The fixed-size motifs in these limits can be taken jointly across finitely many fixed edge degrees. This is a growing-cutoff statement for random tournaments, not an exact-score conditional result or deterministic asymptotic for every board.

In particular the six-edge shell at \(K/\sqrt n\to\tau\) is
\[
 \sqrt2\tau G_3+2\tau^2G_1G_2+\frac{\sqrt2}{3}\tau^3(G_1^3-3G_1).
\]
Thus the six-edge path, wedge-plus-four-edge path, and triple-wedge read all coexist at the transition. The cubic and product share a Gaussian with earlier shells; the three terms are not asserted to be independent.

## Uniform coefficient calculation

Let a forest have e edges, r nonempty components and \(v=e+r\) vertices. In the coefficient formula put \(q=k-e\), so the number of ordinary uncontracted objects is \(q-r\). The unrestricted odd weighted permutation count is \(2q!\) for \(q\ge1\). For fixed \(e,r\), ordinary fixed-point exclusion gives
\[
 A(q,q-r)/(2q!) \longrightarrow e^{-2}
\]
by the alternating series with terms \((-2)^i(q-r)_i/[i!(q)_i]\), dominated by \(2^i/i!\). The last term for r=0 where no objects remain uses the correct weight 1 rather than 2 and is negligible in this limit. For every r, \(A(q,q-r)\le 2q!\), because it counts a subset with nonnegative weights.

The k term of the forest coefficient can be divided by \(2(n)_k/2^k\), giving precisely
\(2^r (k-e)_r/(n)_v\) times \(A(q,q-r)/(2q!)\). The weights \(2(n)_k/2^k\) over k≤K give \(K-k\) a uniformly tight distribution: the k=K−j weight relative to k=K is at most \(2^j/j!\). The unrestricted k=K term alone is comparable to \(\mu\) for K large, and the small k terms have negligible weight. Therefore, uniformly along growing cutoffs,
\[
 a_{e,r}=(1+o(1))\,2^r\mu K^r/(n)_v
 \quad\text{for each fixed }(e,r),\qquad
 |a_{e,r}|\le C\,2^r\mu K^r/(n)_v
 \quad\text{for all feasible }(e,r).
\]
This uses only the coefficient compiler at fugacity two. No positivity of arbitrary other Walsh expansions is assumed.

## Uniform tail after the shell

At edge degree e and component count r there are
\((n)_v\binom{e/2-1}{r-1}/(2^r r!)\) supports. Using \((n)_v\ge(n/{\rm e})^v\), their variance together is at most \(C_1^e\mu^2 n^{-e} y^r\), with \(y=K^2/n=t^2\le n\). The degree-2m shell variance is bounded below by a positive m-dependent constant times \(\mu^2 n^{-2m}(y+y^m)\), using the single path and all-wedge forests (one term suffices if m=1). For e≥2m+2 the ratio is at most \(C_2^e n^{2m-e}\) when y≤1 or r≤m. For y≥1 and r>m it is at most \(C_2^e n^{2m-e+r-m}\le C_2^e n^{m-e/2}\), since r≤e/2. Summing the geometric tail gives \(O_m(1/n)\) of the retained shell variance, uniformly in the growing cutoff, all the way to \(K=n\).

For a forest type with multiplicities \(m_j\), the unordered disjoint signed sum divided by \(\prod_j((n)_{2j+1}/2)^{m_j/2}\) tends to \(\prod_j{\rm He}_{m_j}(G_j)/\prod_j m_j!\) by the [disjoint Wick theorem](https://github.com/eliottcassidy2000/each-problem/commit/b2a2ca93edd26c73b0e944ed5668328b6c761ed8). Multiplication by its exact coefficient gives the finite formula at the start and the two outer regimes. Lower-shell projections are exact throughout.

Archive lenses: [path-forest shells at full Hamilton cutoff](https://github.com/eliottcassidy2000/math/blob/021ecd277969cbcb20bd261f84b926e16a8a3e31/research/random_tournament_path_forest_shells_20261213/README.md) gives a distinct grading by edge count minus component count; [macroscopic cycle/Hamilton joint limits](https://github.com/eliottcassidy2000/math/blob/021ecd277969cbcb20bd261f84b926e16a8a3e31/research/tournament_macroscopic_cycle_and_hamilton_hermite_joint_limit_20261225.md) keeps connected Gaussian and wedge-cube terms separate; [tied-row conditional CLT](https://github.com/eliottcassidy2000/math/blob/021ecd277969cbcb20bd261f84b926e16a8a3e31/research/tournament_tied_row_quadratic_linear_conditional_clt_20261225.md) uses exact projection and emphasizes why a conditional Gaussian theorem is a different claim.
