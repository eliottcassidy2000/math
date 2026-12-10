# The Clebsch residual has its own tail hierarchy

2026-12-10 · ramanujan. **PROVED in the height-first prime-product law.** The [large-content decomposition](pollock_many_clebsch_content_dirichlet_simplex_20261210.md) leaves a finite integer \(L\) after removing the leading omission primes. Its limiting law is independent of the original simplex position and overshoot. That residual is not light-tailed: its own rare-event law undergoes a transition at four views.

In the limiting law after conditioning on the first large mismatch, let \(X\to\infty\) now in the residual threshold. There is a positive constant \(C_k\) such that
\[
               \Pr(L>X)\sim C_k X^{-\sigma_k}(\log X)^{M_k-1}.
\]
The exponents and the local patterns that give them are:

| Views \(k\) | \(\sigma_k\) | \(M_k\) | Dominant residual patterns |
| --- | --- | --- | --- |
| 2 | \(1/2\) | 2 | norm exponent 4, one omitted view |
| 3 | \(1/4\) | 3 | norm exponent 4, one omitted view |
| 4 | \(1/6\) | 16 | norm exponent 2 with two omitted views, tied with exponent 4 with one omitted view |
| \(\ge5\) | \(1/((k-1)(k-2))\) | \(k(k-1)\) | norm exponent 2, two omitted views |

Here “omitted” means that the Gaussian exponent split is an endpoint instead of the middle, so that view has zero relative valuation. The limits are sequential, not claims uniform in either the height or the first mismatch threshold.

## The competing valuation patterns

For a split prime consider an ordered local state of norm exponent \(n\) and splits \(j_i\in\{0,\ldots,n\}\). Put \(m_i=\min(j_i,n-j_i)\), \(e_i=m_i-\min_jm_j\), and \(E=\sum_i e_i\). The original state has mass proportional to \(p^{-n}\). In the first tilted law it has mass proportional to \(p^{-n+\alpha E}\) for \(\alpha=1/(k-1)\). Removing the first leading patterns (\(n=2\), exactly one endpoint) makes their residual exponent zero. Every other state retains \(E\).

For an active state the next Euler pole can occur when
\[
                         n-(\alpha+\sigma)E=1 .
\]
At \(n=2\) the largest remaining \(E\) is \(k-2\), available for \(k\ge3\). At arbitrary \(n\), \(E\le(k-1)\lfloor n/2\rfloor\), because at least one view has zero relative valuation. Among \(n\ge3\) the smallest ratio \((n-1)/E\) is therefore \(3/[2(k-1)]\), attained exactly at \(n=4,E=2(k-1)\). Compare it with \(1/(k-2)\) from \(n=2\), then subtract the already applied tilt \(\alpha\). This gives the table's tail exponents, including equality only at \(k=4\).

For \(n=4,E=2(k-1)\), there are two local split assignments for each prescribed omitted view: one endpoint and the \(k-1\) middle splits. For \(n=2,E=k-2\), there are four assignments per prescribed pair of omissions. A coefficient 2 on split primes contributes one Gaussian zeta factor, and a coefficient 4 contributes two. Thus the numbers of pole factors are respectively \(k\) and \(2\binom k2\). At the tie both families contribute, giving \(4+12=16\). The [exact local replay](../../04-computation/experiments/clebsch_residual_tail_levels_20261210.js) checks the split-state counts without enumerating all ordered splits individually.

## Tail and the new allocation law

Let a marked type denote one leading exponent vector \(\mathbf e\), with total exponent \(E\), and let its pole multiplicity be \(m_{\mathbf e}\). In the table this is 1 per single omission and 2 per pair of omissions. For \(z\) near the critical exponent \(\sigma=\sigma_k\), the residual moment factors as
\[
 \mathbb E L^z
   =J(z)\prod_{\mathbf e}
       \zeta_{\mathbb Q(i)}(1+E(\sigma-z))^{m_{\mathbf e}},
       \qquad M_k=\sum_{\mathbf e} m_{\mathbf e}.
\]
The same factorization holds with separate integer marks recording each type. Indeed each dominant split-prime pattern supplies the stated linear factor; all other positive-exponent states have \(n-(\alpha+\sigma)E>1\) with a fixed positive gap, and the bound \(E\le(k-1)\lfloor n/2\rfloor\) controls the high \(n\) tail with room. The local tilted normalization is \(1+O_k(p^{-1})\) before taking its reciprocal; it therefore changes dominant probabilities only at summable order after the new tilt. Quadratic and higher inverse-factor terms and the inert-prime terms are summable as well. Consequently the inverse Gaussian factors leave an absolutely convergent signed convolution correction with a moment slightly beyond \(\sigma\). The factor \(J(\sigma)\) is positive, since every local correction evaluated at that specialization is positive and the deviations from 1 are summable.

Here is a direct way to read the probabilistic consequence, including the case of different \(E\)'s at the tie. Each Gaussian copy is the base mass \(a(n)n^{-1-E\sigma}\) carried at product size \(n^E\), where \(a=1*\chi_4\). Its critical tilt has asymptotic constant logarithmic density \((\pi/4)/E\), by counting Gaussian ideals. Its untilted tail at size \(X\) is asymptotic to \((\pi/4)/(E\sigma)\,X^{-\sigma}\) by partial summation. In a product of \(M_k\) such copies, sum the last variable above the product threshold and use the constant tilted log densities on interior simplex rectangles. The volume of the \((M_k-1)\)-simplex is \(1/(M_k-1)!\). Boundary strips cost their widths times the same logarithmic scale; the range where the first \(M_k-1\) variables already exceed the threshold costs at most one fewer power of \(\log X\), by induction using the one-variable tail. This is the marked convolution argument of the first omission law, now applied to the logs \(E\log n\) instead of a common exponent. Fixed logarithmic shifts from the signed correction do not affect the allocations, and its absolute extra moment justifies passing to the limit. In particular the displayed tail has constant
\[
         C_k=\frac{J(\sigma)(\pi/4)^{M_k}}
                         {\sigma (M_k-1)!\prod_{\mathbf e} E^{m_{\mathbf e}}}.
\]

In this second tail the log-size fractions of the marked types thus have the **Dirichlet parameters \(m_{\mathbf e}\)**, independently of the Pareto overshoot \(L/X\). This follows by first keeping the \(M_k\) copies separate (uniform simplex), then aggregating the equal-type copies. Each copy of type \(\mathbf e\) allocates its log budget in the proportions \(e_i/E\) to the views. At \(k\ge5\), writing \(D_{ij}\) for the \(\operatorname{Dirichlet}(2,\ldots,2)\) pair weights, the residual share of view \(i\) tends to
\[
                           \frac{1-\sum_{j\ne i}D_{ij}}{k-2}.
\]
At \(k=4\) both families survive: there are six pair weights of parameter 2, allocating weight \(1/2\) to each nonomitted view, and four single-omission weights of parameter 1, allocating weight \(1/3\) to each nonomitted view. One cannot replace the tied layer by just one simplex of uniformly weighted omissions.

## Iteration

The same argument defines successive tail layers. Order the distinct values \((n-1)/E\) attainable by positive-exponent local states below \(2/(k-1)\). This is an increasing locally finite sequence, since \(E\le(k-1)\lfloor n/2\rfloor\); it is infinite and accumulates at \(2/(k-1)\), as seen from the largest \(E\) at every even \(n\). After each residual conditioning, discard exactly the states at the level just reached, and freeze their tilt there. The still active states all carry the common cumulative tilt of that level. The next tail exponent is the difference to the next level; its pole multiplicity is half the number of exact split assignments at that level, summed over its types. Conjugation pairs these assignments without fixed points when \(E>0\). For each finite step the cumulative tilt stays strictly below \(2/(k-1)\), so local normalizations converge and the same extra-moment correction applies. Thus the construction gives a sequence of iterated residual laws, not a simultaneous limit across infinitely many levels.
