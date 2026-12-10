# Optimal positive-conductor allocation is a rainbow-forest problem

In the [repeated-axis binary coefficient setting](https://github.com/eliottcassidy2000/math/commit/5c0b0789d729f43e81ef8ad1803774d70994aab7), fix \(r\ge2\) axes with \(m_i\ge1\) distinct quadratic conductor primes on axis \(i\), all \(1\bmod8\). This note optimizes deterministic choices of those primes, rather than the earlier equal-bundle random threshold. The result is for the fully glued binary coefficient localization kernel, not a geometric Habiro repair square.

Write \(D=\binom r2\) and \(m_{(1)}\le\cdots\le m_{(r)}\) for the sorted counts. The **smallest attainable kernel dimension** for this allocation is exactly
\[
 \Delta=\max\left(0,\ \max_{2\le s\le r}
       \left[\binom s2+1-\sum_{i=1}^s m_{(i)}\right]\right).
\]
Moreover the optimum is attained with exactly \(D-\Delta\) nonsquare Legendre pairs across bundles, at most one per unordered axis pair. In particular, a zero kernel is possible with exactly \(D+1\) prime sites in total, and never with fewer in this all-positive setting.

## 1. Column spaces are the ranks of colored candidate graphs

Give a vertex to every prime site. For each axis pair \(ij\), color all complete bipartite edges between the two bundles by \(ij\). A minus Legendre bit on a cross-bundle pair adds the incidence vector of that site edge to the \(ij\) column of the local bivector matrix. Therefore for any set \(A\) of colors, the columns with colors in \(A\) have rank at most the graphic-matroid rank \(\rho(A)\) of the union of their candidate edges. If the axis graph with edges \(A\) has nontrivial components \(S_1,\ldots,S_k\), each candidate blow-up is connected, and
\[
                           \rho(A)=\sum_{\ell=1}^k
                                 \left(\sum_{i\in S_\ell}m_i-1\right).
\]
Columns outside \(A\) add at most \(D-|A|\), giving the upper bound \(D-\max_A(|A|-\rho(A))\).

The matching lower bound holds with one actual edge per used color, not merely as a linear combination of possibilities. Put \(\Delta'=\max_A(|A|-\rho(A))\). Add \(\Delta'\) dummy edges on disjoint vertex pairs and allow every color to use any dummy edge. They add \(\Delta'\) to the rank of the union of every nonempty color set. The independent representative criterion of [Rado](https://doi.org/10.1093/qmath/os-13.1.83) now gives a full transversal independent in the graphic matroid. Its real edges form a forest with at least \(D-\Delta'\) distinct colors. Use exactly these pairs as the nonsquare Legendre bits and all other pairs as squares. Successive CRT and Dirichlet produce primes \(1\bmod8\) with the chosen mutual symbols. The real-edge columns are independent in the site incidence matrix. In view of the upper bound they have exactly \(D-\Delta'\) colors. Fewer nonsquare pairs cannot attain this rank because each nonzero color column needs at least one pair.

## 2. The apparent subset optimization collapses to prefixes

For each axis component of a candidate maximizing set \(A\), complete the graph on that component to a clique; this increases \(|A|\) and leaves its contribution to \(\rho(A)\) unchanged. Combining cliques on \(s,t\ge2\) axes into one clique adds \(st\) colors and increases the graphic rank by only one. Thus a nonempty maximizer can be taken to be a single clique. For a clique of size \(s\), its deficiency is \(\binom s2+1-\sum_{i\in S}m_i\), largest on the \(s\) smallest bundles. The empty set supplies zero. This proves \(\Delta'=\Delta\).

Necessity of \(D+1\) sites for full detection follows from the full-axis prefix condition. To attain this bound, balance their allocation:
* If \(r=2k+1\), use \(k\) sites on every axis and one extra site on one axis. Any proper prefix of \(s\ge2\) axes has at least \(ks\ge\binom s2+1\) sites.
* If \(r=2k\), use \(k-1\) sites on \(k-1\) axes and \(k\) on the other \(k+1\) axes. For \(2\le s\le r-2\), the count is at least \(s(k-1)\ge\binom s2+1\); for \(s=r-1\), the count is \(D+1-k\ge\binom{r-1}2+1\). The whole allocation has exactly \(D+1\). This includes \(r=2\).

## 3. Explicit four-axis optimum

Use the bundles \((17),(41,353),(1009,2129),(4057,5657)\) in that order. All primes are \(1\bmod8\). The only nonsquare pairs are
\[
 (17,41),\ (17,1009),\ (17,4057),\
 (41,2129),\ (1009,5657),\ (353,4057).
\]
A modular-exponentiation check verifies the pattern. On the seven prime sites these edges form a tree with three two-edge arms; its six colors are precisely the six axis pairs. The localization kernel is zero with only seven sites. By contrast, the single-site-per-axis model on four axes leaves at least three invisible dimensions.

The same forest is a short combinatorial certificate of full detection; no dense rank or random search over arithmetic boards is needed once the prime signs have been prescribed.
