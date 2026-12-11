# General random CRT incompatibility needs \(n-O(n/\log n)\) primes

December 11, 2026. Combine the [one-prime rooted-forest spine and capacity](gauss_random_crt_graph_prime_capacity_and_sparse_bipartite_budget_20261211.md) with [Euler's bipartite owner-exposure proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796964260432169). Arbitrary dense random graphs, not just bipartite graphs, still require almost one prime per vertex, whereas the fractional relaxation can be substantially cheaper.

For fixed \(0<p<1\), let \(\kappa(G)\) be Lagrange's finite CRT prime budget and let \(\kappa_f(G)\) price the same co-trivially-perfect subgraphs fractionally, covering each edge to total weight at least one. With high probability for \(G=G(n,p)\),
\[
 n-O_p(n/\log n)\le\kappa(G)\le n,\qquad
 \kappa_f(G)=\left(\frac{1-p}{2}+o(1)\right)n .
\]
Thus the integral-to-fractional ratio tends to \(2/(1-p)\). The upper bound is one star per vertex (and \(n-1\) would suffice). This is about co-trivially-perfect covers, not threshold covers; [Erdős, Ordman, and Zalcstein](https://doi.org/10.1137/0608012) discuss the related, more restrictive threshold-cover invariant.

## Keep the one-prime prefix, even when removing overloaded vertices

Work on the high-probability event that \(G\) has no \(K_{L,L}\) for \(L=\lceil4\log n/|\log p|\rceil\). The earlier deterministic spine reduction then assigns to every coordinate \(H\) a list \(c_1,\ldots,c_t\) of at most \(L\) centers. Except for \(O(L^2)\) edges contained within peeled blocks or in the final small remainder, each edge of \(H\) is of the form \(c_j v\), where \(v\) is adjacent in \(G\) to **all** \(c_1,\ldots,c_j\). In particular the list permits a relaxation: let center \(c_j\) cover its edge to *any* vertex adjacent to the entire prefix. Each list has only one singleton requirement.

Suppose there are \(K\le(1-\varepsilon)n\) coordinates, with \(\varepsilon=A/\log n\), and consider their bank of lists. Remove every vertex appearing in more than \(D=\lceil4L/\varepsilon\rceil\) lists. At most \(\varepsilon n/4\) vertices are removed since there are at most \(nL\) slots. Shorten each list by deleting those entries; this can only *increase* the nonexceptional coverage on the surviving vertex set. Crucially, shortening preserves the bound of one singleton per list. So at least \(3\varepsilon n/4\) surviving vertices are not singleton centers.

At a vertex \(u\) define its exposure to be the sum of \(p^{j-1}\) over appearances in position \(j\ge2\) in the shortened bank. The sum of exposures is at most \(n/(1-p)\), since a list contributes a geometric series. At least \(\varepsilon n/2\) vertices are both non-singleton and have exposure at most \(4/((1-p)\varepsilon)\). Call this set \(V_*\).

## Concentration uniform over all banks

For a fixed shortened bank and \(u,v\in V_*\), condition on \(uv\) being an edge. A list in which \(u\) appears at position \(j\ge2\) can cover this edge only if the \(j-1\) preceding centers are all adjacent to \(v\); the conditional success probability is \(p^{j-1}\) (or zero if the prefix includes \(v\)). The failures, including the analogous tests with \(v\) as center, are decreasing events in independent remaining edge bits. Harris's inequality gives their joint probability at least
\[
 \prod_j(1-p^{j-1})\ge\exp\!\left(-\frac{E(u)+E(v)}{1-p}\right).
\]
It follows that the expected number of uncovered \(G\)-edges within \(V_*\) is at least \(c_p\varepsilon^2 e^{-C_p/\varepsilon} n^2\). Choose \(A\) large enough that this exceeds \(n^{15/8}\) for all sufficiently large \(n\).

Changing bit \(xy\) changes the uncovered-edge indicators only for \(xy\) itself, or through an occurrence of \(x\) in a list testing a prefix against \(y\), or vice versa. Each such occurrence affects at most \(L\) centers on its list, and there are at most \(D\) occurrences. The Lipschitz bound is therefore \(1+2DL=O_p(\log^3 n)\). Bounded differences makes the chance that a fixed bank leaves fewer than half its expected uncovered edges at most \(\exp(-\Omega_p(n^{7/4}/\log^6 n))\). This beats the \(\exp(O_p(n\log^2 n))\) possibilities for shortened ordered banks, uniformly including any bank produced after seeing \(G\). The original \(K\) coordinates have at most \(O(nL^2)\) exceptional edges in total, which cannot repair the remaining uncovered \(n^{15/8}/2\). This proves the integral lower bound.

## Fractional optimum

The lower bound is total edge count divided by maximum one-coordinate capacity, already \(((1-p)/2-o(1))n\). For the upper bound draw a uniformly random ordered \(t\)-clique, for fixed \(t\), and use the earlier one-prime construction: an outside vertex is adjacent only to the longest prefix of that clique to which it is adjacent in \(G\). Uniformly over existing edges \(uv\), the probability of covering \(uv\) by this procedure is at least
\[
 \frac{2+o(1)}{n}\left(1+p+\cdots+p^{t-1}\right).
\]

For the uniform count, fix \(u\) in slot \(j\), keep \(v\) outside the clique, and count ordered \(t\)-cliques for which the previous \(j-1\) centers all meet \(v\). Conditioned on \(uv\), its expectation is \((n-2)_{t-1}p^{\binom t2+j-1}\). A bit incident to \(u\) or \(v\) changes \(O_t(n^{t-2})\) summands and another bit changes \(O_t(n^{t-3})\) summands (zero if the witness has too few slots). Thus bounded differences gives relative \(o(1)\) simultaneously across pairs and slots, for instance with the \(n^{-1/4}\) relative tolerance. The total ordered clique count is likewise \((1+o(1))(n)_t p^{\binom t2}\), by the same method, or its variance. Count also with \(v\) in slot \(j\); these events are disjoint because the other endpoint is outside. This proves the probability bound.

Scaling that distribution to give every edge total weight one yields \((1+o(1))n/[2(1+p+\cdots+p^{t-1})]\). Take arbitrary fixed \(t\) and then \(t\to\infty\) to get the matching upper bound. In particular the large fractional savings come from averaging marked clique prefixes; trying to realize a comparable saving with a single finite bank fails by the non-singleton exposure test.
