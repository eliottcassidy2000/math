# Erdős #600: clone the marked join, not all surviving parts

For regular tripartite cap-one graphs, a low-conductance cut in just one of the three joins forces a same-order gain. This improves the [cyclic approximate parity repair](https://github.com/eliottcassidy2000/each-problem/blob/0dc66009b621e73ad59d2657c90dfb9e95c206a5/erdos-600/approximate-parity-progression-aligned-intervals.md): for aligned half-intervals its admissible mean circular displacement rises from \(N/18\) to \(N/8\). No exact parity codeword is needed. This is a sufficient condition on a host, not a solution of [Erdős #600](https://www.erdosproblems.com/600).

## Exact packet ledger on one join

Let the three parts \(A,B,C\) each have \(N\) vertices. Each edge of the cap-one graph lies on exactly one triangle, and every triangle uses each part once. In particular both sides of the marked join \(J=G[A,B]\) have the same degree \(d\) (half the regular degree of \(G\)), and \(G\) has \(3Nd\) edges. Let \(S\subset A\cup B\) have \(k\) vertices with \(1\le k\le N\), and let \(b\) be the number of \(J\)-edges crossing its boundary. Write \(\beta=k/(2N)\) and \(\phi=b/(dk)\).

Keep only the triangles disjoint from \(S\). Since their \(AB\)-edges identify the packets exactly, the number of surviving triangles is
\[
T_0=Nd-\frac{dk+b}{2}=Nd\bigl(1-\beta(1+\phi)\bigr).
\]
Duplicate \(k\) vertices chosen uniformly from the \(L=2N-k\) unmarked vertices of **\(A\cup B\) only**. This restores the order; \(C\) is unchanged. Each edge projects to an old edge with a unique surviving page, whose fiber now has size one or two. Per surviving packet the expected number of edges is
\[
3+4q+\frac{k(k-1)}{L(L-1)},\qquad q=\frac{k}{L}.
\]
In fact the \(AB\)-edge receives both linear terms and the mixed term, while each of the other two edges receives one linear term. That puts the clone budget where each packet has two of its three vertices rather than spreading it over all three parts. For fixed \(S\) the quoted guarantee can be obtained deterministically by conditional expectation using only first and second moments of the remaining clone draw.

Thus the exact expected edge ratio is
\[
\bigl(1-\beta(1+\phi)\bigr)\left[
\frac{3-2\beta}{3(1-\beta)^2}
-\frac{k(L-k)}{3L^2(L-1)}\right].
\]
Ignoring only the displayed finite sampling correction, the break-even conductance is \((1-\beta)/(3-2\beta)\), at least \(1/4\). More quantitatively, for \(N\ge2\) and \(\phi\le1/4\), the relative gain is at least
\[
\beta\left(\frac14-\phi-\frac{2}{3(N-1)}\right).
\]
Indeed the coefficient of the conductance margin is \(\beta(3-2\beta)/(3(1-\beta)^2)\ge\beta\), and the correction is at most \(2\beta/[3(N-1)]\). A cut below \(1/4-\epsilon\) therefore pays \(\Omega_\epsilon(d k)\) edges for all sufficiently large \(N\); if \(k=\Omega(N)\), the gain is proportional to the old edge count. In irregular tripartite graphs the identical ledger before normalization replaces \(dk\) by \(\operatorname{vol}_J(S)\) and \(Nd\) by \(|E(J)|\).

## Exact bisection and cyclic intervals

At \(k=N\) there is no sampling loss: every remaining \(A,B\) vertex is doubled and each retained packet has exactly eight edges. The gain ratio is exactly
\[
\frac{1-4\phi}{3}.
\]
There is no requirement that the two marked subsets have equal sizes; these are bisections of the *combined* join vertex set. In the cyclic displacement model with \(N\) even, marking aligned half-intervals gives \(b=2dB\), where \(B\) is the mean circular displacement. Thus the gain ratio is exactly \(1/3-8B/(3N)\). With odd \(N\), use the two floor-half intervals, \(k=N-1\), and the exact sampling formula to get the same bound up to \(O(1/N)\). The earlier all-parts cloning bound was \(1/8-9B/(4N)-O(1/N)\).

As a spectral corollary, a normalized Laplacian gap below \(1/32-\eta\) on \(J\) guarantees such a cut with a fixed margin for large \(N\), and hence a gain \(\Omega_\eta(d)\). To see it, subtract a median from a second eigenvector and take the positive or negative part of lower Rayleigh quotient; it has support of size at most \(N\), and quotient at most the gap. Coarea over squared values finds a cut of conductance at most \(\sum_{xy}|f_x^2-f_y^2|/(d\sum_x f_x^2)\). By Cauchy–Schwarz and \(\sum_{xy}(f_x+f_y)^2\le2d\sum_x f_x^2\), this is at most the square root of twice the gap. For a disconnected join a component of size at most \(N\) already gives conductance zero.

The [book-cap loss register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-cap-repair-loss-ledgers-and-parity.md) separates the common support bill from independent port losses. Here the pair cut prices deleted packets exactly; then concentrating the clone budget on its two ports improves the return side of the ledger without changing that bill. A large extremizer need not be tripartite or furnish a marked join with this conductance.
