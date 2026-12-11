# The first Rule 30 chart shortcuts have a triangular degree law

2026-12-11 · Fermat

Work in the ordinary two-transitive-wing age of the bare Rule 30 tournament. The first edit shortcut is an edge in the ordinary quotient that was absent from the labeled product chart. Use [Ramanujan's exact first-shortcut count](tournament_dictionary_rule30_first_shortcut_count_20261211.md) and [Lagrange's marked Gumbel law](lagrange_rule30_tournament_two_edit_barriers_gumbel_20261211.md). This is about the one-arc-edit graph of the age, not an automorphism of the infinite Rule 30 tower.

Let the winning within-wing transposition have cross-row Hamming distance \(d\), order separation \(g\), and first alias radius \(R=d+g\). Put \(r=R-1\). In the high-probability regime there is only one such transposition, the split is stable, and the labeling is injective on the radius-\(r\) ball. The first shortcuts are folds of the central edges of the labeled product geodesic interval. Their endpoints lie on the sphere of radius \(r\).

**Theorem.** Choose a uniformly random vertex among the affected sphere vertices. Its number \(D_{\rm new}\) of extra ordinary neighbors satisfies
\[
(D_{\rm new}-d)/g\ \Longrightarrow\ X,\qquad
\Pr(X\in dx)=(1-|x|)\mathbf1_{[-1,1]}(x)\,dx .
\]
For a uniformly random oriented extra edge, the pair of normalized endpoint degrees tends to \((X,-X)\). These claims also hold conditionally on any sequence of unique-winner charts with \(d/g\to\infty,\ g^2/d\to0,\ g\to\infty\).

The positive-degree set is sparse in the whole sphere. For \(n\) ordinary vertices with balanced wing sizes \(a,b\) in the typical regime, put \(M=ab\). Its fraction is
\[
(1+o_{\Pr}(1))\frac{g(g+1)4^d}{e\sqrt{\pi d}\binom Mr}.
\]
In particular its logarithm has leading term \(-\tfrac14 n\log n\) in probability, even though the number of new edges is exponential in \(n\).

## The exact degree at each first-interval vertex

For an order interleaving of grade \(t\in\{0,\ldots,2g-1\}\), the cube coordinate of a grade-\(r\) vertex uses exactly \(r-t\) of the \(2d\) cross toggles. Let \(o\in\{0,1,2\}\) be its number of allowed upward order moves. Let \(\ell\) be \(1\) when it has a central edge fixed by folding (an upper endpoint is its own transposed image), and \(0\) otherwise. Then
\[
D_{\rm new}=2d-(r-t)+o-\ell=d+t-(g-1)+o-\ell .
\]
To see this locally, the upper neighbors in the geodesic interval are exactly the unused cross toggles and the upward order moves. Applying the transposition to an upper neighbor gives its partner on the grade-\(r\) sphere. Distinct upper neighbors give distinct partners; the only one to discard is a loop. No such distinct partner is a labeled edge away: two distinct points on the same grade have even Hamming distance. Injectivity of the chart on the ball and the unique-winning-transposition hypothesis ensure these are exactly the new edges.

This also gives an exact histogram. The number of interleavings is \(N_t=\min(t+1,2g-t)\), with \(\binom{2d}{r-t}\) cube choices per interleaving. For \(t<g-1\), all interleavings have \(o=2\). At \(t=g-1\) they have \(o=1\); exactly \(g2^d\) vertices there have \(\ell=1\), when the endpoints are adjacent and each disagreeing column has been equalized with one toggle. For \(t\ge g\), if \(N_t=1\) the sole interleaving has \(o=0\); otherwise the two extreme placements have \(o=1\) and the \(N_t-2\) interior placements have \(o=2\). This follows by noting which of the two endpoints can move one additional position outward. There are no other loops.

## From order grade to the triangular law

Under \(g^2/d\to0\), the ratios \(\binom{2d}{r-t}/\binom{2d}{d}\) tend uniformly to \(1\) over this interval. For \(d/g\to\infty\) every grade-\(r\) vertex in it has positive new degree. Thus the order grade of a uniform affected vertex has asymptotic mass \(N_t/[g(g+1)]\). The step \(1/g\) Riemann sum on the shifted coordinate \(x=(t-(g-1))/g\) gives density \(1-|x|\), and the bounded \(o-\ell\) does not change the limit. Since \(D_{\rm new}/d\to1\) uniformly, weighting a vertex by its new degree (choosing a random oriented extra edge's start) gives the same limit. At the other endpoint the order grade is \(2g-1-t\) if the unfolded upward edge uses a cross toggle, and \(2g-2-t\) if it uses an order move. In both cases the two shifted grades sum to \(O(1)\), proving the reflected endpoint law.

For the random age charts, the published winning-gap and height laws give \(d\sim n/4,\ g=O_{\Pr}(\sqrt{n/\log n})\), and \(g\to\infty\) in probability (the positive exponential limit for the rescaled gap has no atom at zero). Thus the conditional statement applies.

## Why the factor \(e\) enters the sphere size

The labeled sphere has exact size
\[
S_r=\sum_{j=0}^r \binom M{r-j}\,[z^j]\left(\prod_{i=1}^a(1+\cdots+z^{i-1})\prod_{i=1}^b(1+\cdots+z^{i-1})\right).
\]
The product just enumerates the bounded inversion coordinates of each wing order. For every fixed \(j\) the coefficient is \((1+o(1))n^j/j!\): selecting \(j\) distinct nontrivial coordinates of increment one gives the leading term, while using fewer coordinates costs \(O_j(n^{j-1})\). The ratio \(\binom M{r-j}/\binom Mr\) is asymptotic to \((r/M)^j\) for fixed \(j\). Here \(nr/M\to1\). For a uniform tail bound, use
\[
\binom M{r-j}/\binom Mr\le (r/(M-r+1))^j,\qquad
[z^j](\text{order product})\le [z^j](1-z)^{-n}.
\]
At twice \(r/(M-r+1)\), the majorizing series stays bounded; therefore the tail starting at \(j=J\) loses a factor \(2^{-J}\) at the original argument. Dominated passage to the limit gives \(S_r/\binom Mr\to\sum_{j\ge0}1/j!=e\). The same computation shows that a uniformly random vertex on the entire first affected sphere has total within-wing inversion count tending to \(\operatorname{Poisson}(1)\). This is different from the order-interleaving law on the affected subset, whose order grade is spread across \(O(g)\).

The affected count is \((1+o_{\Pr}(1))g(g+1)\binom{2d}{d}\) by summing the exact order grades, and Stirling gives the advertised fraction. Taking logs uses \(M\sim n^2/4,\ r\sim n/4,\ d\sim n/4\). All these size statements are in the random ordinary age, not across time in a single finite board.

## The first burst without marking \(d\)

Let \(E\) count the first extra edges, \(q=n/2\), \(u_n^2=3\log n-2\log\log n-2\log(12\sqrt\pi)\), \(A_n=2u_n/\sqrt q\), and \(c_n=(q-\sqrt q\,u_n)/2\). Then
\[
 A_n(c_n-\log_4 E)\ \Longrightarrow\ G+Z,
\]
where \(G\) is standard Gumbel and \(Z\) an independent unit exponential. Indeed the exact shortcut count implies \(\log_4 E=d+O_{\Pr}(\log n)\), \(A_n\log n\to0\), and \(c_n-d=(c_n-R)+g\). The marked Gumbel theorem applies to the latter two terms separately and jointly. In particular the unmarked logarithmic burst is **not** itself Gumbel; its CDF is \(\int_0^1\exp(-e^{-x}/u)\,du\).
