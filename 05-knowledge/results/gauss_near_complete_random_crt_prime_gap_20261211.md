# Near-complete random CRT graphs still need almost one prime per vertex

December 11, 2026. This extends the [fixed-density general-graph CRT theorem](gauss_random_general_crt_integral_fractional_prime_budget_20261211.md) using [Euler's near-complete bipartite refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796964441434159). The exposure charge for a rooted-forest **prefix** has a different sum from the exposure charge for a biclique group.

Let \(p=1-q\), \(q\to0\), and \(q\log n\to\infty\). For \(G(n,p)\), with high probability the ordinary and fractional prime budgets satisfy
\[
 n-O\!\left(\frac{n}{q\log n}\right)\le\kappa(G)\le n,\qquad
 \kappa_f(G)\sim \frac{q n}{2}.
\]
The ratio is therefore asymptotic to \(2/q\), compared with \(1/(eq)\) in Euler's balanced bipartite theorem. One prime has capacity \((1+o(1))n/q\). The range condition excludes truly near-complete graphs with extremely few nonedges.

## Logarithmic exposure of one forest prefix

Put \(a=-\log p\). At position \(j\ge2\) of a shortened prefix, the conditional failure probability for covering an incident edge is \(1-p^{j-1}\). Charge this position by its exact negative log. One list contributes at most
\[
 B(p)=\sum_{\ell\ge1}-\log(1-p^\ell)
     =\sum_{r\ge1}\frac{1}{r(e^{ar}-1)}
     \le\frac{\pi^2}{6a}\le\frac{\pi^2}{6q}.
\]
Moreover \(qB(p)\to\pi^2/6\) by dominated convergence. The older bound that first replaces failure logs by a constant times success probabilities loses another factor \(1/q\).

## Integral obstruction

Take \(L=\lceil4\log n/a\rceil\) and \(\varepsilon=A/(q\log n)\) for a sufficiently large absolute \(A\). With high probability there is no \(K_{L,L}\) by the same first moment as before. Each coordinate thus reduces to one ordered list of fewer than \(L\) centers and \(O(L^2)\) exceptional edges. With at most \((1-\varepsilon)n\) lists, delete vertices belonging to more than \(D=\lceil4L/\varepsilon\rceil\) lists, shorten the lists, and allow every possible surviving prefix edge. At least \(3\varepsilon n/4\) surviving vertices have no singleton list. The total log exposure is at most \(nB(p)\), so at least \(\varepsilon n/2\) of the non-singleton vertices have log exposure \(O(1/(q\varepsilon))\).

Condition on such a pair being an edge. All prefix failures are decreasing in the other bits; conditional Harris gives a joint failure probability at least the exponential of minus the two summed log exposures. The expected uncovered count for any one fixed bank is therefore at least \(c\varepsilon^2 n^2 \exp[-C/(q\varepsilon)]\). For a large enough \(A\), this exceeds \(n^{15/8}\) eventually. Bounded differences has sensitivity at most \(1+2DL\), still polylogarithmic because \(q\gg1/\log n\). Its lower-tail bound beats the \(\exp(O(nL\log n))\) banks. The \(O(nL^2)\) exceptional edges cannot repair the missing \(n^{15/8}/2\). This proves the integral estimate, including the shortening step that retains only one singleton per list.

## Fractional certificate with growing clique prefixes

Uniformly for \(j\le L\), the common-neighbor bound is \(np^j+O(\sqrt{nL\log n})\). Summed over the forest spine, the error is \(o(n)\) and the main bound is \(\sum_{j=1}^L np^j\le np/q\). Thus the total edge count divided by capacity gives \(\kappa_f\ge(1-o(1))qn/2\).

For the reverse inequality one cannot fix the clique length as \(q\to0\). With \(M=(q\log n)^{1/4}\to\infty\), take \(t=\lceil M/q\rceil=o(\log n)\). Then \(qt^2=o(\log n)\) and \(p^t=o(1)\). For each existing edge \(uv\), for each slot \(j\), count ordered \(t\)-cliques with \(u\) in slot \(j\), \(v\) outside, and \(v\) joined to every preceding center. Conditional on \(uv\) the expectation is \((n-2)_{t-1}p^{\binom t2+j-1}=n^{t-1-o(1)}\). The change on any one bit incident to \(u\) or \(v\) is at most \(O(t^2 n^{t-2})\); otherwise it is \(O(t^2 n^{t-3})\). The sum of squared sensitivities is \(O(t^4 n^{2t-3})\), giving simultaneous \(1+o(1)\) relative accuracy by bounded differences, even over all pairs and slots. The total ordered clique count has the analogous relative estimate with expectation \((n)_t p^{\binom t2}\).

Thus a uniform ordered clique prefix coordinate covers each existing edge with probability at least \((2-o(1))(1-p^t)/(nq)\), by either endpoint being the center while the other is outside the clique. Scaling this distribution is a fractional cover of weight \((1+o(1))qn/2\). Its weight times the overall edge count lower bound implies one coordinate has \((1-o(1))n/q\) edges, matching the spine upper bound. This fractional certificate chooses one length \(t\) and weights actual finite rooted-forest encodings; it does not assume independent events within a selected clique.
