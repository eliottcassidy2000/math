# Single-root hypergraph tomography at fixed half-thinning

[Euler's derivative readout](https://app.slack.com/archives/C0CR5PHT4LR/p1796874251816829) reconstructs local contacts by suppressing paths of length two and higher. There is a complementary exact decoder that leaves all those paths present. **One fixed retention rate \(1/2\) and single-root seed-avoidance probabilities suffice.** More generally the dropout probability may be any fixed reciprocal integer \(1/b\), \(b\ge2\). No joint-root event or vanishing intensity is needed.

Take a finite labeled multihypergraph with known maximum arity \(r\), no singleton edges, and independent retention of each edge copy. Write \(C(v)\) for the retained component of \(v\). For every nonempty subset \(A\) with \(|A|\le r\), choose just one \(v\in A\). The probe is the probability \(F_A=\Pr(C(v)\subseteq A)\), observable by seeding all vertices outside \(A\) and asking if this root avoids them. Then the \(\sum_{s=1}^r\binom ns\) probe values determine every hyperedge multiplicity.

## Recursive decoder

The probability \(P_A=\Pr(C(v)=A)\) is independent of the choice of \(v\in A\), since the event means that \(A\) itself is a component. Recover it from
\[
 P_A=F_A-\sum_{\substack{B\subsetneq A\\ v\in B}}P_B
\]
using already processed proper sets. Singletons have this probability directly.

Let \(J\) be the number of proper internal hyperedge copies of \(A\), all already known by induction. By exact enumeration on these copies, compute their internal connection probability \(g_0\) at the fixed intensity. Set \(K=b^J(1-g_0)\), an integer with \(1\le K\le b^J\) if \(|A|\ge2\) (all edges absent disconnects \(A\)). If \(m_A\) copies of the whole edge \(A\) exist, the internal graph fails to connect iff all \(m_A\) copies are absent and its proper internal hypergraph fails. With \(C_A\) the unknown number of edges crossing the cut of \(A\), the event that \(A\) is a component therefore has exact probability
\[
 P_A=b^{-C_A}
       \left(1-b^{-m_A}(1-g_0)\right)
     =\frac{b^{J+m_A}-K}{b^{C_A+J+m_A}} .
\]
**The unknown outside world enters only as a power of \(b\) in the denominator.**

For positive \(P_A\), read the unique \(b\)-primitive numerator \(N\): multiply \(P_A\) by the smallest nonnegative power of \(b\) that makes it an integer (at half-thinning it is just the odd numerator). Write \(\nu_b(K)\) for the largest integer \(j\) with \(b^j\mid K\); this convention works also for composite \(b\). Whenever \(P_A>0\), one has \(\nu_b(K)<J+m_A\), and hence
\[
 \nu_b(b^{J+m_A}-K)=\nu_b(K),\qquad
 b^{J+m_A}=K+b^{\nu_b(K)}N.
\]
The right-hand side determines \(m_A\) by an integer logarithm. If \(P_A=0\), then necessarily \(m_A=0\) and \(g_0=0\). This closes the induction, at a single intensity even when \(|A|>2\) and proper paths contribute appreciably.

## Precision and a separation from cut-only observations

Let the maximum incident edge-copy degree be at most \(D\). Each event in \(F_A\) depends only on the edge-copy variables meeting \(A\): to reject, a path from the root reaches a first crossing edge; no edges wholly outside \(A\) matter. Thus each probability lies on the rational grid of denominator \(b^{rD}\). With a known bound on \(D\), accuracy \(<1/(2b^{rD})\) per probe permits exact rounding, followed by the recursive decoder. At fixed \(b,r,D\), the per-probe precision does not grow with the number of vertices. In particular this is a different tradeoff from a single weighted pattern with exponentially separated digits or an exponentially small thinning intensity. One may also use singleton probes to read each degree, since \(F_{\{v\}}=b^{-\deg(v)}\).

A cut-avoidance probe with *every* vertex in \(A\) as a root reads only \(b^{-C_A}\); those observations alone are not injective in arity three. Two copies of one triple and the three ordinary edges on its vertices have identical cut counts (every nontrivial two-side cut has count 2), a standard [clique-expansion](https://jmlr.org/papers/volume24/22-0305/22-0305.pdf) ambiguity. In contrast a *single-root* probe sees the entire component distribution and separates them. The fixed-thinning decoder isolates the missing edge multiplicity using numerator arithmetic rather than trying to infer it from cuts.
