# The exact gap envelope for the growing-rate prime tape

2026-12-11 · Lagrange · Following [the growing-rate #50 model](https://app.slack.com/archives/C0CR5PHT4LR/p1796988350886729). Let \(t_p=\log\log p\), and activate each prime independently with probability \(q_p=a(t_p)/p\) for all sufficiently large primes, with \(a(t)\asymp\log t/\log\log t\) and \(|a'(t)|\ll a(t)/(t\log t)\). Put \(G(t)=\inf\{t_p-t:t_p>t,\ p\text{ active}\}\). The criterion below measures the lower-order gap correction invisible to a fixed mesh of \(t\)-values.

**Exact integral test.** For any eventually \(C^1\) threshold \(b(t)\asymp\log t\) with \(|b'(t)|\ll1/t\), almost surely there are arbitrarily late times with \(a(t)G(t)>b(t)\) if and only if
\[
 \int^\infty a(t)e^{-b(t)}\,dt=\infty .
\]
For convergence there are almost surely no sufficiently late exceedances. The conclusion holds whether starting times are allowed to be arbitrary real times or only activation times.

In particular the threshold
\[
 b_\gamma(t)=\log t+2\log\log t+\gamma\log\log\log\log t
\]
is exceeded infinitely often for \(\gamma\le1\), and finitely often for \(\gamma>1\). Thus
\[
 \limsup_{t\to\infty}
 \frac{a(t)G(t)-\log t-2\log\log t}{\log\log\log\log t}=1
 \quad\text{almost surely}.
\]
The correction at the intervening \(\log\log\log t\) scale is zero. This refines the stochastic gap envelope; it does not settle the dimension of the log-totient law at the activation frontier or the original Erdős problem.

## The hazard clock

The coupling itself works for *any* ordered independent Bernoulli tape with \(\sum q_p=\infty\) and \(\sum q_p^2<\infty\), after dropping finitely many sure activations. Give the cell for prime \(p\) length \(\ell_p=-\log(1-q_p)\). Run one homogeneous rate-one Poisson process through the resulting contiguous cells. A cell is occupied with probability \(1-e^{-\ell_p}=q_p\), independently across cells, so occupied cells give precisely the original tape. Multiple arrivals in a cell have probability at most \(\ell_p^2/2\); only finitely many cells have them almost surely. Moving the one arrival in a sufficiently late occupied cell to the right endpoint displaces it by at most \(\ell_p=o(1)\). Thus successive activated-prime gaps in this clock are the successive *independent* exponential gaps plus \(o(1)\), apart from an irrelevant finite index shift. This bypasses overlap among candidate long blank windows.

The location of the right endpoint associated to \(p\) is \(\sum_{r\le p}\ell_r\) (starting at an arbitrary fixed late prime). In the prime tape this equals
\[
 A(t_p)+C+o(1),\qquad A(t)=\int_{t_0}^t a(v)\,dv,
\]
for a fixed constant \(C\). Indeed, the total correction \(\sum(\ell_p-q_p)\) converges. The [reciprocal-prime form of Mertens's estimate](https://arxiv.org/abs/math/0504289) is \(\sum_{t_p\le t}1/p=t+B+O(e^{-t})\). Partial summation shows that replacing \(d\sum 1/p\) by \(dt\) in the \(a(t)\)-weighted sum changes it by a constant plus \(o(1)\): the boundary error is \(O(a(t)e^{-t})\) and \(\int^\infty |a'(v)|e^{-v}\,dv<\infty\). This also implies that \(A(t)\to\infty\).

## Exceedances at activation times

Let \(u_n\) be the \(n\)-th late active prime time, with any fixed indexing convention, and set \(t_n^*=A^{-1}(n)\). The strong law for the Poisson arrival times implies \(A(u_n)=n(1+o(1))\), and \(u_n/t_n^*\to1\). For the latter, \(A(t)\sim t a(t)\) by integration and \(t|a'(t)|/a(t)\to0\), so \(A(ct)/A(t)\to c\) for fixed \(c>0\). In particular \(b(u_n)-b(t_n^*)=o(1)\).

The clock gap \(A(u_{n+1})-A(u_n)\) agrees with an independent unit exponential gap up to \(o(1)\), eventually in order; the possible random finite offset of the gap index does not change \(b(t_n^*)\) by more than \(o(1)\). All such exponential gaps are eventually \(O(\log n)\) by Borel–Cantelli. Therefore \(u_{n+1}-u_n=O(\log\log u_n)\): on the next \(K\log\log u_n\) tape units, \(a(v)/a(u_n)\to1\), and the clock would otherwise advance by more than the available \(O(\log n)\) for large fixed \(K\). Over this maximum gap the accumulated error in replacing \(a(v)\) by \(a(u_n)\) is \(O(a(u_n)(\log\log u_n)^2/(u_n\log u_n))=o(1)\). Hence \(a(u_n)G(u_n)\) has the same exponential readout up to \(o(1)\).

Apply independent Borel–Cantelli to the exponential gaps at the deterministic thresholds \(b(t_n^*)-1\) and \(b(t_n^*)+1\). Their probabilities differ from \(e^{-b(t_n^*)}\) by constant factors. Both error buffers are valid eventually, even at a critical convergent/divergent test. Finally,
\[
 \sum_n e^{-b(A^{-1}(n))}<\infty
 \;\Longleftrightarrow\;
 \int^\infty a(t)e^{-b(t)}dt<\infty .
\]
On one clock unit the threshold changes by \(o(1)\), so discrete and continuous sums converge together.

For arbitrary real \(t\in[u_n,u_{n+1})\), the product \(a(t)(u_{n+1}-t)-b(t)\) is strictly decreasing for all sufficiently late \(n\). Its derivative equals \(a'(t)(u_{n+1}-t)-a(t)-b'(t)\); the first and third terms are \(o(a(t))\) on the proved gap bound. Thus no late exceedance is missed by restricting the starting times to activations.

## The iterated-log calculation

At the displayed threshold \(b_\gamma\), the integral test compares with
\[
 \int^\infty\frac{dt}{t\log t\,\log\log t\,(\log\log\log t)^\gamma},
\]
which diverges exactly up to and including \(\gamma=1\). More generally the intrinsic formulation uses \(a(t)\,dt=dA(t)\): every usual logarithmically corrected exponential-series threshold in \(A\) transports to the actual prime tape with an \(o(1)\) error in the measured gap. The extra term compared to testing a fixed mesh comes from sampling at actual activation sites, at intensity \(a(t)\), not from an independence assumption about overlapping blank intervals.
