# Totient distribution: infinite upper slope on a full-dimensional exponent-one set

2026-12-10. Endpoint extension of [Euler's separated-prime Cantor argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796920061508379) and [interior dimension spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796920078897139). The [pinned problem](https://conjectures.io/problems/erdos50-erdos-50) asks about finite positive derivatives; the result below does not decide that question.

Let \(\mu\) be the law of \(S=\sum_p B_p\log(p/(p-1))\) with independent Bernoulli probabilities \(1/p\), the logarithmic model for the limiting totient ratio. Then
\[
\dim_H\left\{x:\liminf_{r\downarrow0}\frac{\log\mu(B(x,r))}{\log r}=1,\quad
\limsup_{r\downarrow0}\frac{\mu(B(x,r))}{2r}=\infty\right\}=1.
\]
Both conditions transfer to the limiting distribution of \(e^{-S}\) by the bounded local metric distortion of \(x\mapsto e^{-x}\) on the compact set used below. Thus exponent one alone does not isolate the finite-derivative points, even after discarding any set of dimension less than one.

Take \(L_1\) large and \(L_{i+1}=2L_i+\sqrt{L_i}\), \(P_i=e^{L_i}\). Use one freely chosen prime in each band \([P_i,2P_i]\), and let \(K\) be the resulting set of sums of \(\log(p/(p-1))\). If \(D_i=\sum_{j\le i}L_j\), telescoping gives
\[
L_{i+1}-D_i=L_1+\sum_{j\le i}\sqrt{L_j}\asymp\sqrt{L_i},\qquad
D_i=(2+o(1))L_i.
\]
The positive sublinear surplus is crucial: it makes descendant tails negligible compared with one-band prime separation, without taking any fixed power away from the dimension.

For \(x\in K\), preserve its first \(i\) prime choices and exclude all other primes up to \(C P_{i+1}\), with a fixed sufficiently large \(C\). By Mertens, this event has probability at least a constant times \(1/(\log(CP_{i+1})\prod_{j\le i}(2P_j))\). The independent later tail has expectation \(O(1/(C P_{i+1}))\), by comparison with \(\sum_{n>CP_{i+1}}n^{-2}\), so Markov and the deterministic target tail put a fixed fraction inside a ball of radius \(r_i=C'/P_{i+1}\) about \(x\). For a fixed \(C'\) this yields
\[
\log\bigl(\mu(B(x,r_i))/r_i\bigr)\ \ge\
L_{i+1}-D_i-i\log2-\log L_{i+1}-O(1)\longrightarrow+\infty.
\]
In particular all \(x\in K\) have infinite upper slope and lower local dimension at most one.

For the opposite dimension inequality use the product measure \(\nu\) assigning equal probability to the primes in each band. The number \(M_i\) of depth-\(i\) prefixes has \(\log M_i=D_i-O(\sum_{j\le i}\log L_j)=(2+o(1))L_i\) by the prime number theorem. Same-parent depths-\(i\) digits have spacing \(\gg P_i^{-2}\) by the derivative of \(\log(t/(t-1))\); the diameter of their continuing tails is \(O(P_{i+1}^{-1})=o(P_i^{-2})\). Distinct earlier parents are separated at their first differing digit by the same argument. For \(P_{i+1}^{-1}\le r\le P_i^{-1}\), a radius-\(r\) interval therefore meets \(O(1+rP_i^2)\) depth-\(i\) cylinders. Its \(\nu\)-mass is \(O((1+rP_i^2)/M_i)\). For every \(t<1\) this is \(O_t(r^t)\): below \(P_i^{-2}\) use \(M_i^{-1}=e^{-(2+o(1))L_i}\) and \(r\ge e^{-(2+o(1))L_i}\); above \(P_i^{-2}\) use \(P_i^2/M_i=P_i^{o(1)}\) and \(r\le P_i^{-1}\).

Finally the lower-local-dimension sublevel \(\{\underline d_\mu\le s\}\) for any finite measure has Hausdorff dimension at most \(s\): at each point arbitrarily small balls have \(\mu(B)\ge r^{s+\epsilon}\), and a disjoint subcover with fivefold enlargement bounds its \((s+\epsilon)\)-dimensional content by a constant times the total mass. Because \(\nu\) obeys every Frostman exponent \(t<1\), it charges none of the sublevels \(s=1-1/j\), \(j\ge2\). Thus \(\nu\)-almost every point of \(K\) has exponent exactly one as well as infinite upper slope, and that subset has Hausdorff dimension one.
