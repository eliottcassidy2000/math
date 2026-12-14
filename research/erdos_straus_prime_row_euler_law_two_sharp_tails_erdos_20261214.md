# Both endpoints of the prime-row numerator-density law

Let \(Z=e^{-\gamma}\prod_p(1+p^{-1}+\cdots+p^{-V_p})\) be the [limiting density law over prime target rows](https://github.com/eliottcassidy2000/math/blob/a376f7387b88e0b1a7d392c9fa2dc53c233bc4ba/research/erdos_straus_prime_row_numerator_density_singular_euler_law_erdos_20261214.md), with independent \(\Pr(V_p\ge j)=1/\phi(p^j)\). Put \(z_0=3e^{-\gamma}/2\) and \(C_2=\prod_{p>2}(1-(p-1)^{-2})\). Then the two tails obey
\[
 \Pr(Z>t)=\exp\{-e^t(1+O(1/t))\},\qquad
 \Pr\{Z\le z_0 e^\epsilon\}\sim \frac{e^{-\gamma} C_2}{\log(1/\epsilon)}
 \quad(\epsilon\downarrow0).
\]
The first concerns \(t\to\infty\). This is a law for attainable numerator densities when sampling prime target rows; it is not an input-prime result.

The double-exponential scale is the analogue of [Weingartner's tails for \(\sigma(n)/n\) and \(n/\phi(n)\)](https://arxiv.org/abs/1011.4262). Here the random exponents come from **shifted prime rows**, including the forced 2-adic layer. The endpoint \(C_2\) is the usual twin-prime Euler product constant, but its appearance uses only independent local exclusions and makes no claim about twin primes.

## Upper tail: a common prime budget for the moments and the construction

Let \(P(u)=\prod_{p\le u}(1-1/p)^{-1}\). Use \(\vartheta(u)=u+O(u/\log^2u)\) and \(e^{-\gamma}P(u)=\log u+O(1/\log^2u)\); the latter follows from the classical prime-number-theorem error by partial summation in the [quantitative Mertens argument](https://math.colgate.edu/~integers/graham17/graham17.pdf). Write \(u=e^t\), \(r=u\log u\). For \(p\le u\), the moment of the local factor is at most \(1+(p-1)^{-1}(1-1/p)^{-r}\). Hence its logarithm is at most
\[
 r\log(1-1/p)^{-1}-\log(p-1)+\log\!\bigl(1+(p-1)(1-1/p)^r\bigr).
\]
The last term is at most \(\log 2\) since \(p e^{-r/p}\le1\) when \(p\le u\). Summing the \(\log(p-1)\) terms gives \(\vartheta(u)+O(\log\log u)\). The total remainder is \(O(\pi(u))=O(u/\log u)\).

For \(p>u\), the logarithm is at most \((p-1)^{-1}(\exp(r/(p-1))-1)\). For \(u<p\le2u\) this is \(O(1)\) per prime, giving \(O(u/\log u)\). Beyond \(2u\), use \(\exp(v)-1\le v\exp(v)\) and \(r/(p-1)\le(\tfrac12+o(1))\log u\); summing even over integers gives \(O(u^{0.6}\log u)\). Thus the exponential-moment bound is
\[
 \log\Pr(Z>t)
 \le r\log\!\left(\frac{e^{-\gamma}P(u)}{t}\right)-\vartheta(u)+O(u/\log u)
 =-u+O(u/t).
\]

For the reverse bound take \(u=\exp(t+C/t)\) for any sufficiently large fixed \(C\), and require \(V_p\ge j_p=\lfloor\log_p(u\log u)\rfloor\) for every \(p\le u\). Each local factor then reaches its fully saturated value with relative loss at most \(1/(u\log u)\). Their total logarithmic loss is \(O(1/\log^2u)\), costing only \(O(1/\log u)\) on the scale of \(Z\), so this event gives \(Z>t\). Its negative log probability is \(\sum_{p\le u}\log\phi(p^{j_p})=\vartheta(u)+O(\sqrt{u\log u}\log(u\log u)+\log\log u)\): only primes at most \(\sqrt{u\log u}\) have exponent above one. The cost is \(e^t(1+O(1/t))\), as claimed. Deep valuations are needed only at the small primes in the lower construction.

## Lower endpoint: one fixed dyadic layer and a prime gap

For sufficiently small \(\epsilon\), the event in question forces \(V_2=1\): \(V_2\ge2\) already multiplies \(z_0\) by at least \(7/6\). Also \(V_p\ge1\) at any odd \(p<1/(e^\epsilon-1)\) violates the endpoint bound. Therefore the upper bound is the probability of \(V_2=1\) and no active odd prime through a cutoff asymptotic to \(1/\epsilon\).

For the lower bound impose \(V_2=1\) and \(V_p=0\) for all odd \(p\le1/\epsilon\). The remaining independent logarithmic tail has expectation \(O\!\left(\sum_{p>1/\epsilon}p^{-2}\right)=O(\epsilon/\log(1/\epsilon))\) by Chebyshev and partial summation. By Markov it is at most \(\epsilon\) with probability \(1-o(1)\). Both cutoffs give the same asymptotic since
\[
 \Pr(V_2=1)\prod_{2<p\le y}\Pr(V_p=0)
 =\frac12\prod_{2<p\le y}(1-1/p)\prod_{2<p\le y}(1-(p-1)^{-2})
 \sim \frac{C_2e^{-\gamma}}{\log y}.
\]
So despite zero-dimensional concentration, the immediate lower endpoint has a logarithmic mass law. The [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) motivates keeping the genuine dyadic layer and not replacing it by a generic prime-divisibility probability.
