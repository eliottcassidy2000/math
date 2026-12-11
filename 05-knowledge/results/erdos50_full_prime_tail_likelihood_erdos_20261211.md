# The full prime-tail likelihood at a hypothetical positive totient derivative

**PROVED, necessary condition.** This strengthens the [unmarked bounded-tuple seam](erdos50_unmarked_derivative_rare_prime_seam_erdos_20261211.md) to the entire prime-tail configuration, including prescribed zeroes over arbitrarily long ranges. It does not exclude such a derivative or solve [Erdős #50](https://www.erdosproblems.com/50).

Let \(Z=\sum_p a_p B_p\), \(a_p=-\log(1-1/p)\), with independent \(B_p\) of mean \(1/p\). Suppose the distribution function of \(Z\) has finite positive derivative \(\lambda\) at \(t\). For \(M\to\infty\) write \(L=\log M\) and let
\[
 \omega_M=\sup_{0<|v|\le 2/\sqrt M}
       \frac{|\Pr(Z\le t+v)-\Pr(Z\le t)-\lambda v|}{|v|}.
\]
Take \(1\le A_M\le L^{1/4}\) with \(A_M\omega_M\to0\), and any cutoff \(Y\ge M/(LA_M)\). Write \(Z=H_Y+T_Y\) for the independent prefix and tail, with \(W=MT_Y\). Fix a bounded interval \(I\) of positive length and let \(E_M=\{M(Z-t)\in I\}\). Then:

1. The conditional law of the entire vector \((B_p)_{p>Y}\) given \(E_M\) goes to its unconditional product law in total variation. Its likelihood ratio is \(1+o(1)\) **uniformly on every bounded set of values of \(W\)**.
2. Fix any \(K<\infty\). Prescribe any pattern of zeros and ones on any finite subset of primes \(p>Y\), with the prescribed ones' total weight \(\sum M a_p\le K\). Uniformly over these patterns, including patterns with arbitrarily tiny probability, the conditional probability is \(1+o(1)\) times its exact product probability. In particular this is uniform for the event that *every* prime in \((Y,R]\) is absent, for arbitrary finite \(R\ge Y\).

There is a sharper rate at \(Y\ge M\) when the landing window is smoothed. Let \(\psi\ge0\) be a compactly supported Lipschitz function with positive integral. Tilt the probability law by \(\psi(M(Z-t))\) and normalize. If \(G_M\) is the resulting likelihood ratio on the tail relative to its original law, then, for every fixed integer \(r\ge1\),
\[
             \mathbb E_{\rm original}|G_M-1|^r=o(1/\log M).
\]
In particular this is a uniform, soft-window \(o(1/\log M)\) bound on the bias of *any* tail event, not just on fixed selections.

## Sharp windows: the complete likelihood

By independence, the exact likelihood for a tail configuration of weight \(w\) is
\[
 g_M(w)=\frac{\Pr\{M(H_Y-t)\in I-w\}}{\Pr(E_M)}.
\]
The denominator is \((\lambda|I|+o(1))/M\). The [finite-prefix tangent below \(M/\log M\)](https://github.com/eliottcassidy2000/math/commit/060a6f2e702d903ff2c7a0ae19f8e5d614c60193) gives \(g_M(w)\to1\) uniformly for \(w\) in any fixed compact interval. To pass from compactly supported Lipschitz tests to intervals, squeeze their endpoints and then use the continuity of Lebesgue measure. Uniformity under compact shifts follows by a finite mesh of endpoints and monotonicity.

For the rest of the likelihood, positivity of the tail and \(W\to0\) in probability give
\[
  \Pr(H_Y\in J)\Pr(W\le1)\le \Pr(Z\in J+[0,1/M])
\]
for any interval \(J\). For \(0\le w\le\sqrt M\), subtract the two distribution-function expansions at the ends of this enlarged interval. This gives \(g_M(w)\ll_I 1+\omega_M(1+w)\) for large \(M\). At all \(w\ge0\) one has the weaker \(g_M(w)\ll_I1+w\), by enclosing the shifted window in a ball about \(t\), and using total mass one if it is outside the derivative neighborhood. Endpoints can be treated by half-open intervals or the atomlessness of the full law.

For completeness the independent tail satisfies \(W\to0\) in probability, \(\mathbb E W=O(A_M)\), and \(\mathbb E W^2=O(L^{3/2})\). Indeed selected primes in \((Y,M]\) have total probability \(O(\log\log M/L)\) by dyadic prime counting, and the expected scaled tail from \(p>M\) is \(O(1/L)\). The first moment is \(O(M/(Y\log Y))\), and the second is bounded by its square plus \(O(M^2/(Y^2\log Y))\). The bound \(A_M\le L^{1/4}\) gives the stated second moment. These are true also for every subtail, uniformly by stochastic domination.

On bounded \(W\), the compact estimate identifies the likelihood. On \(\eta<W\le\sqrt M\) the bound for the expectation of the likelihood is \(O(\Pr(W>\eta)+\omega_M(1+\mathbb E W))=o(1)\) for fixed \(\eta>0\). Above \(\sqrt M\), the rough estimate and the second moment give \(O(L^{3/2}/\sqrt M)=o(1)\). This proves total variation convergence. More generally, conditioned on any specified pattern, write the new scaled tail as \(w_0+W_{\rm remaining}\). The residual is still independent and stochastically dominated by \(W\). For \(0\le w_0\le K\) the same estimates hold uniformly, using compact convergence up to \(K+\eta\) and a threshold \(\sqrt M-K\) for the residual. The expectation of \(g_M\) under each pattern is therefore \(1+o(1)\). Multiplying by the exact product probability proves the relative statement.

## Soft windows: no first-order reweighting

Put \(m_M(w)=M\,\mathbb E\psi(M(H_Y-t)+w)\); the soft likelihood is \(m_M(W)/\mathbb E m_M(W)\). The preceding tangent gives \(m_M(w)\to\lambda\int\psi\) uniformly on compacts. The same domination gives \(m_M(w)\ll1+w\) globally. For \(0\le w\le1\), the supports of the two tests stay in a fixed bounded rescaled interval of prefix mass \(O(1/M)\), so \(|m_M(w)-m_M(0)|\ll w\) by Lipschitz continuity.

When \(Y\ge M\), every fixed positive integer moment of \(W\) is \(O_r(1/L)\): expand a moment by equal-prime blocks and use \(\sum_{p>Y}(M a_p)^j/p=O_j(1/L)\) for each positive integer \(j\), from dyadic prime bounds. Also \(\mathbb E[W1_{W\le\eta}]\ll \eta/L\) for fixed \(0<\eta\le1\), because on that event only primes with jump at most \(\eta\) can contribute. For \(w\le\eta\), use the Lipschitz estimate to bound the expected \(r\)-th power difference by \(O(\eta^r/L)\). On \(\eta<W\le K\), compact convergence gives \(o(1/L)\) for fixed \(\eta,K\), since \(\Pr(W>\eta)\ll1/(\eta L)\). Above \(K>1\), the growth bound and moment of order \(r+1\) give \(O_r(1/(KL))\). Send first \(M\), then \(K\), then \(\eta^{-1}\) to infinity. This proves \(\mathbb E|m_M(W)-m_M(0)|^r=o(1/L)\). The \(r=1\) case permits replacing \(m_M(0)\) by \(\mathbb E m_M(W)\); the limit of that normalizer is positive.

In particular a proof of positive derivatives cannot have a non-product limiting bias in these tail observations at such a point. The unresolved issue is instead whether the finite prefix atoms can sustain the required translated local windows.

## Finite Bayes replay

The following enumerates true finite totient products in ratio coordinates (equivalent to log intervals under the monotone transformation). It verifies the exact prefix-mixture identity against direct enumeration for 90 positive-mass windows and all three-way prescriptions (unspecified, zero, one) on the tail coordinates: 6,319 positive joint cases and 215 zero cases. The asymptotics above are analytic, not inferred from this replay.

~~~python
from itertools import product
from math import prod
P=[2,3,5,7,11,13,17,19]
D=prod(P)
def states(ps):
    return [(v,prod(1 if x else p-1 for p,x in zip(ps,v)),
               prod(p-1 if x else p for p,x in zip(ps,v)))
            for v in product((0,1),repeat=len(ps))]
A=states(P)
windows=positive=zero=0
for k in range(3,8):
    B,C=states(P[:k]),states(P[k:])
    for l in range(1,20):
        hit=lambda u: l*D<24*u<=(l+3)*D
        g={v:sum(w for _,w,y in B if hit(y*z)) for v,_,z in C}
        if not sum(w*g[v] for v,w,_ in C):
            continue
        windows+=1
        for t in product((-1,0,1),repeat=len(P)-k):
            ok=lambda v: all(x<0 or x==y for x,y in zip(t,v))
            direct=sum(w for v,w,z in A if ok(v[k:]) and hit(z))
            assert direct==sum(w*g[v] for v,w,_ in C if ok(v))
            positive+=direct>0
            zero+=direct==0
assert (windows,positive,zero)==(90,6319,215)
~~~
