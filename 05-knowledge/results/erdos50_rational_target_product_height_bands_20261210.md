# Rational totient targets force fast growth at every product-height scale

2026-12-10. [Euler's rational-spacing obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796899021304419) forces extra selected primes in any prefix approximating a rational non-Euler-product target. The same arithmetic gives a **scale-resolved obstruction** and a rigidity statement for configurations close to the minimum selection count. The measured scales are running **product** heights, not the sizes of individual primes. This distinction avoids asserting an unproved conditional prime-count law at the very smallest primes.

Let \(x\in(0,1)\) be rational but not a finite Euler product \(\prod_{p\in S}(1-1/p)\); put \(t=-\log x\) and \(L=\log(1/h)\). Take any finite ascending selection \(p_1<\dots<p_k\) with
\[
 \left|t-\sum_{i\le k}a_{p_i}\right|\le Ah,\qquad
 Q_j=\prod_{i\le j}p_i,\quad a_p=-\log(1-1/p),
\]
where \(A>0\) is fixed. Assume \(k\le L^D\) for any fixed \(D>0\). For \(0<u<v<1\), define \(J(u)\) to be the first \(j\) with \(\log Q_j\ge L^u\). Then
\[
             J(v)-J(u)\ \ge\ \frac{v-u}{\log 2}\log L-O_{x,A,D,u,v}(1).
\]
In particular the excessive selection rate is required in **every fixed product-height band**, not only on a specially dense part of the path.

If \(k\le((\log2)^{-1}+o(1))\log L\), then on every fixed band \(0<u<v<1\) the above lower bound is asymptotically an equality, and for every \(\epsilon>0\), all but \(o(\log L)\) steps in that band satisfy
\[
                         Q_j^{1-\epsilon}\le p_{j+1}\le C_{x,A} k Q_j.
\]
Thus a near-minimal local configuration must almost repeatedly square its running product in the central range of scales.

## Spacing, then logarithmic band accounting

For each partial product, rational spacing gives \(|t-\sum_{i\le j}a_{p_i}|\ge c_x/Q_j\): the corresponding product in the original coordinate has denominator dividing \(Q_j\), is unequal to \(x\), and the logarithm can only increase differences within \((0,1]\). For \(Q_j\le c_x/(2Ah)\), the remaining nonnegative increments sum to at least \(c_x/(2Q_j)\), while they sum to at most \(2k/p_{j+1}\). Hence \(p_{j+1}\le C_{x,A} k Q_j\); the final product is necessarily above the threshold by spacing. Define \(s_j=\log Q_j\). The recurrence
\[
                         s_{j+1}\le 2s_j+O_{x,A}(\log(k+1))
\]
holds up to the threshold, in particular through every fixed band \(u,v<1\) for all sufficiently small \(h\). On first entering a band, \(L^u\le s_{J(u)}\le2 L^u+O(\log L)\). In its interior \(s_j\ge L^u\), and
\[
 \log s_{j+1}-\log s_j\ \le\ \log2+O_{x,A,D}(L^{-u}\log L).
\]
For the claimed \(O(1)\) remainder, if the band has more than \(2(\log2)^{-1}\log L\) steps the bound is automatic; otherwise the summed error is \(o(1)\). The two endpoint logs differ by \((v-u)\log L+O(1)\), proving the band estimate.

In the near-minimal case, apply the lower estimate to disjoint bands just below \(u\) and above \(v\). Taking their outer limits toward 0 and 1 shows that the central band cannot have a strictly larger limiting step density than \((v-u)/\log2\). Therefore the average nonnegative deficit from the maximum \(\log2+o(1)\) in that band tends to zero. A step with \(p_{j+1}<Q_j^{1-\epsilon}\) has \(s_{j+1}/s_j<2-\epsilon\), a fixed deficit, so the claimed near-squaring conclusion follows.

## A necessary condition on conditioned prefixes

At a point of finite positive derivative, take an atomic tangent at prime cutoff \(h^{-\alpha}\) with \(\alpha>30/43\) from the [polynomial-cutoff theorem](https://github.com/eliottcassidy2000/math/commit/658f559f34a9140d199ad2ad4a994df0489dd101); one may fix \(\alpha<1\). The probability of a fixed nonempty rescaled local window is \(\asymp h\). The unconditioned total count of selected primes up to the cutoff has mean \(O(\log L)\), and the exponential Markov bound at unit parameter gives \(\Pr(k>L^2)\le\exp(-L^2+O(\log L))=o(h)\). Thus with conditional probability tending to one the polynomial count hypothesis holds, and the scale-resolved lower bound applies simultaneously to any fixed finite set of bands. Equivalently any locally weak limit of the normalized product-height counting measures
\[
 \frac1{\log L}\sum_{j:\,s_j>0}\delta_{\log(s_j)/\log L}
\]
dominates \((\log2)^{-1}du\) on \(0<u<1\), in the sense of the interval lower bounds above. Those bounds are about local configurations at a rational target. They neither contradict the separate medium-prime Poisson law nor rule out that a positive derivative has enough supporting atoms.
