# Sieve the two short-factor coefficients, not just the fourth root

The [two-short-factor determinant gap](https://github.com/eliottcassidy2000/math/blob/e82f7454e76616ba800c8a6fbdd8d893d8293f36/research/erdos935-two-short-factors-determinant-gap.md) gives one candidate per ordered coefficient pair in a dyadic fourth-root shell. The [marked refinement](https://github.com/eliottcassidy2000/math/blob/36c7a073a776dfdc7646c05ffac9f263fa9ee010/research/erdos935-remainder-five-determinant-gap.md) identifies the coefficients as fixed exceptional factors times a squarefree marker to the 13th or 17th power. Sifting **the two markers together** saves a logarithm without a prime distribution result in moving coefficient fields.

For the threshold-12 fourth-anchor pack, with fixed bounded discard on the predecessor, the count up to \(X\) is
\[
 \begin{cases}
 O\big(X^{1/50}(\log X)^{-3/50}\big),&
 \text{if remainder 1 precedes the fourth power},\\[2pt]
 O\big(X^{1/58}(\log X)^{-15/58}\big),&
 \text{if remainder 5 precedes the fourth power}.
 \end{cases}
\]
This is still an upper bound for one marked integer-start family, not the all-start problem.

## A local obstruction on the coefficient pair

Write the anchor as \(W^4\), and the two short factors as
\[
  W-1=c a^{v}u^{12},\qquad W+1=c' b^{v}w^{12},\qquad v\in\{13,17\},
\]
where \(c,c'\) range over a fixed finite bank. This is the usual remainder decomposition: for an odd prime outside the exceptional support, the exponent in a short factor is the same as in the predecessor \(W^4-1\), and a nonzero remainder is carried by a squarefree \(a\) or \(b\) to the power \(v\). At exceptional primes (including 2 and all primes up to the fixed discard bound), absorb the residual exponent modulo 12 into \(c,c'\). Large powers left over are absorbed into \(u,w\).

For a prime \(p\nmid 6cc'\) put \(d_p=\gcd(12,p-1)\). If \(a=0\bmod p\), then \(c' b^v w^{12}=2\bmod p\), so \(b\) is nonzero and \(b^v\) lies in a specified coset of the twelfth powers. Because \(v\) is coprime to 12, the number of nonzero \(b\) in that coset is exactly \((p-1)/d_p\). The same applies to \(b=0\), with signed gap \(-2\) and with \(a\). Subtract the double-counted pair \((0,0)\). Thus the exact number of forbidden pairs from these two implications is
\[
 \rho(p)=2(p-1)(1-1/d_p)+1.
\]
Other local obstructions can only help. For \(p=1,5,7,11\bmod12\), the \(d_p\) values are \(12,4,6,2\), respectively. The average of \(2(1-1/d_p)\) is \(3/2\). By [Mertens in arithmetic progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), these forbidden classes have sieve dimension \(3/2\). Only the zero-marker rows and columns are used; no independence between the two polynomial values is assumed.

## Elementary accounting for the two-dimensional sieve

For \(1\le a,b\le Z\), let \(g(p)=\rho(p)/p^2\), extended multiplicatively on squarefree moduli supported on the allowed sieve primes. For such an \(m\), the number of pairs forbidden at every \(p\mid m\) is \(Z^2 g(m)+O(\rho(m)(Z/m+1))\) by CRT and counting each square residue cell. Sieve up to \(z=Z^{1/100}\) with Selberg weight length \(R=Z^{1/10}\). With \(h(p)=g(p)/(1-g(p))\) and \(G(R)=\sum_{d\le R}h(d)\) on squarefree supported \(d\), the upper bound is
\[
 Z^2/G(R) + O(ZR^4+R^6).
\]
Indeed the usual minimizing weights satisfy \(\lambda_1=1\), \(|\lambda_d|\le1\) and main quadratic form \(1/G(R)\). To see this directly, set \(y_m=\sum_{m\mid d}\lambda_d g(d)\); the quadratic form with kernel \(g([d,e])\) is \(\sum_m y_m^2/h(m)\). Minimize with \(\sum_m\mu(m)y_m=1\), giving \(y_m=\mu(m)h(m)/G(R)\). Inverting, the absolute weight is \(h(d)/g(d)\) times \(\sum_{s\le R/d,(s,d)=1}h(s)/G(R)\); it is at most one by multiplying the sum by \(\prod_{p\mid d}(1+h(p))\) and including all resulting \(es\le R\) in \(G(R)\). The crude error follows using \([d,e]\le R^2\), \(\rho(m)\le m^2\), and at most \(R^2\) pairs of weights.

The unrestricted \(h\)-weight picks each prime independently with probability \(g(p)\le2/p\). Its expected \(\log d\) is at most \((2+o(1))\log z\), so Markov's inequality keeps a fixed positive proportion of the full weight below \(R\). Hence \(1/G(R)\ll\prod_{p\le z}(1-g(p))\ll(\log Z)^{-3/2}\). The finitely many excluded primes change only constants.

## Balance the box with the convergent marker tails

In a dyadic shell \(W\asymp Y\) the determinant argument gives at most one \(W\) for each fixed \((c,c',a,b)\) at large \(Y\), uniformly in the coefficients. For \(a,b\le Z\) the box cost is \(O(Z^2/(\log Z)^{3/2})\). For either marker \(>Z\), count directly by its corresponding twelfth root; its tail costs \(O(Y^{1/12}Z^{1-v/12})\). Taking
\[
 Z=Y^{1/(12+v)}(\log Y)^{18/(12+v)}
\]
gives \(O(Y^{2/(12+v)}(\log Y)^{-(3/2)(v-12)/(12+v)})\). Sum shells and use \(Y\ll X^{1/4}\). The logarithm is obtained on the same two coefficient slots used by the determinant; it does not come from applying an unrelated root sieve after the fact.
