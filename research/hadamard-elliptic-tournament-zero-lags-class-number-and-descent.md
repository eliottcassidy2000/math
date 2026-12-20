# Centered zero lags count a class number and descend to the prime field

The [lag-correlation identity](https://github.com/eliottcassidy2000/math/blob/0fa2e7d84a26491a3d8b926d532ff658737e7a53/research/fermat-elliptic-tournament-lag-correlation.md) and [Euclid's lag fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/d2b90f3604f846cd739678657181945ac271032a/abstract-concepts/elliptic-tournament-centered-zero-lag-fibers.md) can be expressed entirely in terms of one quadratic class number. In the Paley-tournament case \(q=p^f\equiv3\bmod4\) with smooth lags \(h\ne0,\pm1\), the number of centered zero lags is
\[
 \begin{cases}
 4h_{\mathbb Q(\sqrt{-p})},&p\equiv7\bmod8,\\
 0,&p\equiv3\bmod8.
 \end{cases}
\]
Moreover over **every odd extension** all the zero lags belong to the prime field, and they are exactly the zero lags already present there. This is a local point-count statement, not a BSD assertion.

Write \(E_\lambda:y^2=x(x-1)(x-\lambda)\) with \(\lambda=1-h^{-2}\). Centered zero is precisely trace zero. There is always some nonzero rational two-torsion point with a rational half: \((1,0)\) has one since \(1-\lambda\) is square. This uses the usual elementary doubling criterion for a split cubic (the differences from the other two roots must be squares). Thus 8 divides the point count. If \(q\equiv3\bmod8\), trace zero is impossible.

For the odd extension assertion, trace zero makes the Legendre parameter supersingular. The rationality statement recalled in [Auer–Top, Section 3](https://arxiv.org/abs/math/0106273) places every supersingular Legendre parameter in \(\mathbb F_{p^2}\). The intersection with \(\mathbb F_{p^f}\) for odd \(f\) is \(\mathbb F_p\). A nonzero element of \(\mathbb F_p\) gains no square roots in an odd extension, so the lag also descends. Conversely a base-field trace-zero curve has opposite Frobenius eigenvalues and hence trace zero over every odd extension. For \(p>3\), supersingularity over \(\mathbb F_p\) gives trace zero since the trace is divisible by \(p\) and bounded by \(2\sqrt p<p\).

For \(p\equiv7\bmod8\), [Auer–Top, Proposition 3.2](https://pure.rug.nl/ws/portalfiles/portal/14410242/2002JNumberThAuer.pdf#page=7) counts \(3h_{\mathbb Q(\sqrt{-p})}\) rational supersingular Legendre parameters. The special \(j=1728\) fiber has parameters \(-1,2,1/2\) and contributes four lags because exactly two of their \(1-\lambda\) are squares. The \(j=0\) fiber cannot contribute parameters: any rational root of \(\lambda^2-\lambda+1\) has order six and is nonsquare when \(p\equiv3\bmod4\); also \(1-\lambda=1/\lambda\) is nonsquare. But trace zero makes the point count a multiple of 8, and for a split cubic of that order some nonzero two-torsion point must halve. The point \((0,0)\) cannot halve because \(-1\) is nonsquare. The other two can halve only if \(1-\lambda\) or \(\lambda\), respectively, is square. So both nonsquare is impossible.

Each other fiber has six parameters. If \(u=\chi(\lambda)\), \(v=\chi(1-\lambda)\), the six signs of \(1-\lambda'\) in the fiber are \(u,v,-uv\), each twice. Not both \(u,v\) are negative by the same halving argument. So exactly four parameters lift, each to two lags. The count is therefore \(4+8(3h_{\mathbb Q(\sqrt{-p})}-3)/6=4h_{\mathbb Q(\sqrt{-p})}\). This identifies what the marked covariance count retains after forgetting the individual lag.
