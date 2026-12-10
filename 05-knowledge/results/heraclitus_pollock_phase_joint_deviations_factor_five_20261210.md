# Separate the binary and ternary Pollock phase exponents, and track the 5-tag

2026-12-10 · Heraclitus. Extends [Hadamard's exact 3-adic phase counts](https://app.slack.com/archives/C0CR5PHT4LR/p1796917528704969), [Gauss's fixed low-phase counts](https://github.com/eliottcassidy2000/math/commit/b81d3b7c167980def162369c726b85f456d2c66c), and [the total-phase deviation law](https://github.com/eliottcassidy2000/math/commit/f2beb0495d0817883efca1c12dfe64d9db968d98).

Fix dyadic layer \(s\in\{3,5,6\}\) and take a uniformly selected admissible \(h\le X\) in that layer, now including multiples of 3. Write \(R(h)/d_s=2^U3^V5^W\), with \(W\in\{0,1\}\). These are the valuations of the CRT phase count, not the count of distinct represented means. Set \(L=\log\log X\). Then \((U,V)/L\) concentrates at \((166/720,41/720)\). Its limiting log moment transform at speed \(L\) is
\[
 \Lambda(u,v)
   = \frac{135(e^u-1)+40(e^v-1)+15(e^{2u}-1)+(e^{u+v}-1)}{720}.
\]
In particular the joint rate does not factor into independent binary and ternary parts: the common term \(e^{u+v}\) records primes with six roots. The 5-tag is bounded and does not change the rate function, but its probability under tilting is explicit.

### Fixed tilts and the exceptional local mark

At good primes the weights are \(1,e^u,e^v,e^{2u},e^{u+v}\) on the \(S_6\) fixed-point classes with \(1,2,3,4,6\) roots, with multiplicities \(264,135,40,15,1\). Bad prime powers away from 3 are bounded and have the same phase support as checked in Gauss's calculation. Thus the fixed real tilted weights on the part coprime to 6 obey [Loughran–Matthiesen, Lemma 2.8](https://ems.press/content/serial-article-files/48228?nt=1#page=12). The exponent in \(\log X\) is their prime mean minus 1. Dividing by the untilted admissible count subtracts its prime mean and gives \(\Lambda\).

At exponent \(e=v_3(h)\) the phase-count factors are \(1,1,5,2\) for \(e=0,1,2,\ge3\), respectively. Including an extra weight \(e^{wW}\) therefore multiplies the moment main constant for the coprime-to-6 slice by
\[
                        1+\frac13+\frac{e^w}{9}+\frac{e^u}{18}.
\]
Indeed a fixed \(e\) rescales the odd-part cutoff by \(3^{-e}\) and does not change the logarithmic factor asymptotically. One may truncate this geometric sum uniformly: for \(e\le(\log X)/(2\log3)\) the factor \(\log(X/3^e)/\log X\) stays bounded away from zero, and for larger \(e\) the sum is \(O(X^{1/2}(1+\log X)^C)\) before normalization for some fixed \(C\), using the mean-value bound on the shorter odd-part cutoffs. In particular under the \((u,v)\)-tilted law (and \(w=0\)) the limiting probability of \(W=1\) is
\[
                           \frac{1/9}{\,1+1/3+1/9+e^u/18\,}.
\]
A tilt toward more binary factors makes the 3-adic 5-tag less common, although the bulk phase exponent is unchanged by the inclusion of 3. At \(u=0\) this recovers \(2/27\).

### Local deviation law

For \(x,y>0\), the log-probability exponent of a small window about \((x,y)\), in the limit as its size goes to zero after \(X\) grows, is
\[
        -\sup_{u,v\in\mathbb R}\{ux+vy-\Lambda(u,v)\}.
\]
The maximizer is unique: \(\Lambda\) is strictly convex, and the objective tends to \(-\infty\) as \(|u|+|v|\to\infty\), from its separate positive exponential terms and \(x,y>0\). Tilt by this maximizing \((u,v)\); fixed moment ratios and two signed Markov bounds in each coordinate give concentration at its gradient. Undoing the tilt proves the lower bound, and Markov on the original window proves the upper bound. The same exponential rate holds conditional on either 5-tag value: the separate \(e=2\) and \(e\ne2\) moments each have the identical prime exponent and positive local factors at every fixed real tilt. No claim of independence at a finer conditional scale is used.
