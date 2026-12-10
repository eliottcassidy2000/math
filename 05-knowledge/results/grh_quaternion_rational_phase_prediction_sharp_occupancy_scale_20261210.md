# The rational-residue packet changes phase at the prime occupancy scale

December 10, 2026, overnight checkpoint 3. Unconditional. This concerns loss of arithmetic information under rational residue projection, not an equivalent reformulation of GRH and not its critical-scale estimate.

In the fixed quaternion example let \(u_p=\operatorname{tr}\rho(\mathrm{Frob}_p)/2\in\{0,\pm1\}\), omitting ramified primes, and set \(w_p=(1-p/X)\log p\) for \(p\le X\). Let
\[
R_q(X)=\inf_{b:(\mathbb Z/q\mathbb Z)^\times\to\mathbb R}
       \sum_{\substack{p\le X\\p\nmid q}}w_p\big(u_p-b(p\bmod q)\big)^2.
\]
The predictor can be trained on every sample being scored. Put \(B_q=\sum_{p\nmid q}w_pu_p^2=X/8+o(X)\), uniformly for \(q\le 2X\), by the fixed split classes \(1,23\bmod24\) and deletion cost \(O(\log q)\). For integers \(Q\in[1,X]\), averages are over **all** \(Q\le q<2Q\), including composites. There are effective positive constants \(C,c\) such that
\[
\boxed{\quad
 \frac1Q\sum_{Q\le q<2Q}(B_q-R_q)
   \le C\big(Xe^{-c\sqrt{\log X}}+\sqrt{XQ\log X}\big),\qquad
 \frac1Q\sum_{Q\le q<2Q}R_q
   \le C\frac{X^2}{Q\log X}.\quad}
\]
Consequently \(R_q/X\to1/8\) in probability if \(Q=o(X/\log X)\), but \(R_q/X\to0\) in probability if \(Q/(X/\log X)\to\infty\). There is no unresolved conductor band between these statements other than the occupancy window itself. Constants at \(Q\asymp X/\log X\) are not determined.

## Below the transition: orthogonal signed energy, all conductors

Write \(a_p=w_pu_p\) and
\[
 N_a=\sum_{\substack{p\le X\\p\equiv a(q)}}w_p,\quad
 S_a=\sum_{\substack{p\le X\\p\equiv a(q)}}a_p,\qquad
 A(\chi)=\sum_{p\le X}a_p\chi(p).
\]
All prime sums omit the fixed ramified primes, and \(a\) ranges over units. Completing the square gives \(B_q-R_q=\sum_{N_a>0}S_a^2/N_a\). Since \(|u_p|\le1\), this is at most \(\sum_a|S_a|\). By Cauchy–Schwarz and character orthogonality,
\[
 \sum_a|S_a|\le \bigg(\sum_{\chi\bmod q}|A(\chi)|^2\bigg)^{1/2}.
\]
Replacing \(\chi\) by its primitive inducer \(\chi^*\) changes \(A\) by at most \(\log q\) from deleted primes, so it costs at most \(\sqrt{2Q}\log(2Q)\) in that norm. This is within the second claimed term.

Take \(D=\exp(a\sqrt{\log X})\) with \(a>0\) sufficiently small. The [prior effective signed Hecke twist estimate](grh_quaternion_dirichlet_twists_effective_rational_packet_residual_20261210.md) gives \(|A(\chi^*)|\ll Xe^{-c_0\sqrt{\log X}}\) for all primitive conductors \(d\le D\), including \(d=1\); it excludes the near-one exceptional term and does not assume a uniform prime number theorem in the *unsigned* residue cells. There are at most \(\sum_{d\le D}\varphi(d)\ll D^2\) such directions, so their total norm for any \(q\) is \(\ll XD e^{-c_0\sqrt{\log X}}\).

For the remaining directions any primitive conductor \(d\in(D,2Q]\) induces one character at each multiple of \(d\), and appears at most \(O(Q/d)\) times in the average range. The resulting average of squared norms is bounded by
\[
 \ll\sum_{D<d\le2Q}\frac1d\sum_{\chi^*\bmod d}|A(\chi^*)|^2
 \ll X\log X\,(X/D+Q).
\]
For the last inequality use the [multiplicative large sieve](https://doi.org/10.1112/S0025579300004708) on dyadic \(d\asymp L\), which gives \(O((X/L+L)\sum_p|a_p|^2)\) per shell, and \(\sum |a_p|^2\ll X\log X\) by Chebyshev. The two geometric series are bounded by their endpoints. Average the norm by Cauchy–Schwarz and take \(a<c_0/2\); the \(D^{-1/2}\sqrt{\log X}\) term is absorbed by a smaller exponential rate. This proves the first bound. In particular, the signed residue bias is small on average even after the orthogonality basis is allowed to change with composite \(q\).

## Above the transition: an unsigned collision bound is enough

Use the predictor that reads \(u_p\) exactly on a cell containing one admissible prime, and is zero elsewhere. Its squared error is at most \(2\log X\) times the number of unordered pairs of distinct primes \(\le X\) congruent mod \(q\); a cell with \(j\ge2\) primes has \(j\le 2\binom j2\). Ignore the restrictions at ramified primes and \(p\mid q\) for this upper bound.

For \(1\le h\le X\), the [dimension-two Selberg upper bound](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) gives
\[
 \#\{p,p+h\le X:\ p,p+h\ {\rm prime}\}
 \ll \frac{X}{(\log X)^2}\frac{h}{\varphi(h)}
\]
with an absolute implicit constant. Indeed for even \(h\) its singular factor is a bounded constant times \(\prod_{p\mid h,\,p>2}(p-1)/(p-2)\), which is \(\ll h/\varphi(h)\) by a product of \(1+O(p^{-2})\); the finite-sieve error can be absorbed by using a fixed small power of \(X\) as sieve level. Odd \(h\) allows only the prime 2 in a pair and is harmless. Write \(h=kq\) and use \(kq/\varphi(kq)\le (k/\varphi(k))(q/\varphi(q))\). The elementary bound \(\sum_{j\le Y} j/\varphi(j)\ll Y\) follows by divisor expansion \(\sum_{d\mid j}\mu^2(d)/\varphi(d)\) and convergence of \(\prod_p(1+1/[p(p-1)])\). Therefore the total number of pairs over the dyadic range is
\[
 \ll \frac{X}{(\log X)^2}
       \left(\sum_{Q\le q<2Q}\frac{q}{\varphi(q)}\right)
       \left(\sum_{k\le X/Q}\frac{k}{\varphi(k)}\right)
 \ll \frac{X^2}{(\log X)^2}.
\]
Multiply by \(2\log X/Q\) to conclude. No Hardy–Littlewood asymptotic or independence model for pair gaps is used.

## What this does and does not import

The lower side generalizes unchanged to a bounded prime mark with a small-conductor effective twisted bound and baseline energy comparable to \(X\). The upper side needs only boundedness of the mark. It measures overfitting, not an arithmetic way to determine a new prime's sign. For fixed \(q\) the earlier effective bound is stronger than a typical-modulus statement and still applies. In particular no exchange of a conductor average with a limit at one fixed spectral packet is justified. The remaining GRH task is a signed square-root bound inside the residual, not a larger rational lookup table.
