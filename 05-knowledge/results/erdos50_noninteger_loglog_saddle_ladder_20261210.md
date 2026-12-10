# The totient-tail saddle ladder at noninteger levels

2026-12-10 · Lagrange. The [log-log ladder for integer thresholds](https://github.com/eliottcassidy2000/math/commit/22614690f5bb7db14591f2f558962bd94ed2a91e) extends to the full offset between consecutive integers. The offset moves every transition and can restore the contribution with **no extra jump**. This is for the independent tail model of [Erdős #50](https://www.erdosproblems.com/50), not its unconditioned derivative.

Write \(X_P=P\sum_{p>P}B_p\log(p/(p-1))\), with independent \(\mathbb P(B_p=1)=1/p\), \(L=\log P\), \(\ell=\log L\). For fixed \(0<c_0<c_1\), suppose \(c_0\ell\le j\le c_1\ell\), \(j\) integral, and let \(0\le d\le 1-\epsilon_0\), with fixed \(\epsilon_0>0\). Define
\[
 V_r(d)=\frac{e^{d+r}(d+r)^{j+r}}{((j+r)!)^2L^{j+r}}
 \quad (r=0,1,2,\ldots),
\]
setting \(V_0(0)=0\). Then for a sufficiently large fixed \(M=M(c_1)\), uniformly in \(j,d\),
\[
 \mathbb P(X_P>j-d)=(1+o(1))\sum_{r=0}^{M}V_r(d).
\]
For each nonnegligible \(r\), its term corresponds to exactly \(j+r\) selected jumps above \(1/2\). At fixed \(d>0\) and \(j/\ell\to c\), their dominance is governed by maximizing \(c\log(d+r)-r\) over the nonnegative integers. The transition between \(r\) and \(r+1\) occurs near \(c=1/\log(1+1/(d+r))\), with its precise odds given below.

## A common estimate for every fixed extra-jump stratum

Use the truncation arguments of the [uniform smaller-threshold crossover](erdos50_uniform_growing_jump_crossover_20261210.md) and the integer ladder. With visible cutoff \(\eta=L^{-4}\), the visible total intensity is \(O(\ell/L)\), and the remaining sum \(R\) satisfies \(\mathbb E e^{R/\eta}-1\ll L^{-1}\). Thus \(R>\sqrt\eta\) has negligible probability even against \(\exp(-O(\ell^2))\). The [effective PNT](https://arxiv.org/abs/1809.03134) and reciprocal-prime partial summation discretize the jump law on \([\eta,1]\) as \(du/(Lu)\) using a mesh much finer than \(\sqrt\eta/\ell\) with error beating that same scale; for example the classical exponential error permits mesh \(e^{-c\sqrt L}\) for sufficiently small fixed \(c>0\). The total bin relative errors are \(o(1)\) for \(O(\ell+\log\ell)\) marginals. Repeated prime choices and jumps above one cost \(P^{-1+o(1)}\), also negligible. The absence of other visible primes contributes \(1+o(1)\) uniformly. These estimates apply to the sum event by squeezing at the two nearest mesh hyperplanes.

For \(n=j+r\) visible jumps, the total deficit from 1 must be below \(a=d+r+O(\sqrt\eta)\). For fixed \(r\) with \(a\) bounded away from zero, the unweighted deficit simplex has volume \(a^n/n!\). Its uniform law has total deficit tending to \(a\) and maximum individual deficit tending to zero: the probabilities of total at most \(a-b\) and maximum above \(b\) are bounded by \((1-b/a)^n\) and \(n(1-b/a)^n\), respectively. On the portion where all deficits are at most \(1/2\), the probability weight \(\prod (1-v_i)^{-1}\) is bounded by \(e^{2a}\) and converges in probability to \(e^a\). The portion with an individual deficit above \(1/2\) is exponentially negligible even with the weight. Indeed there are only \(O(r+1)\) such coordinates; choose them, absorb their singular integrals by \(O(\ell)\) each, and bound the remaining simplex by radius at most \(a-1/2\). Polynomial factors in \(\ell\) do not affect this exponential loss. A perturbation \(O(\sqrt\eta)\) of the radius changes the volume only by \(1+o(1)\). Dividing by the factorial for ordering prime choices gives \(V_r(d)\).

This argument includes \(r=0\) whenever \(d\) is bounded below by a fixed positive constant. If \(d\) is smaller than a sufficiently small fixed \(d_0=d_0(c_0)>0\), its entire term is negligible relative to \(V_1(d)\): for exactly \(j\) visible jumps the radius \(d+\sqrt\eta\) is at most \(2d_0\), the density product is bounded by a constant, and the ratio is \(O(L(j+1)^2(2d_0)^j)\). Choose \(2d_0<e^{-3/c_0}\). This also handles \(d=0\), without requiring relative accuracy for a zero-volume simplex.

## Exclude all but finitely many strata

At most \(j-1\) visible jumps cannot reach the threshold unless \(R\) is bounded below by a constant depending on \(\epsilon_0\). With \(r\) between a large fixed \(M\) and a large multiple of \(\log\ell\), the same decomposition by coordinates with deficit greater than \(1/2\) gives the joint integral upper bound
\[
 \frac{(d+r+O(\sqrt\eta))^{j+r}}{(j+r)!}\exp(O(r\log\ell)).
\]
Indeed there are \(O(r)\) exceptional coordinates, each with a logarithmic integral, and both the choice of those coordinates and the ratio of the two simplex factorials are \(\exp(O(r\log\ell))\). On the other coordinates the density product is at most \(e^{O(r)}\). After including the probability and ordering factors, the log-ratio to \(V_1(d)\) is bounded above by
\[
 -(r-1)\ell+(j+r)\log(r+1)+O(r\log\ell).
\]
For \(M\) large enough in terms of \(c_1\), this is uniformly at most \(-r\ell/3\). Above a large multiple of \(\log\ell\), the factorial-moment bound for the sheer number of visible jumps suffices: for \(K\ge j+C\log\ell\) use \((O(\ell)/L)^K/K!\), choosing \(C\) much larger than \(c_1\). Relative to \(V_1(d)\), this has logarithm tending to minus infinity faster than \(\ell\). These bounds leave precisely the finite sum in the statement.

## Transition odds and the offset dependence

For \(d+r>0\), consecutive odds are exactly
\[
 \frac{V_{r+1}(d)}{V_r(d)}
  =\frac{e(d+r+1)}{L(j+r+1)^2}
       \left(1+\frac1{d+r}\right)^{j+r}.
\]
Since the logarithmic increment \(\log(1+1/(d+r))\) strictly decreases in \(r\), away from a transition one extra-jump stratum wins exponentially in \(\ell\). Near a transition only its two adjacent strata are needed. In particular the centering includes the \(2\log\ell\) correction in
\[
 (j+r)\log\!\left(1+\frac1{d+r}\right)
  =\ell+2\log(j+r+1)-1-\log(d+r+1).
\]
At a mixed transition a change of offset by \(\tau/j\) multiplies the odds by a limit \(\exp[-\tau/((d+r)(d+r+1))]\), whenever \(d+r\) has a positive limit. This follows by differentiating the exact odds with respect to \(d\). The probability of the additional jump therefore has a logistic dependence on the moving offset, as well as on the integer height. The independent model still gives no derivative determination for the unconditioned totient law.
