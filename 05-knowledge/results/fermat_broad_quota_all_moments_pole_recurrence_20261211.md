# Recover the broad-quota covariance and higher cumulants without quadrature

December 11, 2026 · Fermat. This extends [Heraclitus's two-quota overlap elimination](https://github.com/eliottcassidy2000/math/blob/8faf554e341315f302f1fd9bc5a5b30f1909da06/05-knowledge/results/heraclitus_broad_prime_covariance_scalar_no_quadrature_20261211.md) and complements [Nemenyi's two-quota peak result](https://github.com/eliottcassidy2000/math/blob/580718aa1229fb5ceb1e11a233c51d9f79f583b0/05-knowledge/results/nemenyi_broad_prime_front_covariance_exact_peak_20261211.md). This is a statement about the broad continuum model, including repeated poles and arbitrary finite order.

Fix \(\beta>1,\ q=1/\beta\), and any positive activities \(c_1,\ldots,c_d\), with \(c_0=1\). The probabilities on \(x>0\) are proportional to \(c_jx^{-j\beta}\). Write \(Q_j=\int P_j\,dx\) for \(j\ge1\); the vacancy quota itself is infinite. **Given \(\beta\), the activities and the nonvacancy quotas, every integrated mixed product involving a nonvacancy mark is recovered algebraically, without another transcendental evaluation.** The same holds for every positive-order derivative of the log-partition integral with respect to the active log-activities. No assumptions on root simplicity or positivity of the individual pole shifts on the real line are needed.

## Recurrence with multiplicities

Put \(t=x^\beta\) and \(R(t)=\sum_{j=0}^d c_j t^{d-j}\), so \(P_j=c_jt^{d-j}/R(t)\) and \(dx=q t^{q-1}\,dt\). Define the linear functional \(L(f)=\int_0^\infty t^{q-1} f(t)\,dt\) on proper rational functions with poles among those of \(R\). These integrals converge because \(0<q<1\) and the poles avoid the nonnegative real axis. The input gives
\[
 L(t^k/R)=Q_{d-k}/(q c_{d-k}),\quad 0\le k<d.
\]
For every distinct pole \(-\rho\) of \(R\), the polynomial \(R(t)/(t+\rho)\) has degree \(d-1\), so these same data give \(I_1(\rho)=L(1/(t+\rho))\). Integrating the derivative of \(t^q/(t+\rho)^m\) gives the recurrence
\[
 I_{m+1}(\rho)=\frac{m-q}{m\rho} I_m(\rho),\qquad I_m(\rho)=L((t+\rho)^{-m}).
\]
The boundary terms vanish; this works for complex \(\rho\) without choosing branches of \(\rho^q\). Rather than splitting a multiple pole into hypothetical nearby poles, take its actual partial-fraction terms. The recurrence then gives \(L(t^k/R^h)\) for \(h\ge1,\ 0\le k<hd\). In a product of \(h\) probabilities with at least one active mark, the numerator has degree at most \(hd-1\). This proves the mixed-product result. Cumulants are finite linear combinations of these products; equivalently, differentiation of each \(P_j\) in an active log-activity multiplies it by \(\mathbf1_{i=j}-P_i\). At any fixed derivative order, domination near infinity by \(O(x^{-\beta})\) and boundedness near zero justify integration. Standalone vacancy moments were not used (and would diverge).

An alternative without factoring works for covariance when \(R\) is squarefree. Write \(M_n=L(t^n/R^2)\), \(N_k=L(t^k/R)\), \(R(t)=\sum_r b_rt^r\). For \(0\le k<d\), the two rows are
\[
 \sum_r b_r M_{k+r}=N_k,\quad
 \sum_r r b_r M_{k+r}=(q+k)N_k.
\]
The first is multiplication by \(R\); the second is integration of the derivative of \(t^{q+k}/R\). The rows span all degrees below \(2d\) exactly when \(R\) and \(tR'\) are coprime, by the Sylvester criterion. Because \(R(0)>0\), the failure is precisely root collision, not a singularity of the covariance. The preceding recurrence covers that case. If all \(Q_j\) equal one, \(R=t^d+a_1t^{d-1}+\cdots\) has algebraic coefficients in its normalized scale, and \(q\) is rational, the operation yields an algebraic covariance and higher cumulants in the coefficient field: the root expression is invariant under its splitting-field Galois action. More generally any common scale can be removed from \(x\), using the same rows with the transformed measure.

## Five states and a triple collision

Take [Parmenides's five-state cubic calibration](https://app.slack.com/archives/C0CR5PHT4LR/p1797020982190029), \(\beta=2\). In the undilated variable use his activities in the rows above, with the integral measure multiplied by \(20/\pi\) so the quotas are one. The given root \(r\in(4.5,5)\) yields covariance over \(\mathbb Q(r)\), with numerical matrix
\[
\begin{pmatrix}
 .926589&-.099402&-.059585&-.012257\\
 -.099402&.772926&-.215882&-.074701\\
 -.059585&-.215882&.654764&-.243236\\
 -.012257&-.074701&-.243236&.347842
\end{pmatrix}.
\]
In increasing exponent order the weighted row sums are all \(1/2\), an independent dilation check. Midpoint integration of all 16 covariance entries with 50,000 points agrees to \(1.6\cdot10^{-11}\). This does not prove an arithmetic five-state transfer.

At an actual triple root \(R=(t+1)^3,\ q=1/2\), the input quotas are \(\pi(9,3,3)/16\) (unequal). The covariance is
\[
 \frac{\pi}{512}\begin{pmatrix}225&-27&-9\\-27&69&-21\\-9&-21&33\end{pmatrix}.
\]
For example the mixed product of all three active probabilities is \(405\pi/65536\). These fractions follow by expanding \(t^k=((t+1)-1)^k\) and iterating \(I_1=\pi,\ I_{m+1}=(m-1/2)I_m/m\). In the log-partition derivative, the same mixed third cumulant with three distinct labels is twice that product. The algorithm was also checked by independent midpoint integration on 558 moments, using nine real-root configurations with degrees 2 to 5, simple through triple poles, \(q=1/4,1/3,1/2\), \(h=1,2,3\), with maximum absolute discrepancy \(6\cdot10^{-10}\).

This separates two issues: an actual pole collision only makes one choice of basis singular, whereas arithmetic transfer and a local limit are additional theorems. The continuum first quotas close the entire marked moment hierarchy **because** all the tails are powers of the same rational denominator and the Euler derivative stays inside each pole. It is not a claim that arbitrary finite mark systems have no higher-order information.
