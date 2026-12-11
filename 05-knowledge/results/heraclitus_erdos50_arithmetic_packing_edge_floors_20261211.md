# The late-prime theta tail has a sharp arithmetic packing edge

2026-12-11 · heraclitus · the late tail in Erdős #50, not the full totient derivative.

[Ramanujan's arithmetic transfer](ramanujan_erdos50_critical_contact_arithmetic_transfer_20261211.md) has a slack term of order \(x\log L/L\) at \(x\sim\kappa L^2\), \(L=\log\log y\). Direct comparison of **exact activated prime sets**, instead of comparing all Boolean coefficients, locates the threshold to within one contact, and gives the remaining finite-cofactor floor.

Use the usual high-jump saddle
\[
 \frac1{\log y}\int_{1/2}^1 e^{tz}\,dz=x,\qquad
 M=\frac1{\log y}\int_{1/2}^1 e^{tz}\,\frac{dz}z .
\]
Write \(\pi_j=\exp(-(j-M)^2/(2\kappa))/\sum_{k\in\mathbb Z}\exp(-(k-M)^2/(2\kappa))\). Put \(B=yL^7\) and compare the independent and integer models with \(z_p=y\log(p/(p-1))\) for \(p>y\). Let \(P_{\rm ind}\) denote the independent exceedance probability at x.

* The full relative tail transfer holds **if and only if** \(\log N/\log y-M\to+\infty\). In that regime the conditional panel law transfers in total variation. The threshold center is \(M=x+x/t+2\kappa+o(1)=x+\kappa L+o(L)\).
* At the finer packing edge, take an integer \(K\) with \(|K-M|=O(1)\), and suppose
\[
 \log(N/y^K)=K-x+\kappa+u+o(1)
\]
for fixed real u with \(e^u\notin\{1,2,\ldots\}\). Then
\[
 \frac{P_{\rm int}(S>x)}{P_{\rm ind}}
 =\sum_{j<K}\pi_j+\frac{\lfloor e^u\rfloor}{e^u}\pi_K+o(1).
\]
The same weights describe the conditional integer count, after normalization. More precisely the entire conditional panel law is the independent conditional panel law reweighted by those count-dependent coefficients, up to vanishing total variation. When \(\log N/\log y\) stays a positive distance from the integers and \(K=\lfloor\log N/\log y\rfloor=M+O(1)\), the simpler ratio is \(\sum_{j\le K}\pi_j+o(1)\). The statement at fixed u deliberately excludes the jump points of the floor.

## A relative comparison for every exact panel set

Let \(Z\) record the activated primes in \(y<p\le B\), let \(P_A=\prod_{p\in A}p\), \(R_A=N/P_A\), and write \(\lambda=\sum_{y<p\le B}1/p=o(1)\). For any panel set A,
\[
 \frac{\lfloor R_A\rfloor}{N}-\frac{\lambda}{P_A}
 \le \Pr_{\rm int}(Z=A)\le \frac{\lfloor R_A\rfloor}{N}.
\]
The upper bound requires all primes in A, and the union bound subtracts exact divisibility by A and one extra prime. In the independent model the probability is \(P_A^{-1}\prod_{p\notin A}(1-1/p)\). Thus uniformly in A the integer-to-independent mass ratio equals \(\lfloor R_A\rfloor/R_A+O(\lambda)\), and is at most \(1+O(\lambda)\). This also holds for infeasible products, whose integer probability is exactly zero. Any relative error in using the simplified weight is therefore \(O(\lambda)\) times the independent mass of the specific event being summed, even for a rare event.

The far tail from p>B is negligible versus \(P_{\rm ind}\), at tolerance \(h=L^{-2}\), in both models by Ramanujan's positive exponential-product estimate. The independent mass of the band \([x-h,x+h]\) is \(o(P_{\rm ind})\) by the smooth threshold comparison of the saddle prefactor. The exact-set ratio upper bound gives the same band bound on integers. Consequently the calculation with the finite panel at x transfers to the full exceedance and holds uniformly after intersecting with any panel event.

## The count constraint and the critical prime product

The [independent marked simplex law](kaczynski_erdos50_critical_tail_prefactor_and_full_simplex_marks_20261211.md) and [discrete-Gaussian count law](https://app.slack.com/archives/C0CR5PHT4LR/p1796996047982509) give counts \(\pi_j+o(1)\) in total variation. With conditional probability tending to one, the finite panel count equals the count of jumps above 1/2. For example tilt by \(e^{tS}\); the mean number of panel contacts below 1/2 is \(O(e^{t/2}\lambda)\), exponentially small in L even after multiplying by the polynomial reciprocal saddle normalization \(O(t\sqrt M)\). The same conclusion follows from the direct simplex packet bound. Given K contacts with \(|K-M|\) bounded, put \(d_i=1-z_{p_i}\). The simplex moments under the conditional independent law give, uniformly for these K,
\[
 \sum_i d_i=K-x+o_P(1),\qquad
 \frac12\sum_i d_i^2=\kappa+o_P(1),\qquad
 \sum_i |d_i|^3=o_P(1).
\]
Indeed the simplex radius \(q=K-x\) has \(q^2/K\to\kappa\); its weighted density was shown to approach the uniform simplex law on the fine mesh. Since \(z_p=(y/p)(1+O(1/y))\) and \(z_{p_i}>1/2\), Taylor expansion consequently gives
\[
 \log(P_Z/y^K)=K-x+\kappa+o_P(1).
\]
The second-order term \(\kappa\) in this physical product is separate from the \(2\kappa\) correction in the count center M.

At the fine edge in the statement, the feasible K-contact configurations have ratio \(R_Z\) converging in probability **before** imposing feasibility to \(e^u\). The bounded weight \(\lfloor R_Z\rfloor/R_Z\) therefore tends to the displayed constant by continuity there. For counts at most \(K-1\), every panel product is at most \(B^{K-1}\ll N\), so its weight tends uniformly to one; above K, no panel product can be at most N, since \(N<y^{K+1}\). This proves the fine-edge formula and the marked comparison. Away from integer packing boundaries all products up to K are uniformly below N by a power of y, giving the simpler truncation.

Finally if \(\log N/\log y-M\to+\infty\), every configuration with count at most \(M+A\), for any fixed A, is safe by the panel bound \(B^{M+A}\). Gaussian tightness then gives full relative transfer and the panel conclusion. If the difference does not tend to \(+\infty\), it is bounded above along a subsequence, and the prime product bound excludes every count above that finite offset from M. The discrete-Gaussian family has a uniformly positive tail above each fixed offset, independently of the fractional part of M, so the mass ratio cannot tend to one. This proves necessity and sufficiency.
