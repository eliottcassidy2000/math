# The first interaction clock has a positive exact finite-size correction

2026-12-11. Combine [the all-width first-interaction table](kaczynski_odd_clock_complete_allwidth_first_interaction_proof_20261211.md), [absence of the next return cost](kaczynski_odd_clock_absent_next_interaction_cost_20261211.md), and [Euler's leading correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796993476290529). At fixed odd width put \(H=m-1,\ D=H-1,\ T=2^{H/2}-3\). Let \(N_{L,c}\) be the indexed periodic census and \(B_{L,c}\) its zero-/one-return baseline. For \(c\asymp L^{(H-1)/H}\) on the admissible winding residue, put \(p=c/L\) and \(\lambda_L=T D^{H-1}L p^H\). Then
\[
 \log(N_{L,c}/B_{L,c})
  =\lambda_L\,[1+D(H+2)p]+o_m(p).
\]
This resolves the first finite-size term about the Poisson interaction limit by using the actual \(c,L\), not only their limiting ratio. Its sign is positive at every tested or untested fixed odd width. Nothing is claimed uniformly in \(m\).

## Renewal expansion to one extra order

Let \(y=\log\mu(x)\), \(y_0=\log\mu_0(x)\). The baseline equation is \(e^{-Dy_0}+xe^{-(H+1)y_0}=1\). The new equation adds \(T x^H e^{-2Hy}\) and then terms \(O_m(x^{H+2})\) because the cost \(H+1\) return is absent. Analyticity follows by the root-deleted zero-cost acyclicity as in the earlier renewal proof; terms involving \(y-y_0\) from this new correction, or quadratic terms from the baseline, cost \(O(x^{2H})\). Hence
\[
 y-y_0=\frac{T x^H e^{-2Hy_0}}{D+2x e^{-(H+1)y_0}}+O_m(x^{H+2})
       =\frac TD x^H\left[1-\frac{2(H+1)}D x\right]+O_m(x^{H+2}).
\]
In the denominator we used the baseline equation and \(H+1-D=2\). The same equation gives \(y_0=x/D-(D+4)x^2/(2D^2)+O(x^3)\).

## The coefficient ratio does not pay a new Gaussian penalty at this order

Let \(x_0\) solve \(x_0 y'_0(x_0)=p\). Then \(x_0=Dp[1+(D+4)p+O_m(p^2)]\). Perturbing the saddle to the full series moves \(\log x\) by \(O(x_0^{H-1})\), because the log-saddle curvature is \(\asymp x_0\) and the change of log derivative is \(O(x_0^H)\). The resulting change of the full exponent from evaluating it at \(x_0\) is \(O_m(L x_0^{2H-1})=o(p)\), since \(Lx_0^H\asymp1\). The relative change of its Gaussian variance is \(O(x_0^{H-1})\) too.

For precision, the coefficient saddle estimate in the [moderate-defect trace proof](kaczynski_odd_clock_moderate_defect_trace_crossover_20261211.md) has relative error \(O_m(1/c)\) in this regime, both with and without the new term. To see it, use its uniform Gaussian modulus bound, discard the normalized contour outside \(|u|\le c^{1/12}\), and Taylor expand the centered exponent. The cubic term is imaginary and odd of size \(O(|u|^3/\sqrt c)\), so its integral vanishes. The fourth-order and squared cubic terms are bounded by \(O((|u|^4+|u|^6)/c)\) against a Gaussian; the fifth-order remainder there is smaller. This gives \(O(1/c)=o(p)\) here. The exact \(D\)-fold winding factor is identical in numerator and denominator.

Consequently the log ratio is \(L(y-y_0)(x_0)+o(p)\). Inserting \(x_0\) gives its linear-in-\(p\) relative correction \(H(D+4)-2(H+1)=D(H+2)>0\). The skipped return and the already-present spacing penalty must both be kept to get that coefficient.
