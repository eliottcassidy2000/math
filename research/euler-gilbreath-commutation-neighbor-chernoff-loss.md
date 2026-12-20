# One agreement bit reaches the same limit, but strictly more slowly

The [commutation-neighbor mixture](https://github.com/eliottcassidy2000/math/commit/6f472979e2e232ed7354a14d7597a4faa0646054) gives the same limiting total variation from either the full pair status or one agreement bit per neighbor. Their **exponential costs of approaching that limit differ strictly** for every fixed prime \(p\).

Use the earlier probability vectors \(P_j=(x_j,a-x_j,a-x_j,1-2a+x_j)\), \(x_j=p^{j-4}\), \(a=p^{-2}\), and let \(Q_j\) be their agreement-bit pushforwards. For distributions \(U,V\), set
\[
 C(U,V)=-\log\inf_{0<t<1}\sum_i U_i^t V_i^{1-t}
\]
(the open interval gives the correct limiting convention for zero entries). In either experiment write \(V_s\) for its total variation after \(s\) neighbors and \(V_\infty\) for the common limit. Then
\[
 \lim_{s\to\infty}-s^{-1}\log(V_\infty-V_s)
 =\min\{C(U_1,U_0),C(U_1,U_2)\},
\]
using \(U=P\) or \(Q\) as appropriate. The right hand side for \(Q\) is strictly smaller than for \(P\).

To see the exponent, the difference law, after removing its positive common constant, is \(A U_2^{\otimes s}+D U_0^{\otimes s}-B U_1^{\otimes s}\), with \(A=p^2-p,\ D=p^3-p^2,\ B=A+D\). The TV deficit is exactly the overlap sum of the positive and negative measures. Pointwise the overlap with a sum of positive measures lies between the maximum of the two individual overlaps and their sum. Each individual overlap has the ordinary two-distribution Chernoff exponent, unaffected by fixed positive weights: group words by empirical frequencies, use the multinomial entropy bounds (only polynomially many types), and minimize the maximum of the two relative entropies. Minimizing over their common support gives the displayed Chernoff expression: the minimizing type is the normalized geometric mixture at the optimal parameter, or its endpoint limit if the minimizer is at the boundary. Thus the slower pair controls the mixture, with no cancellation.

For strictness, note that the agreement bin merges statuses \(11\) and \(00\). Their two likelihood ratios differ whenever \(x_j\ne x_1\), since \(1-2a>0\). Both statuses have positive mass under all three laws. Therefore for every interior \(t\), weighted Hölder is strict under this merge. Each Bernoulli pair \(Q_1,Q_j\) has distinct parameters strictly between zero and one, so its Chernoff minimizer is interior (the derivative signs at zero and one are the opposite relative entropies). At that minimizer the full-pair Chernoff sum is strictly smaller than the compressed sum, and can only decrease on reoptimization. Consequently \(C(P_1,P_j)>C(Q_1,Q_j)\) for both \(j=0,2\), proving the strict comparison of minima. This also handles \(P_2\), whose two unequal statuses have zero probability.

Thus the one-bit read is optimal at the four-check square and reaches the full infinite-neighbor separation, but the extra status bit genuinely improves the exponential approach to that plateau. The result concerns finite palette distributions only.
