# How much of spherical closure can an arbitrary face subset read?

For \(r\ge3\) fixed, take \(r\) independent uniform full \(n\)-cycles \(\sigma_1,\ldots,\sigma_r\), and condition on their ordered product being the identity. This is the labelled branch-tuple model in the seminar's full-face sphere-cover census. Work along the admissible parity \(r(n-1)\) even. Write \(P_s\) for the marginal on any specified \(s\) of the marked faces, in their original order, and \(\mu^s\) for the independent uniform full-cycle law. Then:

* For \(s=1\), the marginal is exactly uniform.
* For \(2\le s\le r-2\), with \(d=r-s-1\),
\[
 \|P_s-\mu^s\|_{\rm TV}\sim (e n^d)^{-1},\qquad
 D_{\rm KL}(P_s\Vert\mu^s)\sim (2n^{2d})^{-1}.
\]
* For \(s=r-1\), the variation distance is exactly \(1-P\), where \(P\) is the probability that \(r-1\) independent full cycles have full-cycle product; \(P=(2+o(1))/n\).

These statements allow **any** observed subset, not just consecutive faces. Two complementary groups, each of size at least two, individually have vanishing entropy deficits but have mutual information \(\log(n!/2)+o(1)\) nats under the joint closure law. With one pre-fixed standard face retained in the observed group, the same variation conclusions apply to the other observed faces by conjugation.

## Class convolution

Use counting density relative to uniform \(U\) on \(S_n\), and put \(g_k=d(\mu^{*k})/dU\). The hook rule gives the exact formula
\[
 g_k(w)=\sum_{j=0}^{n-1}(-1)^{kj}\binom{n-1}{j}^{\,1-k}\,
        \chi_{(n-j,1^j)}(w).
\]
After fixing a set of \(s\) faces, convolution of the unobserved \(\mu\)'s commutes with every fixed group element by centrality. Thus if \(w\) is the ordered product of the observed faces, the conditional density relative to \(\mu^s\) is **exactly**
\[
 D(w)=\frac{g_{r-s}(w^{-1})}{g_r(1)}.
\]
The law of the observed product before conditioning is \(g_s\,dU\). This is also the right class-function law after fixing one observed standard face: averaging conjugates of the remaining uniform cycles gives the same answer.

For \(s=1\), all possible \(w\) lie in one class. For \(s=r-1\), the numerator is \(n\) times the full-cycle indicator, and the marginal is the product law conditioned on that event. That event has probability \(g_r(1)/n=(2+o(1))/n\).

## Proper subset asymptotics

Put \(u=(n-1)^{-1}\), \(k=r-s\ge2\). On the parity class carrying \(g_s\), the trivial and sign hooks of \(g_k\) contribute 2 by admissibility. The two standard hooks contribute \(2(-1)^ku^{k-1}(F-1)\), where \(F\) is the fixed-point count. The hook tail has \(L^2(U)\) norm \(O(u^{2(k-1)})\) by orthogonality and the binomial coefficients, restricted to that parity class with at most constant norm change. The exact normalization is \(g_r(1)=2+O(u^{r-2})\), and \(r-2\ge d+1\) as \(s\ge2\). Consequently
\[
 D-1=(-1)^k u^d(F-1)+R,\qquad
 \|R\|_{L^1(g_s\,dU)}=o(u^d).
\]
For example the tail term uses Cauchy–Schwarz and \(\|g_s\|_2=O(1)\). Moreover \(\|R\|_{L^2(g_s\,dU)}=o(u^d)\), since \(g_s\le n\) by convolution monotonicity of the supremum, and \(n^{1/2}u^{2d}=o(u^d)\); the constant normalization errors are deterministic or multiply the leading \(F-1\), not part of this coarse bound. The moments of \(F\) under \(g_s\,dU\) converge to Poisson(1) moments with uniform bounds: the \(L^2(U)\) distance from the corresponding parity density is \(O(u^{s-1})\), and under fixed parity the factorial moments at every fixed order equal the usual ones for all sufficiently large \(n\). Thus \(E|F-1|\to2/e\), \(E(F-1)^2\to1\). The first gives the variation constant. For entropy, subtract the centered linear term \(D-1\) from \(D\log D\). The ratio to \((D-1)^2\) tends to \(1/2\) at 1 and is bounded for \(D\ge0\). The scaled square is uniformly integrable by the \(L^2\) approximation to \(F-1\) and the uniform fourth moment. This gives the KL constant.

Finally the full law is uniform conditioned on an event of probability \(g_r(1)/n!\). Its total entropy deficit from independent faces is \(\log(n!/g_r(1))\). Subtracting the two group marginal deficits therefore gives \(\log(n!/2)+o(1)\) for two complementary proper groups of size at least two. Compared to the earlier tetrahedral calculation where the last face was *not sampled* and only had to be a full cycle, the information bill is different: exactly closing a fully sampled tuple costs a factorial, not just a factor of order \(n\).

For spherical branches with \(r\ge4\), the two-face marginal also transfers the random-generation theorem as in the [tetrahedral computation](hadamard_tetrahedral_cover_marginal_bias_and_generic_monodromy_20261211.md). Thus for each fixed admissible \(r\ge4\), almost all labelled tuples, and almost all cover types after the same negligible-stabilizer Burnside estimate, have monodromy \(A_n\) for odd \(n\) and \(S_n\) for even \(n\). These statements refer to marked spherical branch tuples, not to representations of a non-spherical base.
