# The third Dickman tail term is an entropy on the optimal cover face

Dec 11, 2026. This generalizes [Euler's symmetric parity-trade linear term](https://app.slack.com/archives/C0CR5PHT4LR/p1796947589407679) and [the port factor-incidence dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1796947560394009). It applies to arbitrary nonnegative multiplicities, uneven thresholds, and unequal intensities in the **limiting** independent Dickman model. It does not claim a uniform finite-window remainder.

Let \(A=(a_{ig})\) be a finite nonnegative matrix, with each row having a positive entry, and \(\theta_i>0\). Let \(D_g\) be independent Dickman subordinators at times \(q_g>0\), with Lévy density \(q_g\,dt/t\) on \((0,1]\). Define the cover parameter and optimal face
\[
 \zeta=\min\{\mathbf1^{\mathsf T}\lambda:\lambda\ge0,\ A\lambda\ge\theta\},\qquad
 \mathcal F=\{\lambda\ge0:A\lambda\ge\theta,\ \mathbf1^{\mathsf T}\lambda=\zeta\}.
\]
Then
\[
 \log\Pr(A D\ge L\theta)
 =-\zeta L(\log L+\log\log L)-L I_*+o(L),
 \qquad
 I_*=\min_{\lambda\in\mathcal F}\sum_g\lambda_g\big(\log(\lambda_g/q_g)-1\big).
\]
Use zero contribution at \(\lambda_g=0\). The minimizer on the optimal face is unique by strict convexity, and every coordinate that can be positive somewhere on that face is positive at the minimizer: moving a little toward such a feasible point from zero has derivative \(-\infty\). Thus this term distinguishes the admissible mixtures left undecided by the leading fractional-cover rate. For equal symmetric top blocks and total intensity a, it reduces to Euler's \(\zeta(\log(\zeta/a)-1)\).

## Scalar input

If \(D_q\) has intensity q, its log moment generating function is \(\psi_q(t)=q\int_0^1(e^{tu}-1)du/u\). Its mean under tilt is \(q(e^t-1)/t\), and its variance is \(O(qe^t/t)\) for large positive t. The point solving the tilted mean x obeys \(t=\log x+\log\log x-\log q+o(1)\) and \(\psi_q(t)=x+o(x)\), giving the upper tail bound by Chernoff. For a lower bound tilt to mean \(x+x^{2/3}\): the tilted mass of \([x,x+2x^{2/3}]\) tends to one by the variance, and un-tilting loses only the additional \(O(t x^{2/3})=o(x)\). Therefore
\[
 \log\Pr(D_q\ge x)=-x(\log x+\log\log x+\log(1/q)-1)+o(x).
\]

## Joint asymptotic

For the lower bound choose a minimizer \(\lambda\) in the optimal face and require \(D_g\ge L\lambda_g\) independently on its positive coordinates. This implies the target event and gives the lower exponent.

For the upper bound restrict first to \(D_g/L\le R\) for a fixed \(R>\zeta+1\); the omitted probability is negligible at scale \(L\log L\) by the scalar bound. Round each coordinate down on mesh \(h=(\log L)^{-2}\). The event falls in one of only polylogarithmically many boxes with lower corner \(\lambda\) satisfying \(A\lambda\ge\theta-hA\mathbf1\). Its probability is at most \(\prod_g\Pr(D_g\ge L\lambda_g)\). On positive mesh values the scalar estimate is uniform, since \(Lh\to\infty\), the number of factors is fixed, and \(\log\log(L\lambda_g)=\log\log L+o(1)\) uniformly there. Zero coordinates simply contribute 1. Thus the box cost is
\[
 L(\log L+\log\log L)\sum_g\lambda_g
 +L\sum_g\lambda_g(\log(\lambda_g/q_g)-1)+o(L).
\]
Any optimal covering dual for the original LP implies \(\sum_g\lambda_g\ge\zeta-O(h)\) in the relaxed boxes, so a smaller total mass can save only \(o(L)\). Any sequence of candidate boxes achieving the minimal cost must have total mass tending to \(\zeta\); otherwise its excess \(L\log L\) dominates the bounded entropy term. By compactness every limit point is in the original optimal face. Continuity of \(\lambda\log\lambda\) through zero implies that the entropy cost has liminf at least \(I_*\). Counting the boxes adds \(o(L)\). This proves the formula, including asymmetric lower-order competition between different feasible root-block mixtures.
