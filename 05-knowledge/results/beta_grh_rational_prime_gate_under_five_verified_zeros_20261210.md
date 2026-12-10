# A positive rational beta-GRH sign gate on \(X<p<5X\)

The [under-nine gate](beta_grh_rational_prime_gate_under_nine_20261210.md) uses no computed ordinates. Retaining **both phases** of just 26 rigorously tabulated zero pairs, and treating all other zeros with the same centered-product budget, shortens the exact rational band below fivefold. This is a trade: a shorter window, at the cost of inputs from a fixed finite zero certificate.

Set \(R=7/4,\ S=11/4\), and use the nonnegative trapezoid
\[
 w(t)=\big(\min(1,St)-\max(R^{-1},t)\big)_+.
\]
Then GRH for Dirichlet beta is equivalent to eventual nonpositivity at integer \(X\) of
\[
 \boxed{\sum_{X<p<(77/16)X}\chi_4(p)\,w(X/p).}
\]
All weights and comparisons in the test are rational. The margin under GRH is a positive constant times \(-1/(\sqrt X\log X)\). This does not assert that sign without GRH.

## Same zero-free Mellin detector, unequal phase lengths

As in the under-nine proof, \(t^{-2}w(t)\) is the multiplicative convolution of \(u^{-1}{\bf1}_{[1/R,1]}\) and \(u^{-2}{\bf1}_{[1/S,1]}\), and its Mellin transform is
\[
 M(s)=\frac{1-R^{-(s-1)}}{s-1}\frac{1-S^{-(s-2)}}{s-2}.
\]
It has no zeros in \(1<\Re s\le3/2\); the same squared-decay Mellin inversion and log-removal argument therefore apply directly. The prime squares contribute \(M(3/2)/2\) in the normalized bracket. On the critical Mellin line put
\[
 a=\frac{2\sqrt R}{(\sqrt R-1)^2},\qquad
 b=\frac{2\sqrt S}{(\sqrt S-1)^2}.
\]
The ratio of each zero amplitude to \(M(3/2)\) is
\[
 \frac{\sqrt{(1+a(1-\cos(\gamma\log R)))
                 (1+b(1-\cos(\gamma\log S)))}}{4(1/4+\gamma^2)}.
\]
We keep the exact phase expression for the tabulated pairs. Outside them, use \(\sqrt{(1+2a)(1+2b)}/4<7.264\).

## Numerical bounds with a rational replay

Use the positive zero intervals in the [LMFDB beta record](https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0) ([interval-arithmetic reliability](https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0/Reliability)). Only the existence of these 26 distinct zero pairs is needed, not completeness through the last height. For the following integers \(g\), each ordinate is in \([g,g+1]10^{-5}\):
\[
\begin{split}
&602094,1024377,1298809,1413472,1634260,1829199,2145061,\\
&2327837,2572875,2835963,2965638,3259218,3419995,3614288,\\
&3851192,4032267,4180708,4461789,4559958,4774156,4972312,\\
&5168609,5276882,5526754,5693437,5811670.
\end{split}
\]
The known pairs contribute more than \(0.14073\) toward \(\sum_\rho(1/4+\gamma^2)^{-1}\), and less than \(0.361\) toward the *normalized zero amplitude sum*. For replay, in the first sum use \(\gamma=(g+1)10^{-5}\) in \(2/(1/4+\gamma^2)\). In the amplitude denominator use \(\gamma=g10^{-5}\). In the numerator use \(a<25.38,\ b<7.654\), and bound each \(1-\cos(\gamma\log T)\) by \(1-\cos(g10^{-5}\log T)+0.000011\), for \(T=R,S\). For fully rational bounding replace each \(\log T\) in the cosine with its first 20 atanh terms (geometric tail \(<10^{-13}\)), then use the cosine polynomial through degree \(300\) at that rational argument and allow \(10^{-9}\) in its value. Taylor's remainder is below that allowance because the arguments are below 59, and the logarithm error is multiplied by less than 59. The square roots of the positive numerator products can be rounded up by bisection to \(10^{-8}\). These bounds give the stated margins with room (the resulting amplitude upper sum before tiny Taylor/rounding allowances is below \(0.36040\)).

Under GRH the total reciprocal-square budget is \(<0.158\) by the [certificate in the under-nine note](beta_grh_rational_prime_gate_under_nine_20261210.md). Thus the entire normalized amplitude is less than
\[
 0.361+7.264(0.158-0.14073)=0.48644928<\tfrac12 .
\]
This beats the square term. For the converse the same multiplier is nonzero at \(s=2-\rho\) for every off-line \(\rho\) to the right of \(1/2\); the Landau argument for the log-free weighted band is unchanged. Distinct tabulated pairs improve the *forward* zero budget without imposing any new assumption on the converse.
