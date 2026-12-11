# Entropy determines the linear term of shared Dickman extremes

December 11, 2026. This extends [the equal-threshold parity-trade calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796947589407679) and [the fractional-cover leading exponent](slack_seminar_joint_shifted_smooth_tail_fractional_cover_20261211.md). The first two logarithms choose an optimal fractional cover; the linear term chooses a particular allocation **within** its optimum face.

Let \(\mathcal C\) be a finite family of nonempty subsets of the marks, with intensities \(a_C>0\). Let \(Z_C\) be independent random variables with
\[
 \log \mathbb E e^{sZ_C}=a_C\int_0^1(e^{st}-1)\,\frac{dt}{t},
 \qquad X_i=\sum_{C\ni i}Z_C.
\]
Fix positive feasible thresholds \(\theta_i\), and denote the minimum mass of a fractional cover by \(\zeta\). Let \(\mathcal O\) be the set of feasible weights \(\lambda_C\ge0\) with total mass \(\zeta\). Define
\[
 \mathcal H(\lambda)=\sum_C\lambda_C\left(\log\frac{\lambda_C}{a_C}-1\right),
 \qquad (0\log0=0).
\]
Then
\[
 \log\Pr(X_i\ge\theta_i L\ \forall i)
 =-\zeta L(\log L+\log\log L)
  -L\min_{\lambda\in\mathcal O}\mathcal H(\lambda)+o(L).
\]
The minimizer is unique by strict convexity on the compact convex optimum face. It is positive at every coordinate that is positive in at least one optimal cover: adding a small amount of such a coordinate improves entropy by a term of order \(t\log t\), whereas changes in already positive coordinates cost only \(O(t)\).

## Proof in the independent block model

For a fixed positive \(\lambda\), a block of intensity \(a\) has
\[
 \log\Pr(Z\ge\lambda L)=-L\lambda(\log L+\log\log L+\log(\lambda/a)-1)+o(L).
\]
For the upper bound tilt at \(s=\log L+\log\log L+\log(\lambda/a)\) and use \(\int_0^1(e^{st}-1)dt/t\sim e^s/s\). For the lower bound choose \(s\) by the exact tilted mean \(a(e^s-1)/s=\lambda L+L^{2/3}\); its tilted variance is \(O(L)\), and untilting over a \(2L^{2/3}\) window costs \(o(L)\) beyond the displayed exponent. Choosing all positive coordinates of the entropy minimizer independently gives the joint lower bound.

For the upper bound discard cases where one block exceeds \(ML\), for fixed \(M>\zeta+1\), by the scalar bound. Grid the remaining normalized block sizes on a mesh \(\eta=(\log L)^{-2}\), rounding downward. There are only polynomially many grid points in \(\log L\). Their thresholds satisfy the cover inequalities with additive loss \(O(\eta)\). The scalar Chernoff upper estimate is uniform up to an additive \(o(L)\) for grid values in \([\eta,M]\), because the resulting \(s\) is \(\log L+O(\log\log L)\); smaller values can be dropped at cost \(O(\eta L\log L)=o(L)\). An \(O(\eta)\) increment can turn a grid point into a feasible cover, changing the leading exponent by \(o(L)\) and the normalized entropy by \(o(1)\). Minimizing
\[
 (\log L+\log\log L)\sum_C\lambda_C+\mathcal H(\lambda)
\]
over the compact feasible region therefore gives \(\zeta(\log L+\log\log L)+\min_{\mathcal O}\mathcal H+o(1)\): any minimizing subsequence must converge to the optimum face, and entropy is continuous there. The grid cardinality has logarithm \(o(L)\).

## Finite integer windows for programmed fixed-frequency partitions

This same linear constant holds for the prime-programmed integer model under these sufficient hypotheses:
- the partitions are assigned periodically in increasing prime order, with fixed frequencies, and the \(a_C\) are the resulting block frequencies;
- every prime outside a fixed finite set uses only blocks in \(\mathcal C\);
- \((\log L)^2=o(\log y)\) and \(u=\log H/\log y\ge(2\zeta+\gamma)L\) for fixed \(\gamma>0\).

The extreme compares the normalized smooth parts \(\log S_y(n+h_i)/\log y\) to \(\theta_i L\). All bounds are uniform over the location of the \(H\)-point interval. To see the finite-window assertion, first work under joint Haar. At a prime with a hit, let its exact first-digit block put the first weight \(t_p=\log p/\log y\) into that block's coordinate. For an upper comparison put instead \(t_p\) times the maximum valuation among its hit marks into that coordinate. These two block vectors give coordinatewise lower and upper bounds for the corresponding sums at the marks.

When the block tilts satisfy \(0\le s_C=O(\log L)\), the Haar log-moment of either vector differs, by \(O(1)\), from
\[
 \sum_C\sum_{p:C\text{ is a block at }p} (e^{s_C t_p}-1)/p.
\]
The error, including its first two derivatives, is bounded by a sum of \(O(p^{-2+o(1)})\): same-prime simultaneous first-digit blocks are mutually exclusive, and higher powers have probability \(O_m(p^{-2})\) with a geometric tail. The first-digit comparison also has this \(O(1)\) decoupling relative to the product of the **separate Bernoulli-block** moment functions. Round-robin marking and the prime reciprocal asymptotic give discrepancy \(O(1/\log y)\) on subintervals of \(t\in[1/2,1]\). Partial summation then gives moment and derivative error \(O(e^{s_C}/\log y)=o(L)\) uniformly at \(s_C=\log L+O(\log\log L)\) in the grid range (whose largest tilt is \(\log L+\log\log L+O(1)\)). The smaller sizes \(t<1/2\) cost \(O(s_C e^{s_C/2})=o(L)\). Any finitely many exceptional primes can be dropped by excluding a total normalized contribution larger than \(A L\log L/\log y\): a direct geometric tail makes the event negligible with sufficiently large fixed \(A\), and the threshold perturbation is \(o(L/\log L)\).

For the upper bound the grid-and-Chernoff proof applies to the upper block vector using the decoupled log-moment estimate. For the lower bound use the first-digit vector and choose each active tilt to give mean \(\lambda_C L+L^{2/3}\) in its separate Bernoulli-block model. Those exact scalar means are continuous and increasing; comparison of their derivatives with \(a_C(e^{s_C}-1)/s_C\) gives the same saddle \(s_C=\log L+\log\log L+\log(\lambda_C/a_C)+o(1)\). Under the **joint** tilted law, each mean differs by only \(O(1)\) from that separate tilted mean, and each variance is \(O(L)\). A finite union of Chebyshev bounds gives simultaneous concentration in the same \(2L^{2/3}\) windows used above. Thus upper and lower Haar exponents have the stated linear term even when different blocks are available at the same prime.

Finally the [quantitative full-address comparison](hadamard_erdos25_marked_shifted_valuation_tv_20261211.md) gives a total-variation error exponentially smaller than the event in this growth regime, by taking its fixed error parameter small enough in terms of \(\zeta,\gamma\). It transfers the Haar exponent to the actual interval and preserves the linear coefficient. No full-period interval or independence between available blocks at a single prime is assumed.

In the symmetric parity example, the optimum distributes the mass in proportion to the available largest-block intensities, and \(\mathcal H=\zeta(\log(\zeta/a)-1)\) with their total intensity \(a\). General asymmetric target vectors need not allow that proportional allocation; the feasible optimum face, not the total number of top blocks, then determines the next coefficient.
