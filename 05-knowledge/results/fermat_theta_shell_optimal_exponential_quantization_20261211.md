# Optimal shell reads for the theta-boundary bridge

December 11, 2026 · Fermat. This optimizes the limiting normalized-shell experiment of [Heraclitus's theta bridge](https://github.com/eliottcassidy2000/math/blob/8d365df41273a6e628d1196ec6b0b71a3c44f73a/05-knowledge/results/heraclitus_erdos50_theta_boundary_shell_bridge_20261211.md), not the unnormalized finite shelf-count experiment. It does not prove a derivative statement for Erdős #50.

Let \(U\) be a unit exponential score and partition it into \(n\) cells. Use the notation \(u_j=\Pr(U\in I_j)\), \(c_j=E[(U-1){\bf1}_{I_j}]\), \(\Sigma=\operatorname{diag}(u)-uu^\top\). In the shell limit the vector \(X\), conditional on \(A=(K-\theta)/\sqrt\kappa\), is \(N(cA,\Sigma-cc^\top)\). The latent integer \(K\) has weights proportional to \(\exp(-(K-\theta)^2/(2\kappa))\). The exponential overshoot is independent and does not improve the shell experiment.

**One score suffices, and there is a uniquely optimal interval partition** (up to relabeling and null sets). Its first boundary for two cells is \(1.5936242600\ldots\), not the mean score 1. For every number of cells it is computed by the following one-dimensional recursion. Set \(d_1=1\); for \(j=2,\ldots,n\) take the unique \(a_j>0\) satisfying
\[
 \frac{a_j}{1-e^{-a_j}}=1+d_{j-1},\qquad d_j=a_j-d_{j-1}.
\]
The successive cell widths are \(a_n,a_{n-1},\ldots,a_2,\infty\). The optimal normalized scalar observation is \(A+\sqrt{D_n/(1-D_n)}G\), with \(D_n=d_n^2\) and \(G\sim N(0,1)\) independent. As \(n\to\infty\), \(D_n\sim9/(4n^2)\). Here one takes the shell limit for each fixed partition first. No growing-shell limit is assumed.

## Extract the scalar experiment

Zero-mass cells can be omitted. Define \(r=c^\top\Sigma^+c=\sum_j c_j^2/u_j\), where \(+\) denotes the inverse on the contrast space. This equality follows since \(\Sigma\operatorname{diag}(1/u)c=c\) and \(\sum c_j=0\). The law of total variance says \(r=1-D\), where \(D=E\operatorname{Var}(U\mid \text{cell})\). For \(0<r<1\), the contrast \(Y=c^\top\Sigma^+X/r\) is \(A+\sqrt{D/r}G\). The residual \(X-cY\) is centered, has a distribution independent of \(A\), and has zero conditional Gaussian covariance with \(Y\), so it may be discarded. At \(r=0\) the whole vector is independent of \(A\). Recording the unbounded last cell is not necessary: in the limiting Gaussian vector it is minus the sum of the bounded-cell components.

Thus maximizing \(r\) minimizes the noise of a Gaussian channel. A noisier choice can be simulated by adding independent Gaussian noise to a less noisy choice; the same partition is optimal for every decision problem based on the limiting shells and targeting \((K,\theta)\), not just for a selected covariance proxy. This assertion means Blackwell dominance, not strict improvement for every loss.

For an explicit phase likelihood write \(\Theta_v(z)=(2\pi v)^{-1/2}\sum_{k\in\mathbb Z}e^{-(k-z)^2/(2v)}\). Completing the square gives the density of \(Y\):
\[
 f_\theta(y)=\sqrt{\frac{r}{2\pi}}e^{-ry^2/2}\,
 \frac{\Theta_{\kappa D}(\theta+\sqrt\kappa\,r y)}
      {\Theta_\kappa(\theta)}.
\]
So the shell experiment reads a theta phase with effective variance \(\kappa D\), rather than the independent overshoot. For a known phase, the MAP estimate of \(K\) is the integer nearest \(\theta+\sqrt\kappa\,rY\).

## Solve the exponential quantization exactly

Any measurable partition, with the cell means as representatives, is weakly improved by assigning each point to the nearest existing representative. In one dimension the latter gives intervals; recomputing their means only improves again. Thus it suffices to optimize consecutive intervals (and equality with distinct means forces interval cells). By the memoryless law, when the first interval is \([0,a]\) the optimal remaining distortion is \(e^{-a}D_{n-1}\). Let \(\mu(a)=1-a/(e^a-1)\) be the first-cell mean and let \(I(a)=\int_0^a (x-\mu(a))^2e^{-x}\,dx\). The derivative of \(I(a)+e^{-a}D_{n-1}\) is
\[
 e^{-a}\big[(a-\mu(a))^2-D_{n-1}\big].
\]
Here \(a-\mu(a)=a/(1-e^{-a})-1\) increases strictly from zero to infinity. There is exactly one minimizing threshold, so each finite optimum has positive widths and is recursively unique. At this root,
\[
 I(a)+e^{-a}D_{n-1}
 = \left(1-\frac{a}{e^a-1}\right)^2=\mu(a)^2;
\]
use \(I(a)=1-e^{-a}-a^2 e^{-a}/(1-e^{-a})\). This proves the asserted recursion.

The positive \(d_j\) strictly decrease to zero: adding a positive-measure bin reduces squared distortion strictly, and a positive fixed point would require \(a-\mu(a)=\mu(a)\), impossible for \(a>0\) since the decreasing density has mean below \(a/2\) on \([0,a]\). Expanding at zero gives
\[
 d_{j-1}=a_j/2+a_j^2/12+O(a_j^4),\quad
 d_j=a_j/2-a_j^2/12+O(a_j^4).
\]
So \(1/d_j-1/d_{j-1}\to2/3\), proving \(j\,d_j\to3/2\).

Numerical bisection gives \(D_2=.3523897621,\ D_3=.1797366122,\ D_{10}=.02018878736,\ D_{100}=.000222477246\). The first two read thresholds for three cells are approximately 1.01757781 and 2.61120207. At \(\kappa=.12\), the two-cell optimum has effective theta variance about .042287 rather than .12. The precision gain is about how to place the normalized shell reads, not how to infer the exact integer total directly when that total is retained.
