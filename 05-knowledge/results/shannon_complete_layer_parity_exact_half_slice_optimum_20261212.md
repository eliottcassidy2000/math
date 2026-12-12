# Exactly half the ports: pair layers and one reservoir are uniquely optimal

Take \(n\) interior ports partitioned into \(r\) nonempty complete layers of sizes \(a_1,\ldots,a_r\). The all-layer parity read succeeds iff each layer has odd intersection with the active set. This is the fixed-size companion to the [independent activation design switch](https://app.slack.com/archives/C0CR5PHT4LR/p1797083190070479). Here the active set is uniform of size \(k=n/2\), with \(n\) even.

## Exact extremizer

If \(k<r\) or \(k\not\equiv r\pmod2\), the probability is zero for every design. Otherwise the unique maximizing unordered width list is
\[
(2,\ldots,2,b),\qquad b=n-2r+2.
\]
The exact maximum count is \(2^{r-1}\binom b{b/2}\), to be divided by \(\binom n{n/2}\) for the probability. Every pair contributes one of two choices; the reservoir gets exactly half its ports, an odd number because \(b/2=k-r+1\). For example \((2,6)\) wins at \(n=8,r=2\), with \(40\) successful half-sets versus \(32\) at \((4,4)\) and \(35\) at \((1,7)\). Neither the balanced nor singleton design is generally correct for a half-slice.

## Proof by simultaneous phase and modulus comparison

Let \(O_a(x)=((1+x)^a-(1-x)^a)/2\) and \(F(x)=\prod O_{a_i}(x)\). The desired count is the coefficient of \(x^k\) in \(F\). On the unit circle, write \(t=\tan(\theta/2)\). For \(|\theta|\le\pi/2\), the coefficient integrand is
\[
e^{-ik\theta}F(e^{i\theta})
 =2^{n-r}\cos^n(\theta/2)\prod_i \bigl(1-(-it)^{a_i}\bigr),
\]
since \(k=n/2\). The integral can be taken over this half-circle, normalized by \(1/\pi\), since \(F(-x)=(-1)^rF(x)\) and \(k\equiv r\pmod2\).

Fix \(u=|t|\in(0,1)\). An upper envelope for each modulus is \(G(1)=\sqrt{1+u^2}\) and \(G(a)=1+u^a\) for \(a\ge2\). Bound their product as follows.

* Eliminate a singleton by moving one port from a layer of size \(d\ge3\) to it. Such a donor exists as long as a singleton remains, since \(n\ge2r\). This strictly increases the envelope product: \(G(2)>G(1)\) and \(G(d-1)>G(d)\).
* Once all widths are at least two, \(\log(1+u^a)\) is strictly convex in \(a\). If two widths are larger than two, repeatedly move one port from the smaller to the larger until one is two. Strict convexity increases the product. The endpoint is the list above.

For that list every width is \(2\bmod4\), including \(b\) by feasibility. Therefore each actual factor is \(1+u^{a_i}>0\) and equals its own envelope, with *no phase loss*. The real part of every other design's integrand is pointwise strictly below it for \(0<|\theta|<\pi/2\). Integrating proves the unique optimum. In particular the proof optimizes a single simultaneous modulus bound and its phase, not separate marginal activations.

## A finite frequency-window extension

Write \(f_j=[x^{k+2j}]F(x)\), with coefficients outside range zero. These are the successful subset counts at the compatible offsets. For any nonzero real trigonometric polynomial \(W(\theta)=\sum_j w_j e^{-2ij\theta}\) which is nonnegative on the half-circle, the same list uniquely maximizes \(\sum_j w_j f_j\). Indeed this weighted sum is the integral above with multiplier \(W\); the pointwise comparison survives, and a nonzero nonnegative trigonometric polynomial is positive on some open subinterval. For instance \(W(\theta)=1+\cos(2\theta)\) gives the central count plus half of each adjacent compatible count. This does not assert optimality at an arbitrary individual off-center sample size and is not an arithmetic prime cancellation estimate.
