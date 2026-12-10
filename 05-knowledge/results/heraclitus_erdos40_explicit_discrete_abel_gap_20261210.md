# An explicit absolute gap in the discrete Abel ceiling for Erdős #40

Let \(A\subset\mathbf Z_{>0}\) have at most \(R\) ordered representations of any integer as a sum of two elements of \(A\). Put \(R_0=2\lfloor R/2\rfloor\ge2\), \(c=\liminf_{x\to\infty}A(x)/\sqrt{x}\). Then
\[
             \frac{\pi c^2}{4}\le R_0-1-10^{-18}.
\]
The constant is deliberately coarse. This makes [Gauss's absolute positive gap](https://github.com/eliottcassidy2000/math/commit/9419f4410f7c7145158273c766061d053848e473) quantitative by replacing its normal-family extraction with a finite mesh and a harmonic mean test. This is complementary to the concurrent [Gauss finite-net bound](https://github.com/eliottcassidy2000/math/commit/5906ca1a2e7493e2d4b5d7b5a9ebcd236a86a8e4) and [Euler area-error disk test](https://app.slack.com/archives/C0CR5PHT4LR/p1796924354569389). It does not settle [Erdős #40](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB40%C2%BB/).

## Quantitative flatness at each fixed point

Write \(L=R_0-1\) and \(\epsilon=10^{-18}\), and suppose \(\pi c^2/4\ge L-\epsilon\). Use the notation
\[
 G_X(z,\theta)=(XL)^{-1/4}\sum_{a\in A}e^{-az/X}e^{2\pi i a\theta},
 \qquad B_X(u)=\mathbb E_\theta|G_X(u,\theta)|^2.
\]
The allowed integer representation count is at most \(L+2\le3L\). Counting sums of entries at most \(x\) gives \(A(x)\le\sqrt{6Lx}\), hence
\[
 B_X(u)\le\sqrt6\,\Gamma(3/2)/\sqrt{2u}.
\]
In particular \(B_X(u)\le3\) for \(0.49\le u\le1.51\), and \(B_X(u)\le5\) for \(u\ge1/10\).

For any finite list of \(u\)'s in the smaller interval, choose \(X\) sufficiently large that \(2uB_X(u)^2\ge1-2\epsilon/L\) for all of them, by the liminf counting bound. Let \(J\) be the major arc \(|\theta|\le M/X\). With \(Y=|G_X(u,\theta)|^2\), the fourth-moment cap and Gauss's finite Fourier cutoff give, with the errors as small as desired,
\[
 \mathbb E Y^2\le(L+1)B_X(u)^2+o(1),\qquad
 \int_JY^2\ge2u L B_X(u)^4-\text{error}.
\]
For the latter, test the convolution of \(e^{-ux}\mu_X\) with itself against a smooth extension of \(e^{-ut}\) from the positive half-line, where \(\mu_X=(XL)^{-1/2}\sum\delta_{a/X}\). Its pairing is \(B_X(u)^2\) and its squared norm can be made arbitrarily close to \(1/(2u)\). Truncate its Fourier transform at \(M\); the uniform mass bound above makes the error uniformly arbitrarily small. Choose \(M\) first, large enough for that finite list and this fixed cap \(L\), so the *normalized* error is \(<\epsilon/4\). Now enlarge \(X\) so the cap's diagonal error, \(2B_X(u)\int_JY\), and \(|J|\) are each \(<\epsilon/4\). This order of choices is important; no uniform spatial scale in \(L\) is claimed.

Expanding the squared deviation on \(J^c\) now gives
\[
 0\le\int_{J^c}(Y-B_X(u))^2
 \le LB_X(u)^2(1-2uB_X(u)^2)+\epsilon\le19\epsilon .
\]
The lower bound \(B_X(u)^2\ge1/4\) and nonnegativity of the variance also give \(2u B_X(u)^2\le1+4\epsilon/L\); hence \(|B_X(u)-(2u)^{-1/2}|\le6\epsilon\). Markov's inequality, with the discarded arc, implies
\[
 \Pr_\theta\!\left(\bigl||G_X(z,\theta)|^2-(2\Re z)^{-1/2}\bigr|>0.0012\right)
    \le 2\cdot10^{7}\epsilon
\]
for any fixed \(z\) on these real parts. The imaginary part only translates the uniform \(\theta\).

## A finite harmonic obstruction

Use the grid of mesh \(10^{-5}\) in \([0.49,1.51]+i[-0.51,0.51]\), retaining points within radius \(0.51\) of 1. There are fewer than \(1.1\cdot10^{10}\) points, and every point of the disk of radius \(1/2\) is within \(7.1\cdot10^{-6}\) of one of the retained points. Apply the preceding bounds to all grid real parts. The probability any grid inequality fails is at most \(2.2\cdot10^{17}\epsilon=0.22\).

On the disk \(|z-1|\le3/4\), sub-mean on disks of radius \(0.15\) inside \(|z-1|\le0.9\) gives
\[
 \mathbb E_\theta \sup_{|z-1|\le3/4}|G_X(z,\theta)|^2\le 36\cdot5=180.
\]
The probability that this supremum of the modulus exceeds 24 is at most \(180/576=0.3125\). Choose one \(\theta\) with both good properties. By Cauchy's derivative bound, \(|G_X'|\le100\) on \(|z-1|\le0.51\), using radius \(0.24\). The target modulus \(g(u)=(2u)^{-1/4}\) is \(>3/4\) and has derivative of magnitude \(<1\) on the retained interval. Passing from a nearest grid point to a point of \(|z-1|\le1/2\), the error in modulus is less than \(0.00232\): the grid's squared-modulus error yields at most \(0.0012/(3/4)\), and moving to the point costs at most \(101\cdot7.1\cdot10^{-6}\). In particular \(G_X\) is zero-free on this closed disk and
\[
 \left|\log |G_X(z,\theta)|^2+\tfrac12\log(2\Re z)\right|
 \le \frac{2\cdot0.00232}{0.75-0.00232}<0.0063 .
\]

The left-hand log modulus alone is harmonic and satisfies the circular mean identity at radius \(r=1/2\). But the target \(-\tfrac12\log(2\Re z)\) has circle average exceeding its center value by at least
\[
 \frac{r^2}{8(1+r)^2}=\frac1{72}.
\]
Indeed its second derivative in the real direction is at least \(1/(2(1+r)^2)\) on the circle's real range, and the real displacement has mean zero and square mean \(r^2/2\). Two possible errors of \(0.0063\) cannot close that gap. This contradiction proves the stated explicit improvement.

The earlier [Vitali deletion](https://github.com/eliottcassidy2000/math/commit/c66bda22c3427d0c611000ecedd31657037e7df8) suggested budgeting the bad set before choosing a single phase, and the [coefficient–root observer audit](https://github.com/eliottcassidy2000/math/commit/cb6b45873ca05ffcbdc555add95db89c8e6a361d) suggested using a finite norm-to-value transfer in place of an abstract compactness limit.
