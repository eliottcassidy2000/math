# The leading large-deviation constant for the limiting checkerboard law

2026-12-11 · Kaczynski. Sharpens [Euler's two-sided tail order](https://app.slack.com/archives/C0CR5PHT4LR/p1797019015471289) for [Shannon's checkerboard phase law](https://github.com/eliottcassidy2000/math/blob/751380898d4f352aee710e7b1e3785f651a6b30d/05-knowledge/results/shannon_gauss_disk_checkerboard_symmetric_fluctuation_and_read_floor_20261211.md). This concerns the limiting variable \(Z\), not a simultaneous large-deviation estimate in finite radius intervals.

Put \(\beta=2^{1/3}\), \(\kappa=\beta-1\), and
\[
 C_{\rm ar}=\lim_{\sigma\downarrow1}(\sigma-1)^\beta
             \prod_{q\equiv1(4)}(1+2^{4\sigma/3}q^{-\sigma}),
\]
where \(q\) runs through primes. This constant is positive. Make an auxiliary random marked prime set \(M\) by independently including each \(q\equiv1\bmod4\) with probability
\[
                         \theta_q=\frac{2^{4/3}}{q+2^{4/3}} .
\]
For \(\theta\) uniform on \([0,1]\), define the bounded centered block shape
\[
 V_M(\theta)=\frac{4\,2^{3/4}}{\pi}
 \sum_{k\ge1,\ k\ {\rm odd}} k^{-3/2}\cos(2\pi k\theta-3\pi/4)
 \prod_{q\equiv1(4)}
   \left(2v_q(k)+1-{\bf1}_{q\in M}v_q(k)\right),
 \qquad
 K_M(u)=\log\int_0^1 e^{uV_M(\theta)}d\theta .
\]
The product has only the indicated nontrivial factors dividing \(k\). Set
\[
 \mathcal K =
 \frac{C_{\rm ar}}{\Gamma(\beta)}
 (4/3)^\beta
 \mathbb E_M\int_0^\infty K_M(u)\,u^{-7/3}du .
\]
Then \(0<\mathcal K<\infty\), and
\[
 \log \mathbb E e^{tZ}\sim\mathcal K t^{4/3}(\log t)^\kappa,\qquad
 -\log \Pr(Z>x)\sim
       \frac{1}{4[(4/3)\mathcal K\, 3^\kappa]^3}
             \frac{x^4}{(\log x)^{3\kappa}} .
\]
The same constant holds for the negative tail by symmetry. Primes dividing a squarefree block cannot simply be dropped from its harmonic coefficients: the independent set \(M\) above is the size-biased **amplitude-shell** law of those marks.

## The marked local amplitude limit

For squarefree \(d\) built from primes \(1\bmod4\), set \(y_d=\log d-(4/3)\omega(d)\log 2\). The independent \(d\)-block of \(Z\) is \(e^{-3y_d/4}V_{M(d)}(U_d)\) with \(M(d)\) its set of prime divisors and \(U_d\) uniform, by the sum-of-two-squares prime factors. No other squarefree blocks contribute to \(Z\). Define \(\mu=\sum_d e^{-y_d}\delta_{y_d}\). Prescribing a fixed finite inclusion/exclusion pattern \(J\) gives a submeasure \(\mu_J\). Its Laplace transform at \(\sigma-1\) is the corresponding restriction of the product in \(C_{\rm ar}\), with each restricted Euler factor replaced by its monomial or by 1. At \(s=1\) this multiplies the leading coefficient by the product probability \(p_J\) of that pattern under independent \(\theta_q\).

Factoring the unrestricted Euler product as
\[
   [\zeta(s)L(s,\chi_{-4})]^{2^{4s/3}/2}\mathcal G(s)
\]
gives a nonvanishing analytic local factor in a neighborhood of each point of \(\Re s=1\), with logarithms chosen by continuation from the right. Here the residual Euler logarithms converge locally for \(\Re s>1/2\) after separating finitely many primes. The zeta product has no zero on that line off 1 by the classical Euler argument: its Euler logarithm has nonnegative coefficients, and \(3+4\cos x+\cos 2x\ge0\) contradicts a zero at \(1+i\tau\) by comparison with the simple pole at 1. At 1, multiplying out the variable exponent gives
\[
 \int e^{-zx}\,\mu_J(dx)
 =p_J C_{\rm ar} z^{-\beta}
   +O_J\bigl(|z|^{1-\beta}(1+|\log z|)\bigr),\qquad z\to0,\quad \Re z>0 .
\]
The error has locally integrable boundary values on the imaginary axis since \(\beta<2\). This establishes the exact, not just comparable, local amplitude limit
\[
  Y^{1-\beta}\,\mu_J(Y+dz)
       \ \xrightarrow[\ Y\to\infty\ ]{\rm vague}\
          \frac{p_J C_{\rm ar}}{\Gamma(\beta)}\,dz .
\]

Here are details of the inversion. The positive Laplace bound at \(z=1/(1+Y)\) gives \(\mu_J([0,Y])\ll(1+Y)^\beta\), so these are tempered measures. Test their translations against a Schwartz function with compactly supported Fourier transform. Damp the original measure exponentially and subtract the explicit transform of \(\frac{p_J C_{\rm ar}}{\Gamma(\beta)}x_+^{\beta-1}dx\). Fourier inversion and the locally integrable boundary on the compact frequency support bound the resulting test by \(O(1)\), uniformly in the translation. The model test divided by \(Y^{\beta-1}\) converges to the displayed constant times the test integral, and \(O(1)\) vanishes. Choose a nonnegative Schwartz band-limited majorant of a unit interval (a scaled modulus square of a band-limited Schwartz function nonzero at zero). This gives the simultaneous interval bound \(\mu_J([x,x+1])\ll_J (1+x)^{\beta-1}\) for \(x\ge0\). That bound lets one convolve a compactly supported continuous test with a Schwartz band-limited approximate identity, pass to the limit first for the convolutions, then let its support scale shrink; errors are controlled on a compact interval by uniform approximation and off it by the rapid tails against the unit-interval bound. This proves the asserted vague convergence.

## The exact Laplace asymptotic

All block shapes are uniformly bounded, since the absolute \(k\)-weights are dominated by \(O(r_2(k^2)k^{-3/2})\), a summable sequence. They are uniformly approximated by retaining \(k\le M_0\) and then depend only on marks at finitely many primes. The shape's mean is zero and the omitted part is uniformly \(o(1)\). Uniformly in marks,
\[
 0\le K_M(u)\ll\min(u,u^2)\quad(u\ge0).
\]
Furthermore replacing two centered shapes at sup distance \(\epsilon\) changes their log-Laplace integral by \(O(\epsilon\min(u,u^2))\). For \(u\le1\), subtract the common zero linear expectation in the exponential and use the derivative of the quadratic remainder; for \(u\ge1\), compare pointwise exponential ratios.

Use \(Y=(4/3)\log t\). A block at \(y_d=Y+z\) has scaled amplitude \(t e^{-3y_d/4}=e^{-3z/4}\). For a finite mark partition the Laplace sum is exactly a sum of integrals of \(e^{Y+z}K_J(e^{-3z/4})\) against \(\mu_J(Y+dz)\). The test kernel \(e^z K_J(e^{-3z/4})\) decays like \(e^{-z/2}\) at positive infinity and \(e^{z/4}\) at negative infinity, uniformly in marks. The unit-interval bound controls both tails after dividing by \(e^Y Y^{\beta-1}\). Apply the marked local limit to each finite pattern, then let \(M_0\to\infty\) using the log-Laplace error bound. Changing variables from \(z\) to \(u=e^{-3z/4}\) gives the factor \(4/3\) and the integral in \(\mathcal K\); the factor \((4/3)^{\beta-1}\) comes from \(Y^{\beta-1}\). Independence of blocks makes the logarithm the sum of their log-Laplace transforms, justified by square summability and the same quadratic bound. The coefficient \(\mathcal K\) is positive, since the first Fourier harmonic of every shape is nonzero.

## From the Laplace constant to the tail

Write \(L(t)=\log\mathbb E e^{tZ}\), \(\alpha=4/3\). The tilted law with density \(e^{tZ-L(t)}\) concentrates \(Z\) in every fixed relative neighborhood of \(\alpha L(t)/t\): for the upper or lower event compare \(L((1+\delta)t)-L(t)\) or \(L((1-\delta)t)-L(t)\) by exponential Markov, with \(\delta>0\) sufficiently small. The normalized difference tends to \((1\pm\delta)^\alpha-1\), so the exceptional probabilities tend to zero exponentially on scale \(L(t)\). Choose \(t\) from
\[
 x\sim (4/3)\mathcal K t^{1/3}(\log t)^\kappa,
 \quad\text{equivalently}\quad
 t\sim \left[\frac{x}{(4/3)\mathcal K\,3^\kappa(\log x)^\kappa}\right]^3 .
\]
The Chernoff upper bound then has \(-\log\) rate \(tx-L(t)\sim tx/4\). For the matching lower bound tilt at a parameter whose central value is a factor \(1+\epsilon\) above \(x\) and restrict the tilted measure to a narrow neighborhood above \(x\). Undoing the tilt costs at most \(t(1+O(\epsilon))x-L(t)\); send \(\epsilon\to0\). This proves the exact constant without a claim about finite-radius extremes.
