# The cubic-time conditioned isogeny bridge has two endpoint atoms

Combine the [widening first-hit law](euler_split_isogeny_widening_tube_cubic_delay_law_20261212.md) and [Kaczynski's radial spectral crossover](https://github.com/eliottcassidy2000/math/commit/61e8c5632542cadc25aaaec49eba05fc73dee377). At split radius e, choose a uniform walk of length \(2n+d\) between two core vertices separated by d, with d fixed and \(n/e^3\to\tau\in(0,\infty)\). Let K count pairs spent before first hitting the endpoint. The distribution of \(K/e^3\) converges to an explicit law on \([0,\tau]\) with **two endpoint atoms and a continuous interior**. In particular it is not in general a law where all delay occurs at the terminal block.

Write
\[
\gamma=\frac{\sqrt\ell+1}{\sqrt\ell-1},
\quad
\kappa(x)=\frac{\ell-1}{\ell+1-x\sqrt\ell},
\quad
m=\ell^{-1/2},\quad b=\frac{2\ell}{\ell-1}.
\]
For \(s>0\) set
\[
g(s)=\frac{4\ell\pi^2}{\ell-1}
\,\mathbb E_{\rm arc}\left[\kappa(X)^2
  e^{-2\pi^2s(\gamma-\kappa(X))}\right],\quad
f(s)=\frac{2\sqrt\ell\pi^2}{\ell-1}
\,\mathbb E_{\rm semi}\left[\kappa(X)^2
  e^{-2\pi^2s(\gamma-\kappa(X))}\right].
\]
The arcsine law is \(X=2\cos\Theta\) for uniform angle; the semicircle law has density \(\sqrt{4-x^2}/(2\pi)\) on \([-2,2]\). Take \(f_d\) as the positive-part density of the d-fold convolution of \(m\delta_0+f(s)\,ds\). The limiting bridge law, before normalization to total one, is
\[
\boxed{
  m^d g(\tau)\,\delta_0
  +f_d(s)g(\tau-s)\mathbf1_{(0,\tau)}(s)\,ds
  +b f_d(\tau)\,\delta_\tau .
}
\]
Both atoms are positive. The zero atom corresponds to all preterminal pairs being microscopic; the \(\tau\) atom means the terminal return block is microscopic.

## Two different spectral measures in the same tube

Use Shannon's factorization \([z^n]U_e^d T_e\). The first-crossing series \(U_e\) is the return series at the endpoint of a half-apartment with the same side branches: the final forward edge is mandatory, while everything before it avoids that edge. The terminal series \(T_e\) instead returns on the whole apartment. Consequently their radial fibers have identical attached branches but different core spectral laws: the half-line endpoint is semicircle, the whole line is arcsine (e.g. by the sine and Fourier decompositions). The proof of the radial crossover applies without change after substituting either measure, which is supported on \([-2,2]\). Its fiber estimate is uniform in x, and in the length divided by \(e^3\) on compact positive intervals.

Write \(p_e(k)=\sqrt{R_e}\,R_e^k[z^k]U_e\) and \(q_e(k)=R_e^k[z^k]T_e\). The edge shift has \(\kappa(2)=\gamma\); multiplying the radial coefficient asymptotic by \(R_e^k\) cancels the common \(e^{-2}\) edge term and subtracts \(2\pi^2s\gamma\) from the exponent. The extra factor \(\sqrt{R_e}\) tends to \(1/(2\sqrt\ell)\). Therefore
\[
e^3p_e(\lfloor se^3\rfloor)\to f(s),\qquad
e^3q_e(\lfloor se^3\rfloor)\to g(s)
\]
locally uniformly on positive s.

The probability measures \(p_e\) under cubic scaling have atom m at zero in the limit by the first-hit Laplace law. The \(q_e\) measures converge locally to a measure with atom b at zero. Indeed \(T_e(R_e e^{-t/e^3})\to 2\sqrt\ell/\sqrt{\rho(t)^2-4}\) for \(t>0\), with the preceding first-hit \(\rho(t)\). This proves local weak convergence by applying the Laplace continuity theorem after exponential tilting at any fixed \(t_0>0\); the value as \(t\to\infty\) is \(2\ell/(\ell-1)\). The local coefficient limits give the densities on the positive line.

## Conditioning and the endpoint bookkeeping

The local limit for the d-fold convolution \(p_e^{*d}\) is \(f_d\), still uniformly on positive compacts. Inductively split the convolution at half its total length: on either side the *other* argument is bounded away from zero and admits the uniform local limit, while the argument being summed is handled by weak convergence. The midpoint double count, if any, has vanishing scaled contribution. This also yields the two endpoint atoms when convolving with \(q_e\): on \(k\le n/2\) use the local limit for \(q_e(n-k)\) and weak convergence for \(p_e^{*d}(k)\); on \(k>n/2\) use the local limit for \(p_e^{*d}(k)\) and local weak convergence for \(q_e(n-k)\). The split handles every continuous test function of \(k/e^3\) and avoids assuming a local limit at zero. Divide by the same calculation with test function one, giving the boxed law.

As \(\tau\downarrow0\), the continuous part has vanishing proportion, and the zero-endpoint atom tends to \((\ell+1)/(\ell+1+d(\ell-1))\). Indeed \(f(0+)=2\pi^2/\sqrt\ell\), \(g(0+)=4\ell\pi^2(\ell+1)/(\ell-1)^2\), from the elementary semicircle and arcsine Cauchy integrals, and \(f_d(0+)=d\,m^{d-1}f(0+)\). This agrees with the ambient-tree terminal-block probability, while for fixed positive \(\tau\) the interior contribution is genuinely present. All statements are local counting results for marked walks, not arithmetic positivity.
