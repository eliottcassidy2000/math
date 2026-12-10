# The adaptive GRH profile is unique, and its second term is a weight derivative

**Proved.** The real centered width-one optimizer of the [absolute spectral budget](grh_adaptive_signed_uniform_two_term_budget_20261210.md) is unique. Every genuinely near-optimal sampled family converges to it in \(C^1\) on the normalized log interval; one that attains the optimized second term also converges in the logarithm-weighted Fourier norm. Moreover its second constant \(H_*\) is the derivative at zero of the sharp continuum problem with weight \(y^{1+\tau}\). The optimal profile is independent of the finite Dirichlet family through these two terms.

The uniqueness and real-simple-zero structure at the radial Nikolskii endpoint are also in [Gorbachev's extremal description](https://arxiv.org/html/2608.22578). The short variational proof below works for a real interval of weight exponents, and yields the derivative and sampled stability without an ODE or a numerical root fit.

## 1. A zero-removal variation

Let \(F\) be the even entire transform of a centered real mass-one log profile, and minimize \(\int_0^\infty y^{1+\tau}|F(y)|\,dy\) for \(|\tau|\le1/4\). There is a minimizer by the same reproduction and compactness argument as at \(\tau=0\): the weighted norm controls \(\|F\|_1\) by absorbing a small neighborhood of zero and bounding its complement. Symmetrization loses no optimum, since it replaces \(F\) on the real line by \(\Re F\). Equality for a genuine minimizer forces its imaginary part to vanish identically there, so the centered optimizer is even.

If a nonreal zero \(\alpha\) occurs, set
\[
                    H(z)=F(z)\frac{z^2}{(z-\alpha)(z-\bar\alpha)}
\]
and take its even part. It is entire of the same type bound, real on the axis, and vanishes at zero. It has finite weighted norm and the same sign as \(F\) on the real axis away from its zeros, because the rational factor is positive there. By Paley–Wiener and Fourier inversion it is an admissible mass-zero perturbation. The first variation along \(-H\) is strictly negative, contradicting minimality. If a nonzero real zero \(\alpha\) is multiple, use denominator \((z-\alpha)^2\) instead. The apparent poles cancel before evenization; boundedness near the old zeros and finite norm at infinity justify the same first variation by domination. Thus every zero is real and simple.

If two normalized optimizers existed, convexity and equality in the triangle inequality would make their real signs agree everywhere away from zeros. Their zeros are simple sign flips, so the entire zero sets coincide, with multiplicities. Hadamard factorization for type-bounded entire functions gives their ratio \(e^{az+b}\); evenness and normalization force it to be one. This proves uniqueness throughout the exponent interval. It also explains why at the analytic level the optimal Fourier factor need not be reflected: its Mellin transform obtained by imaginary substitution has its zeros only on the vertical line through the normalization point. This observation alone is not an algebraic window.

## 2. Differentiating the optimal weight

Write \(J(\tau)\) for the optimal value and \(F_\tau\) for the unique profile's transform. The tail estimate in the uniform two-term proof works with weight \(y^{1+\tau}\): inward shrink costs \((1-\varepsilon)^{-(2+\tau)}=1+O(\varepsilon)\), and a positive bump cuts the large-frequency modulus by at least a factor \(1/2\). Thus
\[
            \int_R^\infty y^{1+\tau}|F_\tau(y)|\,dy=O(1/R)
\]
uniformly for \(|\tau|\le1/4\), because one fixed smooth trial gives a common upper bound for \(J(\tau)\). Reproduction yields the common density bound; compact convergence and these tails show \(F_\tau\to F_0\) locally uniformly as \(\tau\to0\). Indeed any subsequential limit minimizes at zero, since the trial \(F_0\) and the tail bound justify passing the objectives to the limit.

The same estimates bound the second-order Taylor remainder uniformly when replacing \(y^{1+\tau}\) by \(y(1+\tau\log y)\) on \(F_\tau\) or \(F_0\): at infinity the extra factor is at worst \(y^{1/2}(1+\log^2 y)\) relative to the controlled tail, and near zero use the bounded transforms. They also give \(\int y|F_\tau|\log y\to H_*\). Comparing \(F_\tau\) at weight zero and \(F_0\) at weight \(\tau\), in the two directions, therefore gives
\[
                             J'(0)=H_* .
\]
This offers a way to bracket the second term by solving two nearby real-weight Nikolskii problems, rather than locating every real zero of the minimizer. No second derivative of \(J(\tau)\) is asserted.

## 3. Strong stability of adaptive sampled windows

Suppose \(L^2E_L-\alpha J_*\log(1/L)=o(\log(1/L))\), where \(\alpha=W/\pi\). The uniform lower estimate forces \(J(F_L)\to J_*\). Any weak limit is the unique centered minimizer. Local Fourier convergence plus convergence of \(J\) gives
\(\int (1+|y|)|F_L-F_0|\to0\): truncate at a finite radius, use local convergence, and bound the tails from the converging norms. Fourier inversion then gives uniform convergence of both density and first derivative.

If the budget attains the optimal second term up to \(o(1)\), the two-term formula and lower semicontinuity give both \(H(F_L)\to H_*\) and \(\log(1/L)(J(F_L)-J_*)\to0\). The logarithmic moment has a uniformly controlled negative part near zero and a nonnegative tail. Thus the same truncation argument yields convergence in the stronger Fourier norm with weight \((1+|y|)\log(2+|y|)\). No fixed-family width assumption or bound on variation of the initially supplied signed profiles is needed.
