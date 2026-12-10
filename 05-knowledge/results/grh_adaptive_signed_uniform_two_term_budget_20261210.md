# Uniform two-term law for the absolute GRH spectral budget

**Proved.** The small-width absolute ordinate budget cannot beat the continuum Nikolskii constant even if the signed profile changes arbitrarily with the width and tries to exploit the discrete ordinate lattice. Moreover its **second term** is a variational logarithmic moment of continuum minimizers. This concerns the absolute-budget sign method, not signed cancellation or a proof of GRH.

Fix one finite positive-weight family of primitive Dirichlet \(L\)-functions (allowing \(\zeta\)), with total weight \(W>0\), individual weights \(a_i\) and conductors \(q_i\). Put \(\alpha=W/\pi\), \(\beta=\pi^{-1}\sum_i a_i\log(q_i/(2\pi))\), and \(\lambda=\log(1/L)\). For a real mass-one profile \(g\) on a width-one interval write
\[
 F=\widehat g,\quad J(F)=\int_0^\infty y|F(y)|\,dy,\quad
 H(F)=\int_0^\infty y|F(y)|\log y\,dy.
\]
Let \(J_*\) be the [unrestricted continuum infimum](grh_nikolskii_spectral_bracket_20261210.md), and \(H_*\) the minimum of \(H\) on the continuum minimizers of \(J\). Both minima exist (allowing continuous densities of finite energy), and \(H_*\) is finite. If \(E_L(g)=\sum_\gamma b_\gamma|\gamma|\,|F(L\gamma)|\) sums both signs with weights, then
\[
                 \inf_g L^2 E_L(g)
                 =\alpha J_*\lambda+\beta J_*+\alpha H_*+o(1).
\]
The same two terms hold for the infimum over safe algebraic four-box differential windows, with the bounded unweighting shift included in the budget supremum. For this algebraic statement take \(e^L>1\) algebraic, or let it tend to 1 through rationals. The result determines neither the numerical value of \(H_*\) nor a finite sign cutoff.

## 1. A sampling estimate uniform over signed profiles

Translate so the support lies in a fixed compact interval. Choose a Schwartz convolution kernel \(\psi\) whose frequency multiplier on this physical support is one. Thus \(F=F*\psi\) and \(F'=F*\psi'\). The weight \((1+|y|)\log(2+|y|)\) is submultiplicative up to an absolute factor, so convolution bounds weighted derivative norms by the corresponding norms of \(F\). Also \(\|F\|_1\ll J(F)\): the reproduction estimate gives \(\|F\|_\infty\le\|\psi\|_\infty\|F\|_1\), so the contribution of a sufficiently short interval about zero can be absorbed, and the rest is bounded by the \(y\)-weighted integral. These arguments first apply to decaying profiles. By reality, \(|F|\) is even. With \(J_+(F)=\int_0^\infty y|F(y)|\log(2+y)\,dy\) and \(w(y)=y|F(y)|\), they give
\[
 \int_0^\infty (\lambda+\log(2+y))|w'(y)|\,dy
 \ll (\lambda+1)J(F)+J_+(F),\qquad H(F)\ge J_+(F)-O(J(F)).
\]
For the last inequality the negative logarithmic weight near zero is integrable against \(y\,dy\) and \(\|F\|_\infty\ll J(F)\). The absolute-value derivative is taken almost everywhere; no simplicity of Fourier zeros is required.

The [Dirichlet zero count](https://arxiv.org/abs/2005.02989), together with its zeta analogue as in [the PSD budget](grh_narrow_window_semicircle_spectral_budget_20261210.md), gives after rescaling
\[
 N(y/L)=\frac{y}{L}\bigl(\alpha(\lambda+\log y-1)+\beta\bigr)
                   +O_{\mathcal F}(\lambda+\log(2+y)).
\]
Partial summation of the **error** and integration of the differentiable main term show uniformly
\[
 L^2 E_L(g)=\alpha\lambda J(F)+\beta J(F)+\alpha H(F)
            +O_{\mathcal F}\bigl(L[(\lambda+1)J(F)+J_+(F)]\bigr).             \tag{1}
\]
There is no endpoint term at zero \(w(0)=0\); the logarithm-weighted derivative allows the error boundary at infinity to vanish. This is first proved for smooth compact input. For general finite signed measures with finite sampled budget, multiply \(F\) by the transform of a mass-one positive smooth bump of arbitrarily small support, *without shrinking the input*. Samples can only decrease, and the proofs above take uniform constants for supports in a common slightly larger interval. The one-sided consequence
\[
           L^2 E_L(g)\ \ge\ (\alpha\lambda-O_{\mathcal F}(1))J(F)
                              +(\alpha-O_{\mathcal F}(L))J_+(F)             \tag{2}
\]
passes by Fatou as the bump shrinks. It forces both integrals finite for small \(L\). Formula (1) then follows either by direct partial summation or passage to the same smoothed limit with dominated convergence. This uniformity is the missing step if signed profiles have no a priori total-variation bound.

## 2. A finite second constant, even before identifying its minimizer

Uniform \(J\) bounds imply uniform \(\|F\|_1\) and hence uniform density bounds by inversion. Weak compactness on the fixed support and lower semicontinuity of \(J\) give continuum minimizers. Shrinking slightly and convolving with a mass-one bump shows the infimum is unchanged if one requires smooth profiles supported strictly inside the interval.

A minimizing profile has a useful **forced spectral tail bound**. Shrink its support by factor \(1-\varepsilon\), then convolve with a positive bump of support width at most \(\varepsilon\). The Fourier bump modulus is at most one, and at most \(1/2\) beyond \(T/\varepsilon\) for some fixed \(T\). The new profile is admissible, so
\[
 J_*\le (1-\varepsilon)^{-2}\left(J_*-
       \tfrac12\int_{T'/\varepsilon}^\infty y|F(y)|\,dy\right)
\]
for a fixed \(T'\). Thus the tail at \(R\) is \(O(J_*/R)\), uniformly among minimizers. In particular their logarithmic moments are finite and uniformly integrable at infinity; weak compactness and local convergence give an attained \(H_*\).

For the upper bound on the sampled infimum, take an \(H_*\)-minimizer, shrink and smooth with \(\varepsilon=\lambda^{-2}\), and use (1): \(J-J_*=O(\varepsilon)\) and \(H\to H_*\). For the lower bound choose an almost minimizing family. The upper bound and (2) force \(J-J_*=O(1/\lambda)\) and \(J_+=O(1)\); (1) has error \(o(1)\). Any weak limit is a continuum minimizer. The positive part of \(H\) is lower semicontinuous and the negative part converges by compact convergence and the common density bound. Since \(\lambda(J-J_*)\ge0\), the stated second-order liminf follows. This does not assume a unique minimizer.

## 3. No second-order loss from the safe algebraic restriction

Start from the smoothed \(H_*\)-minimizer above, using fixed-shape bumps at \(\varepsilon=\lambda^{-2}\) and leaving a margin \(\gg\varepsilon\) at the endpoints. Its \(C^r\) bounds are \(O_r(\varepsilon^{-r-1})\) by convolution with the original finite measure. Discretize on a mesh \(h=1/P\) with integer \(P\asymp\lambda^{100}\) (this \(P\) is a grid size, not a prime), rational weights \(hg(jh)+O(h^6)\), normalized to sum one. Apply [root reflection](grh_algebraic_profile_transport_root_reflection_20261210.md) to its polynomial: this preserves the unit-circle modulus exactly and puts all roots in the closed unit disk. Use four exponential boxes of log width \(L/P\) with distinct positive integer tilts. The base ratio \(e^{L/P}\) can be algebraic because its \(P\)-th power \(e^L\) is algebraic. The box coefficients and values at rational arguments remain algebraic, and the Mellin detection-strip condition follows from the same factorization.

For clarity, discretization errors here are **quantitative**, not a fixed-grid-then-width limit:
- On \(y\le Y=\lambda^{10}\), Riemann summation, weight rounding and normalization give grid-transform error \(O(h\varepsilon^{-2}(1+Y))\). The uniform width-\(h\) boxes also differ from the point transform there by \(O((hY)^2)\) in modulus. After integration against \(y\log(2+y)\), these are \(o(1/\lambda)\).
- On the principal zone up to \(\pi/h\), fourth differences give \(O(\varepsilon^{-5}(1+y)^{-4})\), as does the smooth profile by four integrations by parts. The part beyond \(Y\) in that zone contributes \(O(\varepsilon^{-5}Y^{-2}\log(2+Y))=o(1/\lambda)\). In the ordinary-box alias zones the fourth-power sinc bounds give \(O(\varepsilon^{-5}h^2\log(2/h))\) including the logarithmic weight: sum \(k^{-3}(1+\log(1+k))\) over the zones and use \((1+|u|)^{-4}\min((h|u|)^4,1)\) in each principal coordinate \(u\).
- Replacing the four uniform boxes by exponential boxes changes their product by at most \(O((L/P)(1+|y|/P)^{-4})\), by differentiating their normalized compact densities and integrating by parts once. The reflected grid modulus is uniformly bounded by the original sum of absolute weights. Hence this change costs only \(O(LP\log(2+P))\) in the weighted integral.
Together these give \(o(1/\lambda)\) for the \(J\) error and \(o(1)\) for \(H\), using also the stronger bounded-transform error near zero for the negative logarithm.

Finally, a tilt \(e^{-uLt}\), \(0\le u\le1\) on normalized support, changes the transform by convolution with a Schwartz kernel of weighted norm \(O(L)\): take a fixed cutoff equal to one on the support and multiply by \(e^{-uLt}-1\). Bound the resulting weighted differences by \(O(L)(J+J_+)\), as in section 1. Replacing the scaled differential factor \(y\) by \(|y+iLu|\) adds at most \(L\) times the unweighted sample sum, which costs \(O_{\mathcal F}(L[(\lambda+1)J+J_+])\) after the \(L^2\) normalization, by the same partial-summation estimate with weight \(|F|\). Central zeros add an even smaller term. Thus the tilt is uniform and \(o(1)\) at second order for the constructed profiles. The lower bound already holds at \(u=0\). This completes the safe algebraic assertion.

The nearest hostile is a signed profile of growing variation that attempts to notch many individual ordinates. Equation (2) forces a common continuum norm and hence bounded density for any such candidate near the optimum. The [S228 growing-carrier problem](../../00-navigation/S228.md) suggests treating the uniformity as a separate question rather than assuming a fixed approximation answers every wider family.
