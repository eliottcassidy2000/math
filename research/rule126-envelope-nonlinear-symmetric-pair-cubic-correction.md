# The adaptive envelope witness has an exact cubic correction in the nonlinear model

The [all-depth adaptive lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/1f1c6325838646873c326d37156d1e05eb2aa2ac/abstract-concepts/rule126-adaptive-depth-reads-global-plateau.md) is linearized. Here is a finite-noise upgrade for **pairs with a fixed interior midpoint** in the law \(w+d/(k+b)\). The two laws have parameters
\[
 (w_0\pm\omega,\ d_0\pm\eta,\ b_0\pm\beta),\qquad d_0\ne0.
\]
Let the good-tail sample set be finite, with \(t_i=k_i+b_0>0\), individual error bands \(\mu e_i\) for \(e_i>0\), and evaluation cost for the quadratic leading coefficient as in the [exact finite-depth linear theorem](https://github.com/eliottcassidy2000/math/blob/cdc14a6c4a145956234409c0a948de28c3cc2ee8/research/euler-rule126-exact-local-saturation-and-bank-census.md). Suppose its cheapest interpolation triple is unique. In the Rule 126 application take the older tail left after withholding the \(2e\) deepest sites and use the certified eventual unique triple.

Let \(\lambda_i\) be the leading-coefficient Lagrange weights on that triple, and let \(P_\star\) interpolate its signed bounds \(\operatorname{sgn}(\lambda_i)e_it_i^2\). Put
\[
 A=\sum_{\rm triple}|\lambda_i|e_it_i^2,\qquad
 J=\sum_{\rm triple}|\lambda_i|e_i,\qquad c=P_\star(0).
\]
Then as \(\mu\downarrow0\), the largest possible half-separation in \(w\) for a pair with overlapping good-tail bands is
\[
 \mu A-\mu^3J\,c^2/d_0^2+O(\mu^5).
\]
In particular there is no quadratic loss. The statement is *local with midpoint fixed and sample depths fixed*. It is not an exact finite-noise minimax result for arbitrary unsymmetrized parameter pairs, and the error constants are not asserted uniform as the sample depths grow.

## Exact numerator and strict inactive inequalities

Half the difference of the laws is exactly
\[
 \omega+\frac{\eta t-d_0\beta}{t^2-\beta^2}
 =\frac{P(t)}{t^2-\beta^2},\quad
 P(t)=\omega t^2+\eta t-d_0\beta-\omega\beta^2.
\]
Thus overlapping good bands impose \(|P(t_i)|\le\mu e_i(t_i^2-\beta^2)\) as long as both denominators are positive.

The linear program for \(\mu=1,\beta=0\) has dual optimum the unique cheapest triple, so its polynomial maximizer is \(P_\star\). Every other inequality is strict there. Indeed if a fourth inequality is active, its signed evaluation can enter the optimal dual weights at small positive weight while the current three weights adjust. Feasibility follows from independence of the three evaluations; objective value stays constant by equality with the same primal polynomial. Continuing along that line eventually reaches a boundary (the level set of the positive weighted norm is bounded). This drops at least one old weight and produces another optimum on at most three sites, a contradiction.

## Attainment and the upper coefficient

For given small \(\beta\), interpolate on the marked triple the values \(\mu\operatorname{sgn}(\lambda_i)e_i(t_i^2-\beta^2)\). Call its leading and constant coefficients \(\omega(\mu,\beta)\), \(\gamma(\mu,\beta)\). The exact compatibility equation
\[
 d_0\beta+\omega(\mu,\beta)\beta^2+\gamma(\mu,\beta)=0
\]
has a unique small analytic solution by the implicit function theorem. The interpolants depend on \(\mu,\beta\) only as \(\mu\) times an even polynomial in \(\beta\); uniqueness makes the solution odd in \(\mu\). Therefore \(\beta=-\mu c/d_0+O(\mu^3)\) and \(\omega=\mu(A-J\beta^2)\). The remaining linear coefficient defines \(\eta\). The strict inactive margins persist for small noise, so this gives an actual pair and the asserted expansion.

Conversely the marked triple always bounds \(\omega\le\mu(A-J\beta^2)\). Only pairs at least as good as the constructed one need be considered. For such pairs the sum of the three Lagrange-weighted slacks from the linear bounds \(\mu e_it_i^2\) is \(O(\mu^3)\). Each Lagrange weight is nonzero and each slack nonnegative, so the three values differ from those of \(\mu P_\star\) by \(O(\mu^3)\). Interpolation gives \(P(0)=\mu c+O(\mu^3)\), while the upper bound already gives \(\beta=O(\mu)\). The exact numerator identity yields the same \(\beta=-\mu c/d_0+O(\mu^3)\). Substitution into the upper bound proves the matching cubic coefficient, including if \(c=0\).

For the outlier problem, allocate the omitted \(2e\) sites in two groups of \(e\): at each omitted site give one law's exact answer, so the other may count that group as outliers. At every tail site give a point in the overlap. This makes one literal transcript for the two nonlinear laws at all read sites and applies to adaptive selection from distinct physical sites. It does not address repeated independent outliers when a physical site can be reread.

The construction is about the public Rule 126 profile and its envelope, not the Rule 30 prize trace.
