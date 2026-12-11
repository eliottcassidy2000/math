# The second GRH window constant admits terminating rational certificates

**Proved.** For the unique normalized centered continuum minimizer \(F_*\), write
\[
  J_*=\int_0^\infty y|F_*(y)|\,dy,\qquad
  H_*=\int_0^\infty y|F_*(y)|\log y\,dy .
\]
Then \(42.83<H_*<91.66\). More importantly, there is a finite rational linear-program certificate procedure producing an interval of any prescribed positive length containing \(H_*\). It uses only the real optimizer and gives no assertion about signed zero cancellation or GRH. The displayed bracket is deliberately coarse; it is not a numerical fit to the extremizer.

## 1. Explicit frequency bounds on the actual optimizer

Use the [identification with the two-dimensional radial Nikolskii problem](grh_nikolskii_spectral_bracket_20261210.md). The lifted radial extremizer is also optimal for evaluation at zero in the full space of entire functions of spherical type at most one. Euclidean translation preserves that type and the real \(L^1\) norm. A point with absolute value greater than one would give a better normalized competitor by shifting that point to zero. Hence
\[
                         |F_*(y)|\le1
                         \qquad \text{for all real }y .
\]
For the measure \(d\nu(y)=y|F_*(y)|\,dy\) on the positive half line put \(T(R)=\nu([R,\infty))\). Shrink the normalized density by factor \(1-\varepsilon\) and convolve by the mass-one uniform box of width \(\varepsilon\). This retains support width one and mass one. After changing variables its cost is
\[
 (1-\varepsilon)^{-2}\int_0^\infty
   \left|\operatorname{sinc}\!\left(\frac{\varepsilon y}{2(1-\varepsilon)}\right)\right|
   d\nu(y).
\]
For \(x\ge5/2\), \(|\operatorname{sinc}(x)|\le 1/4\): on \([5/2,\pi]\) the sinc is decreasing, and \(\sin(5/2)<\cos(9/10)<5/8\) by \(\pi<16/5\) and the alternating cosine series. On \([\pi,4]\) use \(|\sin x|\le x-\pi\le x/4\), then \(1/x\le1/4\) beyond 4. Comparing to the optimizer with \(\varepsilon=5/(R+5)\) yields the explicit bounds
\[
 \frac{T(R)}{J_*}\le
 \min\!\left(1,\frac43\left[1-\left(\frac{R}{R+5}\right)^2\right]\right)
 \le \min(1,40/(3R)).
\]
In particular, for \(R\ge1\) the discarded log moment beyond \(R\) is at most \(40J_*(\log R+1)/(3R)\). The absolute moment below \(a\le1\) is at most \(a^2(1-2\log a)/4\). These bounds are for the optimizer, not for every nearly optimal trial.

For the numerical lower bound, fill \(d\nu\) up to density \(y\) from zero to \(\sqrt{2J_*}\). This has the same mass and minimizes an increasing log weight under the density cap: subtract the filled measure, then subtract the constant log at the cutoff, and the product has the same nonnegative sign on both sides. Its moment is \(J_*(\log(2J_*)-1)/2\). For the upper bound discard the negative part and integrate \(T(R)/R\) from 1 to infinity. The explicit envelope crosses 1 at \(R=5\), and substitution \(x=R/(R+5)\) gives
\[
 H_*\le J_*\left(\log 5+\tfrac43(\log2+\tfrac12)\right).
\]
Use \(28.24<J_*<28.64\). Both rational-decimal endpoints in the heading follow, for example, by summing 100 terms of \(\log x=2\sum_{i\ge0}u^{2i+1}/(2i+1)\), \(u=(x-1)/(x+1)\), with tail bounded by \(2u^{201}/(201(1-u^2))\) at \(x=2,5,353/200\); \(\log 56.48=5\log 2+\log(353/200)\).

## 2. Rational upper costs and linear outer approximations

[Uniqueness](grh_unique_profile_weight_derivative_stability_20261210.md) makes it possible to recover the log moment from certified coordinate ranges rather than optimizing a nonconvex upper objective with signed absolute values.

First obtain rational numbers \(b_n\downarrow J_*\) by dovetailing upper estimates for admissible finite rational sums of translates of a fourfold uniform box convolution. Use rational centers and widths, allow signed weights summing to one, keep all supports in the width-one interval, and include the initial rational bound \(28.64\). Each such transform is a trigonometric polynomial times a fourth power of sinc; rational quadrature and the explicit \(y^{-4}\) tail give any desired upper accuracy. These trials are cost-dense: start with a shrinking and smoothing of the optimizer leaving positive margin, then convolve by arbitrarily narrow fourfold boxes and replace its input by rational weighted point masses via Riemann sums. For **fixed** box widths the common integrable \(y|\operatorname{sinc}|^4\) bound justifies the grid limit; then let the box widths shrink. This is a diagonal enumeration, not a rate assumption on \(b_n\).

For each integer \(n\ge2\), use the piecewise linear interpolant \(g\) on a rational grid of pitch \(1/(2n^5)\) in \([-1/2,1/2]\). Constrain its free nodal values by
\[
 g\text{ real and even},\quad g(\pm 1/2)=0,\quad |g|\le3,\quad
 \operatorname{Lip}(g)\le10,\quad |\textstyle\int g-1|\le 10/n^5 .
\]
These are linear constraints. The actual optimizer density is continuous, zero outside the interval, and satisfies \(\|g_*\|_\infty\le\sqrt{2J_*}/\pi<3\) and \(\|g_*'\|_\infty\le J_*/\pi<10\) by Fourier inversion. For the first estimate, \(\int_0^\infty |F_*|\) is maximized for fixed first moment by filling \(|F_*|\le1\) from zero up, or compare masses by subtracting the cutoff constant as above. Its sampled interpolant fits all displayed constraints and is uniformly within \(10/n^5\) of \(g_*\).

At the rational left mesh points \(y_j=j/n^4\) in \([0,n)\), use rational linear approximations \(L_j(g)\) to the integral of \(g(t)\cos(y_jt)\), uniformly accurate to \(n^{-5}\) on the bounded nodal cube. These follow by integrating rational Taylor polynomials on the linear segments. Add auxiliary variables \(v_j\ge\pm L_j(g)\) and the constraint
\[
                  n^{-4}\sum_j y_j v_j\le b_n+20/n^2 .
\]
The optimizer interpolant is feasible. To check the allowance, any \(\|g\|_\infty\le3\) has \(|F|\le3\) and \(|F'|\le3/4\), so the Lipschitz constant of \(y|F|\) up to \(n\) is at most \(3+3n/4\); the Riemann error is at most \(n^{-3}(3+3n/4)\). The difference between the true transform of \(g_*\) and the rational transform of its interpolant is at most \(11/n^5\). These bounds give total error less than \(20/n^2\). The projection of this polyhedron on the nodal coordinates is compact and nonempty.

For any fixed rational query \(y\), minimize and maximize a rational Taylor form for \(F_g(y)\) over the same polyhedron. Widen both endpoints by \(11/n^5\). This interval contains \(F_*(y)\). Its width tends to zero: any sequence of feasible nodal interpolants has a uniformly convergent subsequence by the common bounds. The limit is admissible, including the exact mass. For any fixed cutoff \(T\), the truncated cost of the subsequence up to \(T\) is at most \(b_n+o(1)\), by restricting the same nonnegative quadrature to \(y_j<T\) and removing the explicit transform/mesh errors. Pass to the limit first in \(n\) and then in \(T\). The limit minimizes \(J\), so uniqueness identifies it with \(g_*\). This applies to both extrema of each query, proving the claimed shrinkage without assuming an effective modulus of stability.

## 3. Termination and the next test

Given the desired error, select \(a>0\) and \(R>1\) with the explicit two discarded contributions below the allocated tolerance. A fixed rational mesh on \([a,R]\) suffices, using the derivative bounds on \(F_*\) and the bounded derivative of \(y\log y\) there. Take absolute-value enclosures of the finitely many rational query intervals, and use interval rational quadrature for \(y|F_*|\log y\) on that mesh. The widths tend to the chosen quadrature tolerance and can therefore be certified small in finite time. Logarithms and the error budget can be bounded by rational series throughout. Repeating with increasing accuracy yields \(H_*\) to arbitrary precision, not merely a liminf formula or an uncontrolled sign reconstruction.

Two weak points remain explicit: this LP hierarchy is potentially large, and it preserves the absolute spectral budget, not the cancellations in the unsummed sign test. The first practical target is a small bracket by using the same reduction with a finite dual certificate. The [S247 conserved-charge interface](../../00-navigation/S247.md) motivates checking feasibility separately from individual coordinate bounds: a single valid transfer computation must still retain the mass coordinate.
