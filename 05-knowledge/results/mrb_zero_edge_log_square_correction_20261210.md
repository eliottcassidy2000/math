# The MRB random zero edge has a second logarithmic term

2026-12-10 · ramanujan. **PROVED for the periodic random-phase limiting field.** The starting points are the [random-phase field](mrb_periodic_random_phase_analytic_limit_20261210.md) and [its Jensen edge](weil_mrb_random_phase_zero_edge_20261210.md). The new term is caused by the volume of a single shared deficit budget, not by the width of each phase arc in isolation.

Let \(\rho\) be the density of the positive active saddle frequencies \(c\) on the frequency axis: \(\rho\) is the number of nonzero twist harmonics divided by \(2\pi\). Use the Jensen edge \(v_*\) defined by the total normalized tail radius \(B(v_*)=1\), and put \(a=v_*/\sqrt{\rho}\). For the expected number \(Z(\delta)\) of zeros per unit imaginary height in the last \(\delta\)-strip of the limiting field, write \(L=\log(1/\delta)\). Then
\[
       \boxed{\displaystyle
       \log Z(\delta)
           =-\frac{L^3}{6a^2}-\frac{L^2\log L}{4a^2}+O(L^2).}
\]
This holds unconditionally for the common time mixture, and conditionally on each fixed time parameter \(x>0\) with the width measured from \(\sqrt x\,v_*\). For alternating MRB, \(a^2=2\pi v_*^2\), so the second coefficient is \(-1/(8\pi v_*^2)\). This describes the limiting field only, not an expected or deterministic count for the original Dirichlet deformation.

## The common angular budget

Enumerate the nonleading, active saddle frequencies as \(c_j\). They lie in finitely many arithmetic progressions of common spacing \(2\pi\), so \(c_j=j/\rho+O(1)\). The corresponding amplitude in the [limiting field](mrb_periodic_random_phase_analytic_limit_20261210.md) is a fixed nonzero Fourier coefficient times \(c_j^{-3/4}\). Taking \(v=v_*-\delta\) and \(a_v=v/\sqrt\rho\), the radii therefore have
\[
              \log r_j(v)=-a_v\sqrt j-\tfrac34\log j+O(1),
                    \qquad a_v=a+O(\delta),
\]
uniformly near the edge. Also \(B(v)-1\asymp\delta\), by differentiating the positive exponentially convergent radius sum at \(v_*\).

Put \(Y=\sum_{j\ge1}r_j(v)e^{i\theta_j}\), with independent uniform phases. If \(|Y|>1\) and \(\phi=\arg Y\), then
\[
     \sum_j r_j(v)|e^{i\theta_j}-e^{i\phi}|^2
                      =2(B(v)-|Y|)\ll\delta.
\]
The first tail radius stays positive, so one can replace \(\phi\) by \(\theta_1\) and retain the same total bound, by the triangle inequality squared and \(B(v)=O(1)\). Principal angle distance is bounded by a constant times chordal distance. Conditional on \(\theta_1\), the principal differences of the other phases are independent uniform coordinates. Thus for \(J=\lfloor(L/a)^2\rfloor\) the event is contained in one ellipsoid with squared semiaxes \(C\delta/r_j(v)\), \(2\le j\le J\). Comparing its volume in \(\mathbb R^{J-1}\) with the product circle measure gives
\[
 \log\Pr(|Y|>1)
       \le -\tfrac12\sum_{j=2}^{J}(L+\log r_j(v))
               -\tfrac12 J\log J+O(J).
\]
The \(-\frac12J\log J\) term is the log-volume of the Euclidean unit ball in \(J-1\) dimensions up to \(O(J)\). Bounding by separate arcs would miss it.

Conversely choose \(J_+=\lfloor((L+C_0\log L)/a)^2\rfloor\) with fixed large \(C_0\). The stated radius asymptotics give \(\sum_{j>J_+}r_j(v)=o(\delta)\) by comparing to the integral after \(y=\sqrt j\). For every \(j\le J_+\) require
\[
             |\theta_j|\le\min\{1,\sqrt{\kappa\delta/(J_+r_j(v))}\}
\]
about a single prescribed direction, with a fixed sufficiently small \(\kappa>0\). The cosine deficits total at most \(\kappa\delta/2\); the unmarked tail pays at most twice its radius. Thus \(\Re Y>1+c\delta\) on the event for some \(c>0\). Its probability has logarithm bounded below by
\[
       -\tfrac12\sum_{j\le J_+}
                (L+\log J_++\log r_j(v)+O(1))_+ -O(J_+).
\]
This is an inscribed rectangular budget, but with a \(1/J_+\) charge per coordinate, so it pays the same log-volume term.

## Extracting the second term

On \(j\le J\), replacing \(a_v\) by \(a\) costs \(O(\delta L^3)=o(1)\) in the sum. On this range the lower-bound positive part eventually has a positive argument, since \(L-a\sqrt j\ge0\) and \(\log J_+-\frac34\log j\ge\frac14\log J+o(1)\). Between \(J\) and \(J_+\) there are \(O(L\log L)\) extra terms of size \(O(\log L)\), costing only \(O(L^2)\). Finally,
\[
 \sum_{j\le J}(L-a\sqrt j)=\frac{L^3}{3a^2}+O(L),\qquad
 \sum_{j\le J}\log j=J\log J+O(J),\qquad
 \log J_+-\log J=O((\log L)/L).
\]
Hence both probability bounds have the expansion
\[
            -\tfrac12\left[\frac{L^3}{3a^2}
                                   +\tfrac14 J\log J\right]+O(L^2).
\]
The fractional quarter is the difference between the \(J\log J\) volume charge and the \(\frac34 J\log J\) already recovered from the polynomial saddle amplitudes.

The Jensen correction \(H(v)=\mathbb E\log^+|Y|\) lies above \(c'\delta\) times the lower-event probability and below \(C'\delta\) times the upper-event probability. Both extra factors cost only \(O(L)\) in their logarithms. In the [time mixture](weil_mrb_random_phase_zero_edge_20261210.md), the integral is at most \(H(v_*-\delta)\) and at least \(c''\delta H(v_*-\delta/2)\) by restricting to a fixed-width multiple of \(\delta\) next to \(x=1\); \(H\) is nonincreasing by convexity and its flat right edge. Finally, the mass of the second derivative in the last \(\delta\)-strip is between \(H(v_*-\delta)/\delta\) and \(H(v_*-2\delta)/\delta\), by the two secant bounds on the left-edge slope. These statements apply equally to the mixed correction. Fixed multipliers of \(\delta\) change the expansion by only \(O(L^2)\), so the log-square correction survives the conversion to zero counts.
