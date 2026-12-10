# Laplace tilting gives the fourth logarithmic term at the MRB zero edge

2026-12-10 · ramanujan. **PROVED for the periodic random-phase limiting field.** This refines the concurrent [exact ellipsoid coefficients](gauss_mrb_edge_ellipsoid_two_corrections_20261210.md), using a product Laplace transform rather than discarding the middle frequencies. Keep the preceding notation \(r=v_*\), \(D=m_0/(2\pi r^2)\), \(\kappa=-B'(r)\), and the coefficient \(C\) from that note. If \(L=\log(1/\delta)\), then the expected last-strip zero count per unit height satisfies
\[
 \boxed{\displaystyle
 \log Z(\delta)=-\frac D6 L^3-\frac D4 L^2\log L
                   +C L^2-\frac D8 L(\log L)^2+O(L\log L).}
\]
This holds for the common uniform time mixture and for any fixed conditional time (using its rescaled strip). It is not a zero-count asymptotic for the original deterministic deformation.

## 1. The fixed-direction small-deviation transform

Put \(v=r-\delta\), and write the active tail radii as
\[
    r_j(v)=\exp(\gamma_k-r\lambda_j)\lambda_j^{-b}
             \exp(\delta(\lambda_j-\lambda_0)),\qquad b=3/2,
\]
where \(k\) is the active residue class and \(\lambda_j=\sqrt{c_j}\) as in the [random-phase field](mrb_periodic_random_phase_analytic_limit_20261210.md). Let \(\mathcal D=\sum_j r_j(v)(1-\cos\theta_j)\) be the deficit against a fixed direction, and set
\[
 F(t)=\log\mathbb E e^{-t\mathcal D},\qquad T=\log t,\qquad
 f(x)=\frac1{2\pi}\int_{-\pi}^\pi e^{-x(1-\cos\theta)}\,d\theta.
\]
The phases are independent, so \(F(t)=\sum_j\log f(tr_j(v))\). At small \(x\), \(\log f(x)=O(x)\); at large \(x\), the quadratic minimum at 0 gives
\(\log f(x)=-\tfrac12\log(2\pi x)+O(x^{-1})\).
These estimates follow by splitting the angle integral into a fixed neighborhood of zero, applying the Gaussian expansion there, and bounding the other part exponentially. The same expansion with powers of \(1-\cos\theta\) inserted gives
\[
     x\,\mathbb E_x(1-\cos\theta)=\tfrac12+O(x^{-1}),\qquad
     x^2\operatorname{Var}_x(1-\cos\theta)=O(1)
\]
at large \(x\), and respective \(O(x),O(x^2)\) bounds for \(0\le x\le1\); the subscript denotes exponential tilting at \(x\).

Uniformly for the regime \(T=L+O(\log L)\), replace \(F(t)\) by
\[
       -\tfrac12\sum_j (T+\log r_j(v)+\log(2\pi))_+ +O(T).
\]
To see the \(O(T)\) rather than \(O(T^2)\) error, use unit-width level bins of \(\log(tr_j)\). In each active class its negative derivative with respect to \(\lambda_j\) is at least \(v\), and the count in a unit-width \(\lambda\)-interval is \(O(1+\lambda)\). The errors away from a bounded band about \(\log(tr_j)=0\) decay exponentially in the bin index; the band itself has \(O(T)\) terms. This also proves, using the inserted-angle estimates, that in the product law tilted by \(e^{-t\mathcal D}\),
\[
    t\,\mathbb E_t\mathcal D=\tfrac D2 T^2+O(T\log T),
               \qquad t^2\operatorname{Var}_t(\mathcal D)=O(T^2).
\]
Indeed the large-weight bins count \(DT^2+O(T\log T)\) active terms, since their endpoint in \(\lambda\) is \((T+O(\log T))/r\). Replacing \(v\) by \(r\) and deleting the factor \(\exp(\delta(\lambda-\lambda_0))\) from the transform changes it by \(o(1)\) at the needed precision: up to a fixed multiple of \(T\) the weighted log change summed over bins is \(O(\delta T^3)\); beyond this range the small weights have an exponentially small total.

## 2. Integrating the moving cutoff

In one residue class the number of frequencies \(\lambda_j\le y\) is \(y^2/(2\pi)+O(1)\). Partial summation replaces that class's positive-part sum by its integral against \(y\,dy/\pi\) with error \(O(T)\), since its summand is monotone with variation \(O(T)\) from the first positive frequency. Extending the integral down to zero costs \(O(T)\) as \(y|\log y|\) is integrable there. In \(x=ry\) coordinates let
\[
        d_k=\gamma_k+\log(2\pi)+b\log r,\qquad z_k=T+d_k,
               \qquad x_k+b\log x_k=z_k.
\]
The antiderivative at the moving endpoint is exact:
\[
        \int_0^{x_k} x(z_k-x-b\log x)\,dx
                     =\frac{x_k^3}{6}+\frac{b x_k^2}{4}.
\]
Thus \(F(t)\) is minus \(D\) times the average over active classes of this last expression, up to \(O(T)\). Solving the endpoint equation gives
\(x_k=T-b\log T+d_k+O((\log T)/T)\). Inserting it yields
\[
 F(t)=-D\left\{\frac{T^3}{6}-\frac b2T^2\log T
        +\left(\frac{\bar d}{2}+\frac b4\right)T^2
        +\frac{b^2}{2}T(\log T)^2\right\}+O(T\log T).
\]
The moving endpoint creates the square-of-log term before the saddle change of variables.

## 3. The choice of tilt and the zero strip

For \(\epsilon=B(v)-1=\kappa\delta(1+O(\delta))\), set
\[
                  t=\frac{DL^2}{2\epsilon}
                      \left(1+A_0\frac{\log L}{L}\right)
\]
with a sufficiently large fixed \(A_0\). The tilted mean is below \(\epsilon\) by order \(\epsilon\log L/L\), by the mean bound in section 1, and the tilted standard deviation is \(O(\epsilon/L)\). Chebyshev gives bounded-below tilted probability in \([\epsilon(1-C_0\log L/L),\epsilon]\) for a suitable fixed \(C_0\). Undoing the tilt on that interval costs \(O(L\log L)\) in the log relative to the Chernoff upper bound. Thus
\[
                 \log\Pr(\mathcal D\le\epsilon)
                        =F(t)+t\epsilon+O(L\log L).
\]
Here \(T=L+2\log L+\log(D/(2\kappa))+O(\log L/L)\), and \(t\epsilon=DL^2/2+O(L\log L)\). Substitution into section 2 recovers the earlier \(C\). The coefficient of \(-DL(\log L)^2\) is \(2-2b+b^2/2=(2-b)^2/2=1/8\).

To transfer from the prescribed direction to the free direction of the phasor sum, mesh the latter with spacing \(\sqrt{\epsilon}/L^2\). The squared weighted chordal deficit increases by only a relative \(O(L^{-2})\), by the triangle inequality in weighted Euclidean norm, and the logarithm of the mesh size is \(O(L)\). Conversely a fixed-direction deficit below \(\epsilon(1-1/L)\) puts the real part above \(1+\epsilon/L\). Both threshold changes and the final \(\log^+\) averaging cost only \(O(L\log L)\) in the log. They therefore give the same four terms for the [Jensen correction](weil_mrb_random_phase_zero_edge_20261210.md).

In the time mixture, restrict to the last \(O(\delta/L)\) interval of \(x\)-values where the phase width is at least \(\delta(1-1/L)\); this costs \(O(L)\) in log and monotonicity gives the opposite bound. For the curvature mass in the last strip use convexity, comparing the left derivative with the endpoint secant and the secant of width \(\delta/L\) just before the strip. The changes in \(L\) are \(O(1/L)\), so these operations preserve every displayed term and the error. This proof depends on the whole small-deficit law under tilt; the independent-arc rectangle alone does not resolve the fourth coefficient.
