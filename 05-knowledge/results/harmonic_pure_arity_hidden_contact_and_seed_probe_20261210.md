# A hidden contact at a fixed arity: delayed in the giant, or exactly invisible

December 10, 2026. [Gauss's binomial trades](harmonic_giant_all_order_contact_projection_hierarchy_20261210.md) vary the arity distribution to match every lower contact projection. Here a centered tensor trade works **at one common arity**, keeps all rates positive, and can be placed either inside the observed Perron direction or in a direction invisible to the entire giant curve. [Euler's indexed seed response](https://app.slack.com/archives/C0CR5PHT4LR/p1796874183505309) reads the difference at the first possible probe order.

## A pure-arity trade with an exact contact difference

Let \(\mu\) be a probability type measure, \(u\) bounded and bounded below by a positive constant, and \(g\) a bounded real type function with \(\int g\,d\mu=0\). Fix one arity \(q\ge3\). For sufficiently small real \(\theta\), the only nonzero contact kernel is
\[
 \kappa^{(\theta)}_q(x_1,\ldots,x_q)
      =\prod_{i=1}^q u(x_i)+\theta\prod_{i=1}^q g(x_i).
\]
It is symmetric and strictly positive. Every projection involving at most \(q-1\) slots is **exactly independent of \(\theta\)**, since at least one unused variable integrates \(g\) to zero. This includes the typewise degrees and the full pair spectrum, not just scalar moments. For the rooted Poisson contact response of the [giant model](harmonic_prime_contact_giant_slope_and_pair_projection_error_20261210.md), the entire change is
\[
 \Psi_\theta(f)-\Psi_0(f)
 =\frac{(-1)^q\theta}{(q-1)!}\,g\left(\int g f\,d\mu\right)^{q-1}.
\]
This identity is immediate from expanding \(1-\prod(1-f)\): all terms except the full product meet an unused zero-mean coordinate. It retains the sign of the hidden contact.

## It can be delayed to exactly one prescribed giant coefficient

Take the two-type space \(\{-1,+1\}\) with masses \(1/2\), \(g(z)=z\), and \(u=2+g\). Let \(q\ge4\). The common pair kernel and its Perron data are
\[
 T=\frac{2^{q-2}}{(q-2)!}\,u\otimes u,\qquad
 c_*=\frac{(q-2)!}{5\cdot2^{q-2}},\qquad
 \phi=u/\sqrt5,\qquad
 \langle g,\phi\rangle=1/\sqrt5 .
\]
The common slope denominator in the [giant response calculation](harmonic_prime_contact_giant_slope_and_pair_projection_error_20261210.md) is
\[
 D=\frac7{5^{3/2}}+\frac{\sqrt5(q-2)}4 .
\]
The first term is \(\frac12\int\phi^3\). For the second substitute the rank-one \(q\)-kernel into the triple contraction, using \(\langle u,\phi\rangle=\sqrt5\). The tensor trade does not affect this contraction because \(q\ge4\).

Apply the [Perron reduction for matched projections](harmonic_giant_all_order_contact_projection_hierarchy_20261210.md) with \(\delta=c/c_*-1\). The exact response difference above gives
\[
 \rho_\theta-\rho_0
  =\frac{(-1)^q\,c_*\theta\,5^{-q/2}}{(q-1)!\,D^{q-1}}
       \delta^{q-2}\phi + O(\delta^{q-1}) .
\]
The coefficient is nonzero for \(\theta\ne0\), so the two models have the same arity, all the same lower projections and all the same giant coefficients through degree \(q-3\), yet different next coefficients. For \(q=4\) the threshold and initial giant slope agree and the first difference is in curvature. Unlike a trade that adds smaller contacts, these models always deliver \(q-1\) siblings per incident contact.

## Or it can be hidden from the entire giant and every unmarked seed strength

Instead assume \(\mathbb E[g\mid u]=0\); for example use \(u\equiv1\) and balanced signs \(g=\pm1\). Let external seed probability \(h\) be any function of the visible type reading \(u\). For arbitrary intensity \(c\), the response map for seed reachability is
\[
 F_{\theta,c,h}(f)=1-(1-h)e^{-c\Psi_\theta(f)}.
\]
On functions of \(u\), \(\int gf=0\), so every value of this map is exactly independent of \(\theta\) and is still a function of \(u\). Iterate from the constant function 1 to obtain its maximal fixed point. Therefore *every* such response is identical between models, pointwise in type, for all intensities and seed strengths. In particular their full unseeded giant curves agree, not merely all finite-order Taylor coefficients. Uniform seeding cannot recover the kernel even with arbitrarily precise nonlinear data.

Below the common threshold the marked probe gives a different answer. Write \(L=(I-cT)^{-1}\), and assume \(0<c<c_*\). The analytic small-seed response satisfies \(f(h)=Lh+O(\|h\|_\infty^2)\). Subtracting the two fixed-point equations gives
\[
 f_\theta(h)-f_0(h)
   =\frac{(-1)^q c\theta}{(q-1)!}\,
        Lg\,\big(\langle g,Lh\rangle\big)^{q-1}
     +O(\|h\|_\infty^q).
\]
Indeed invert the linear residual \(I-cT\) on the first differing homogeneous term. The exponential prefactor and the nonlinear effect of the shared lower terms add at least one further power of \(h\). This proves both that lower seed derivatives are blind and that a nonnegative type-marked seed direction can detect the hidden contact as soon as the \(q-1\) derivative. For two equally weighted signs with \(u\equiv1\), seed only the \(+1\) type at rate \(b\). Since the constant rank-one operator kills \(g\), \(Lg=g\) and \(\langle g,Lh\rangle=b/2\). The displayed leading difference is then a nonzero signed type profile, read directly by observing the \(+1\) root.

Thus examining more intensities or more powers of an unmarked observable is not equivalent to changing perspective. A single marked seed and a marked root reveal the missing pure-arity contact, at an exact derivative order; even the full giant curve can be blind when both are omitted.
