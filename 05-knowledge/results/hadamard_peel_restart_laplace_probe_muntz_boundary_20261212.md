# A sharp sampling boundary for restart probes: the dyadic list can fail forever

A Laplace probe of a marked residual increment U reads E exp(-qU). Let Q be any countable set of distinct positive probe exponents. For general full-support residual kernels, the exact boundary is
\[
  \sum_{q\in Q}\frac{q}{1+q^2}=\infty.
\]
If this diverges, constancy of all the probes across starting totals forces the entire increment law to be constant. If it converges, there are two distinct strictly positive continuous increment densities that agree at every probe, and there is a continuous full-support residual kernel mixing them for which *no* additive restart coordinate exists. In particular the infinite list 2,4,8,... can miss a genuine noncommuting comparison, whereas the positive integers suffice. In a constrained Poisson subclass additional finite probes may suffice; the negative assertion here concerns general continuous kernels.

## Sufficiency and the exact obstruction

Set X=exp(-U) in (0,1]. The probes and normalization are moments against {1,x^q:q in Q}. The [full Müntz theorem](https://academic.oup.com/jlms/article-abstract/54/1/102/891541) gives density of their span in C([0,1]) exactly at the displayed divergence boundary. On the divergent side, equality of all the probes determines the two measures and hence the original laws. The joint peel rigidity theorem may then be applied when the kernels do come from Poisson jumps.

On the convergent side there is a nonzero real finite signed measure on [0,1] annihilating this span. We need a witness that puts no mass at x=0 (which would encode an infinite increment). If Q has a sequence tending to zero, dominated convergence against the annihilator gives zero mass on (0,1]; since constants are annihilated, its atom at zero is also zero. If Q is bounded away from zero, convergence implies it has finitely many probes in each bounded interval and sum 1/q<infinity. In this case one can choose an L^2 annihilator instead. For a positive exponent eta not on the list, the Cauchy Gram determinant gives distance squared from x^eta to the span for a finite list Q_j:
\[
 \frac1{1+2\eta}
 \prod_{q\in \{0\}\cup Q_j}
             \left(\frac{\eta-q}{1+\eta+q}\right)^2 .
\]
Indeed the Gram entries are 1/(1+q+q'), and the determinant ratio upon adjoining eta is the displayed product. Its positive limit gives a nonzero orthogonal residual in L^2, hence an absolutely continuous annihilator. This reasoning also handles finite Q.

Take the positive and negative parts and normalize them, then push forward by U=-log X. This gives two distinct finite increment laws on [0,infinity) passing the probes. Convolving with a common smooth positive law on the positive ray, and then mixing in a common strictly positive continuous density, gives two strictly positive continuous densities with the same probes. Neither operation makes the laws equal: convolution multiplies their distinct Laplace transforms by the same nonzero transform for positive arguments, and common mixing scales their difference.

## Force failure of the coordinate-free test as well

Let the two increment laws be F_1 and F_2. In the fixed read g(t)=-log t the residual is t exp(-U_t). Mix the two laws continuously in t, using F_1 up to t=1 and F_2 at some t0 just above 1. Every probe remains identical everywhere by linearity.

To force a failed commuting square, write a_j(u) for the u-th residual fraction quantile under F_j. The ratios a_2(u)/a_1(u) cannot all be equal: both fraction laws have full support (0,1), so proportional quantile functions would make them identical. Choose two ranks u,v with different ratios, and choose t0 close enough to 1 that t0 a_2(u) and t0 a_2(v) both lie below 1. At t0 the two ordered residual maps now give
\[
 t_0 a_2(u)a_1(v)\quad\hbox{and}\quad
 t_0 a_2(v)a_1(u).
\]
They are different. Any additive restart coordinate would make these marked quantile maps commute by turning them into translations. Thus the sparse tests do not just overlook a poor choice of read; they can overlook a genuine obstruction to every possible read.

This is a sharp probe-selection criterion for the general marked law. It does not claim that a lacunary sequence is insufficient inside every smaller Poisson model.
