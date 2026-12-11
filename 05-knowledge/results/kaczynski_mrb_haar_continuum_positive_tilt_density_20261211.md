# The continuum Haar persistence tilt has positive density everywhere

2026-12-11. Strengthens [the continuum MRB Haar persistence theorem](kaczynski_mrb_haar_continuum_persistence_uniform_cubic_20261211.md): it is not merely a leading weak tilt expansion. The exact optimizer has support the entire interval, with endpoint atoms and strictly positive continuous interior density. On arbitrarily fine finite grids, every interior sampled time has positive tilt with a uniform *relative* formula.

Use the same A,B(S),c,F, ε, D and radial mass S as there. For S in any fixed compact subinterval of (0,∞) and sufficiently small ε>0, minimize the cumulant L(S,μ) over probability measures on K=[0,D], or on any closed sampled subset containing the endpoints. Let μ be the minimizing measure and set

    s_x=ε√(2πx),  z_x=c² S² x^(−3/2)|φ_μ(s_x)|²,
    g(z)=F(√z)−z/4,
    Q_μ(t)=2 c² S²∫₀∞ x^(−3/2) g'(z_x)
                         Re[overline(φ_μ(s_x)) e^(is_x t)] dx.

The additive constant in this definition is immaterial; equivalently subtract the cos expression at a fixed test time to define it without a low-x constant divergence. In what follows Q denotes this subtracted potential. Its first and second derivatives are well-defined and, uniformly over *all* μ under discussion and t∈[0,D],

    ||Q'_μ||∞=O(ε²),        Q''_μ(t)=4 ε² B(S)+o(ε²)>0.

Indeed the t derivative of the cosine factor is bounded by s_x min(s_x D,1) because μ is supported in [0,D]; the second derivative by s_x². Together with |g'(z_x)|≪min(1,x^(−3/2)) these give a common integrable bound after dividing by ε². Compact-x Taylor expansion gives the second derivative limit, as the second variation in t of B(S)D₂ is 4B(S). This also proves continuity of Q'' by dominated convergence. For the constant-subtracted Q the integral near zero is sound since the cosine difference is O(s_x²) uniformly in the shift and source point.

## Exact contact on the support

The first-variation potential, modulo a constant, is

    V_μ(t)=−2 ε A S²∫_K |t−u|dμ(u)+Q_μ(t).

Minimizing among probabilities gives V_μ(t)≥min_K V_μ on K and equality on supp μ: move a little mass toward the tested point, or use the usual directional derivative on probabilities. If K contains a missing point strictly between two support components, the intervening open gap has V''=Q''>0 and equal endpoint values, so the missing point has strictly *lower* potential, contradiction. Endpoint gaps are impossible as well: to the left of the support V'=+2εAS²+Q'>0, so the left endpoint would have lower potential; to the right V'=−2εAS²+Q'<0. Thus supp μ=K for every such closed sampled set.

When K=[0,D], V_μ is constant everywhere and its distributional second derivative gives

    dμ(t)= [Q''_μ(t)/(4 ε A S²)]dt,              0<t<D.

The endpoints have masses 1/2+Q'_μ(0)/(4εAS²) and 1/2−Q'_μ(D)/(4εAS²), respectively, hence are positive for small ε. The exact density is continuous and strictly positive, with uniform asymptotic B(S)ε/(AS²)+o(ε). Strict convexity gives uniqueness: F(|z|) is the log moment of a nondegenerate vector uniformly on the circle, so its Hessian is positive definite. Distinct compactly supported measures have different Fourier transforms on a set of positive x-measure, giving strict convexity of the integrated cumulant. Consequently symmetry fixes equal endpoint masses. The same strict-convexity argument applies to the finite positive tilt measures before optimizing S, so the full small-lag optimizer is unique.

## Uniform relative finite-grid law

If K={a_1<⋯<a_k}, with d_i=a_(i+1)−a_i, let W_i=μ([0,a_i]). Since V is constant at both ends of every gap,

    W_i = 1/2 + [Q_μ(a_(i+1))−Q_μ(a_i)] / (4 ε A S² d_i).

At interior a_i, its exact weight is the difference between the right and left secant slopes of Q divided by 4εAS². The difference of those secants is between (d_(i−1)+d_i)·min Q''/2 and the same expression with max Q''. Therefore, **uniformly in all gaps and the number of observations**,

    μ({a_i}) = [ε B(S)/(2 A S²)+o(ε)]·(d_(i−1)+d_i).

This is positivity and a relative first-order error even at gaps tending to zero. The radial optimizers of the actual threshold problem stay where these bounds are uniform; in the leading coefficient replace S by S_* as before. These statements are for the Haar random series, not deterministic MRB peaks or long-lag persistence.
