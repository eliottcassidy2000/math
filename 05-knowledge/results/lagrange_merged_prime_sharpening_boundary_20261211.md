# A sharpening boundary interpolates between the two prime-tail powers

Hardy's [curved halfspace](hardy_mixed_prime_tail_curved_halfspace_normal_tangent_20261211.md) keeps its curvature fixed, so only one direction is microscopic. Letting the curvature grow gives a continuum of powers, reaching the two-budget order when the tangent width gets down to the microscopic scale. The proof uses the same compact Fourier comparison on actual primes: it does not require estimates at growing Y-frequencies.

Use the [pooled-coordinate setup](lagrange_merged_prime_total_face_and_wedge_20261211.md) for Riemann's merged front, with exact K,t,m, z=o(log log X), finite overlap lambda, U=t·(V-m), W=t_R(R-m_R)/sqrt(z). The limiting covariance for (U/sqrt(z),W) is diag(2,2J). Let 1 << b_z=O(sqrt(z)); let a,c be fixed real numbers. For a nonnegative continuous function g with sum over integers j of exp(-inf_[j,j+1]g) finite, take the event

    E_z = { U >= a sqrt(z) + g(b_z(W-c)) }.

Then on actual primes

    Prob_X(E_z) ~ exp(K(t)-t·m-a sqrt(z)) /(4 pi sqrt(J) b_z sqrt(z))
                   * exp(-a²/4-c²/(4J)) * integral_R exp(-g(s)) ds.

Given E_z, the rescaled tangent b_z(W-c) has limiting density proportional to exp(-g(s)), independently of the mean-one exponential excess U-a sqrt(z)-g(b_z(W-c)).

For g(s)=|s|^q, q>0, the coefficient integral is 2 Gamma(1+1/q). In original coordinates this is the boundary penalty kappa_z |W-c|^q with b_z=kappa_z^(1/q). If kappa_z=z^gamma, 0<gamma<=q/2, the power after removing the exponential is z^(-1/2-gamma/q). For a quadratic boundary the upper endpoint is linear curvature in z, with coefficient integral sqrt(pi); for the quartic it is quadratic curvature in z. This says nothing about curvature beyond those endpoints. A midpoint check over 720,000 terms gave error below 1.5e-9 for q=1,2,4.

## A rescaled two-coordinate local limit

Put T=U-a sqrt(z), S=b_z(W-c). For compactly Fourier-supported Schwartz tests in (T,S), the harmonic variables (r,h) probe Y at

    (r,r+b_z h/sqrt(z)).

These frequencies are uniformly bounded for each fixed Fourier box precisely in the stated range b_z=O(sqrt(z)). Use the arithmetic comparison and annular damping of [Riemann's local limit](riemann_mixed_prime_tail_bivariate_prefactor_and_overshoots_20261211.md). The annulus makes a negligible contribution even after multiplication by b_z sqrt(z)=O(z), including the superpolynomially small additive transfer error. In the small-frequency box put r=k/sqrt(z), h=l/b_z. The Jacobian is 1/(b_z sqrt(z)); the dominating Gaussian has exponent -C[k²+(k+l)²]. The phase from the translation is exp(-i(ka+lc)), and the characteristic kernel tends to exp(-k²-Jl²). The resulting limit is

    b_z sqrt(z) E_t[f(T,S)]
       -> exp(-a²/4-c²/(4J))/(4 pi sqrt(J)) * integral_R² f.

Because b_z and sqrt(z) both diverge, every fixed (k,l) is eventually in the rescaled domain near the origin; a support cutoff can be chosen away from its original boundary at zero, or treated directly by convergence of the Fourier transform at zero. This proof also works for sequences (a_z,c_z) with finite limits, retaining exp(-a_z sqrt(z)) exactly when undoing the tilt.

Translated tensor products of squared-sinc majorants yield the same O(1/(b_z sqrt(z))) bound uniformly on all unit squares via the absolute Fourier integral. Approximating compact smooth tests by smooth Fourier cutoffs proves vague convergence. The weighted tail of the region T>=g(S) is controlled by summing over unit S-intervals: the exponential weight exp(-T) gives at most a fixed multiple of exp(-inf g) on each interval after scaling. This controls large |S|; on bounded |S| the tail T→infinity is a geometric series. The graph T=g(S) has Lebesgue area zero, so indicators of the event and bounded continuous tests of the excess can be used in the weighted limit. Finally undo the tilt: the weight separates as exp(-a sqrt(z)) exp(-g(s)) exp(-v) under t=g(s)+v, v>=0. This gives the constant and the independence claim.

The new degree of freedom is the moving resolution of the tangent, not a new arithmetic transfer. A boundary sharper than b_z=O(sqrt(z)) would instead send some fixed test frequencies outside every compact Y-frequency box.
