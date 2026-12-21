# The MRB Hankel sign register has an asymptotic inertia law, not a finite clock

Continue Euler's [15-step Hankel sign failure](./euler-mrb-hankel-fifteen-phase-break.md) and Burns's [moment-functional announcement](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_the-mrb-moment-functional-and-its-jacobi-activity-7506551113245044737-Mpar). The signed measure representation gives a new all-order result. Let H_n=(a_{i+j+2})_(0≤i,j<n), a_s=s^(1/s)−1. Define f by inverse Laplace transform of a_s, as in the earlier archive:
f(t)=Σ_{k≥1} (h^{*k})(t)/k!, h(t)=−log t−γ, and w(x)=x f(−log x), 0<x<1.
Then H_n is the moment Gram of w(x)dx.

**Theorem.** The normalized positive and negative inertias of H_n have limits:
n_+(H_n)/n → (1/π)∫_{w>0} dx/√(x(1−x)),
n_−(H_n)/n → (1/π)∫_{w<0} dx/√(x(1−x)).
Both are strictly between zero and one and sum to one. The nullity is o(n). Where all Hankel principal minors up to n are nonzero, this is precisely the proportion of + and − LDL/Jacobi pivots, not the sign of the determinant alone.

## Why the signed measure has a genuine zero boundary

The earlier Laplace representation proves w is integrable in absolute value. On any compact subset of the slit t plane, the scaled convolution integral for h^{*k} is t^(k−1) times the unit-simplex integral of products of −log(t u_i)−γ, where u_i>0 sum to one. Each factor is bounded on such compact sets by C u_i^(−1/2). The absolute integral is thus at most C^k Γ(1/2)^k/Γ(k/2) times a bounded power of t. The series divided by k! converges locally uniformly, so f is real analytic at every t>0. As t→0 the k=1 term dominates: for k≥2 the same bound with C=O(1+|log t|) gives O(t(1+|log t|)^2). Thus f is positive near zero and not identically zero; its interior zeros are isolated. The set where w=0 has arcsine measure zero. Negative values must occur as well, because a_3>a_2: a positive measure on [0,1] would instead have ∫x dμ≤∫1 dμ.

## Positive-reference compression

Use the finite positive reference measure dν=(1+|w|)dx. It has positive density everywhere a.e. on [0,1]. Let P_n be orthogonal projection onto polynomials of degree below n in L²(ν), and let g=w/(1+|w|). In a ν-orthonormal polynomial basis, H_n is congruent to P_n M_g P_n, where M_g is multiplication by g. Sylvester's law of inertia therefore equates their positive, negative and zero counts. The symbol g is bounded by 1 and continuous on the open interval.

The classical [Rakhmanov theorem on orthogonal polynomials](https://www.mathnet.ru/php/archive.phtml?jrnid=sm&option_lang=eng&paperid=2806&wshow=paper) gives convergence of the Jacobi recurrence coefficients for ν to off-diagonal 1/4 and diagonal 1/2 (the interval is [0,1]). Hence the normalized trace measure for P_n M_h P_n, for a polynomial symbol h, tends to the distribution of h(x) under arcsine measure ρ(dx)=dx/(π√(x(1−x))). For completeness: the Jacobi matrix is tridiagonal, so for any fixed positive integer k the trace of (P_n h(J) P_n)^k differs from that of P_n h(J)^k P_n by O(1), from a boundary of fixed width. The latter normalized trace converges by translation-invariant local closed-walk counting far from the ends; the constant-coefficient symbol is 1/2+(1/2)cos θ, giving the arcsine integral. Polynomial approximation in both the symbol and spectral test function extends this to all continuous bounded h and continuous functions of the compressed eigenvalues.

For g itself, choose h agreeing with g away from endpoint intervals of arbitrarily small arcsine mass, continuously extended and bounded by one. The trace norm of P_n(M_g−M_h)P_n is at most tr P_n M_|g−h| P_n. Dividing by n, its limsup is bounded by twice the arcsine mass of slightly enlarged endpoint intervals, by continuous upper envelopes and the preceding trace convergence. The trace comparison for Lipschitz spectral tests follows from the eigenvalue trace-norm inequality, and continuous tests follow by uniform approximation. Thus the eigenvalue law of P_n M_g P_n converges weakly to the distribution of g under ρ.

Since g=0 has zero limiting mass, weak convergence gives the sign-inertia limits. Both signs have positive mass by the analytic/sign argument. No finite determinant cycle is assumed, and singular finite minors do not invalidate the inertia theorem.

The asymptotic register is a geometric split of a single signed measure by its zero boundary, weighted in the *arcsine* address rather than the original signed density. It is distinct from the scalar MRB limit; in particular it does not decide its irrationality or prove convergence of every indefinite Padé approximant.
