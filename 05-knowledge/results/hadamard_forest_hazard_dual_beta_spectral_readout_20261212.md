# Every polynomial hazard mode has an exact beta-derivative reader

Use the [forest hazard process](https://github.com/eliottcassidy2000/math/commit/9088c65704b26f1c4cc79119b5d8b431510021d9), its semigroup P_t, and monic polynomial eigenfunctions P_n at rates lambda_n=n+n/(k+n). Put m_n=k/(k+n). If pi_n is the Beta(k+n+1,m_n) law, then the exact normalized coefficient of mode n is
\[
 L_n f=\frac1{n!}\int f^{(n)}(s)\,\pi_n(ds),\quad n\ge1.
\]
For n=0 take L_0 to be the original stationary average and P_0=1. This is not an orthogonal projection against the polynomial itself. The observer needs a tilted derivative read, and its endpoint convergence has exactly the same sharp regularity threshold as the mode's separation from essential spectrum.

## Derivative intertwining and duality

With the affine common-noise representation S_t(s)=B_t+R_t s, differentiation n times multiplies by R_t^n. Weighting the jump law by R_t^n/E R_t^n changes the unit-rate Poisson clock to rate m_n and changes the multiplier law to Beta(k+n,1), so
\[
 D^n P_t f=e^{-\lambda_n t} \widehat P_t^{(n)} D^n f .
\]
The tilted generator's beta moments identify its stationary law pi_n: its nth formula in degree j has moment ratio (k+n+j)/(k+n+j+m_n). Integrating the intertwining gives L_n P_t=e^-lambda_n*t L_n. Since P_n is monic, L_n P_n=1; distinct semigroup rates imply L_n P_j=0 for j not equal to n. Thus the exact mode projection is f -> P_n L_n f wherever that eigenvalue is isolated and simple.

## Integrate out the one derivative you do not want to retain

Write r_n=lambda_n-1=n-m_n, and let g=f^(n-1). With p_n the density of pi_n, integration by parts gives the same read as
\[
 L_n f=-\frac1{n!}\int_0^1[g(s)-g(1)]p_n'(s)\,ds.
\]
This uses only the derivative of order n-1 and one endpoint subtraction. It is bounded on C^(n-1,alpha) exactly on the open side alpha>1-m_n: around 1 the integrand has absolute bound proportional to (1-s)^(alpha+m_n-2). Uniform mollification with bounded Hölder constants and dominated convergence transfer the semigroup identity to this lower-regularity space. The threshold cannot be closed for this reader: the smooth tests f_epsilon(s)=(1-s+epsilon)^r_n have bounded critical Hölder norm but |L_n f_epsilon| grows like a positive constant times log(1/epsilon). Their nth derivative has fixed sign and its product with p_n gives the borderline 1/(1-s) integral.

## Uniform remainder without an infinite spectral expansion

For each N>=0 and f in C^(N+1),
\[
 P_t f=\sum_{n=0}^N e^{-\lambda_n t}P_n L_n f+R_t f,\qquad
 \|R_t f\|_{C^{N+1}}\le C_{k,N}e^{-\lambda_{N+1}t}
                              \|f^{(N+1)}\|_\infty .
\]
The derivative intertwining immediately bounds D^(N+1) of the remainder, since all retained polynomials are killed by that derivative. The other derivatives are controlled by the same top derivative: any C^(N+1) function with L_0,...,L_N all zero equals its Taylor remainder plus a lower polynomial whose coefficients are fixed by those N+1 linear reads. The Taylor remainder has all lower derivatives bounded by its top one, and the polynomial bounds follow from the duality L_i P_j=delta_ij. Thus the finite reader bank gives both exact projections and an explicit rate for the unread part.
