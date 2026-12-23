# Universal weighted octant angle and covariance sign transition

Circular pass 069 (000027 manifest only; independent enumerative fluctuation theory, source methods excluded). Use the supercritical weighted spine of pass068: a>tau², S=H/(1+H), C_a=H/(1-aH), y=H(r_a)>0 satisfies y²+(a+1)y=1. Let N_C count carousel spine tokens, M_C be their paired half-size mass, L total nonterminal steps; sample at total half-size m with the specified arity weights. Define t=a+1.

**Theorem.** Their asymptotic mean mass fraction and Gaussian covariance rates are universal in a, independent of the off-spine generating function:
```
M_C/m -> beta = (1+t/sqrt(t²+4))/2 = cos²(theta/2), theta=atan(2/t),
lim Cov(N_C,M_C)/m = (1-a)/(t²+4)^(3/2),
lim Cov(L,M_C)/m   = -2t/(t²+4)^(3/2).
```
The joint Gaussian limit follows by the same marked simple-pole argument as pass067. It has independent N_C and M_C precisely at a=1, the unique octant theta=pi/4. The first covariance is positive for tau²<a<1, zero at 1, negative for a>1; its global minimum occurs at a=(1+sqrt(17))/2≈2.561552813 with value≈-0.02291293359. It tends to 0 from below as a grows. Thus the independence is a rigid natural weight, not a generic consequence of sampling paired structures.

Proof. At r=r_a define q=C_a(r)=1/(1+y), s=r S'(r), c=r C_a'(r), mu=s+c, s2=r² S''+s, c2=r² C_a''+c and beta=c/mu. Since 1-ay=y(1+y), c/s=1/y² and beta=1/(1+y²). The bivariate marked denominator 1-S(z)-exp(u)C_a(z exp(v)) gives limiting covariance (per m) of (N_C,M_C):
[ c(1-beta) - (q/mu)(c2-beta(s2+c2)) ]/mu.
This is the Hessian of -log r(u,v), equivalently the centered Boltzmann reward covariance, as justified in pass067. For total length substitute count reward 1 instead of the C indicator. The same differentiation shows
c2-beta(s2+c2) = (sc/mu)r(C_a''/C_a' - S''/S') = sc R,
R=2(a+1)y/(1+y²) = 2(1-y²)/(1+y²).
Indeed C_a''/C_a'-S''/S'=2(a+1)H'/((1-ay)(1+y)), while mu=rH'[(1+y)^-2+(1-ay)^-2]. Thus the first covariance is beta(1-beta)(1-qR) = y²(y²+2y-1)/(1+y²)^3; the second is -beta(1-beta)R = -2y²(1-y²)/(1+y²)^3. Since 1/y-y=t, division by powers of y converts these to the displayed two formulas; beta identity follows from (1-y²)/(1+y²)=t/sqrt(t²+4).

Differentiate f(a)=(1-a)((a+1)²+4)^(-3/2): f'(a)=2(a²-a-4)/((a+1)²+4)^(5/2). The only stationary point on a>tau² is the stated minimum. In particular a=1 gives the zero and -sqrt(2)/8 laws from pass067. Marginal variances remain positive because the token law has both types and varying sizes; the Gaussian zero covariance is therefore independence. No use of any particular H'' is needed. The expansion is for fixed supercritical a; at a=tau² the square-root critical regime is a distinct limit, not an application of the simple-pole theorem.

Three roots: [multi-cap covariance wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/covariance-wheel-many-caps-cutoff-loss.md) separates coupled boundaries from scalar budgets; [chorded determinant cap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-cap-determinant-occupancy-triangle-balance.md) makes the octant angle a geometric coordinate; [coprime Pell allocation simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coprime-period-banks-and-pell-allocation-simplex.md) provides freely variable marked shares under a constraint. Fermat's 1/8 mass law is the direct a=1 input, while Gauss's intermediate Andrews–Gordon marked phase suggests varying a rather than freezing the original weight. This is a universal identity of the weighted spine grammar, not a claim about arbitrary tournaments or actual Collatz descent.
