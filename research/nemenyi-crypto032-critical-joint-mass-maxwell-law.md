# Critical joint carousel mass and spine length: exact conditional Maxwell law

Circular pass 074 (000032 manifest only; independent analytic probability, source methods excluded). Under the critical weighted self-converse grammar a*=tau², let X_m be carousel half-size mass divided by m; let Y_m=L/sqrt(m). Pass073 gave the marginal X density; pass068 gave Rayleigh for Y. They are NOT independent, despite a constant conditional mean.

Let A>0 be the critical denominator square-root coefficient, p=1/(1+tau²), q=1-p. The joint limit density on 0<x<1,y>0 is
```
f(x,y)= A³ p q y²/[4 sqrt(pi) (x(1-x))^(3/2)]
         * exp[-(A² y²/4)(p²/x+q²/(1-x))].
```
In particular Y conditional X=x is Maxwell (chi distribution with 3 degrees of freedom) of scale sqrt(2)/(A sqrt(p²/x+q²/(1-x))). Its mean is maximized at x=p, where it equals 4/(A sqrt(pi)); it tends to zero as x tends to either endpoint. Conversely E[X|Y]=p exactly. Hence covariance is zero, while conditional variance and expected length in the reverse direction are strongly nonconstant. In the moving critical window of 070 the joint density is multiplied by exp(lambda kappa y)/Z(lambda), with the same conditional X law given Y.

Proof by Laplace representation and compact moments. In the two size variables s,t near rho, and with L marked by exp(u), bivariate denominator is 1-exp(u)(S(s)+C(t)). Its kth derivative in u at zero has leading singular part
k! / [A(q sqrt(1-s/rho)+p sqrt(1-t/rho))]^(k+1).
Each fixed derivative for C mass increases the singular order by one on the diagonal; the even terminal factor S(s) has a constant limiting value that cancels in normalization. This is the same Puiseux transfer mechanism as 073. In particular, for k,j>=0, the limit of E[Y_m^k X_m^j] is
```
A sqrt(pi) (-1)^j (partial_t^j [k!/(A(q sqrt(s)+p sqrt(t)))^(k+1)])_(s=t=1)
                     / Gamma(j+(k+1)/2).
```
Use falling factorial C mass moments; the difference after scaling vanishes inductively. Derivatives in original variables carry rho^-j, canceled by diagonal mark factor z^j. Terms with fewer denominator powers transfer at lower order. Tightness and all mixed-moment convergence follow from this formula and the fixed ordinary/bounded X moment bounds.

To identify those moments without any external stable-limit theorem, use the elementary density
l_b(z)=b/(2sqrt(pi) z^(3/2)) exp(-b²/(4z)), z>0,
whose Laplace transform is exp(-b sqrt(s)) by the Gaussian integral. The measure l_(A q y)(u) l_(A p y)(v) du dv dy, with y>0, has weighted (u,v) Laplace transform after multiplying by y^k exactly k!/[A(q sqrt(s)+p sqrt(t))]^(k+1). Multiplying by v^j corresponds to the signed t derivatives. Set total T=u+v, fraction x=v/T and rescaled length y=ell sqrt(T). The joint density times v^j y^k, integrating in x,ell, is T^(j+k/2-1/2) times its density at T=1. Therefore evaluation at equal Laplace parameters 1 introduces exactly Gamma(j+(k+1)/2), matching the moment formula. At k=j=0 total density at T=1 is 1/(A sqrt(pi)), from the transform 1/(A sqrt(s)); normalize by A sqrt(pi). Substituting u=1-x,v=x,y=ell gives the displayed density.

The X marginal is compact and Y Rayleigh, so the joint moment generating function is finite near zero and the mixed moments determine the distribution. Integrating in y gives the exact density from 073; dividing the joint density by it yields the conditional Maxwell law. Since B(x)=p²/x+q²/(1-x)>=1 with equality iff x=p, the conditional mean 4/(A sqrt(pi B(x))) has the asserted maximum. For j=1 the mixed-moment formula simplifies to p E[Y^k] (derivative factor (k+1)/2 cancels the gamma ratio), so uniqueness of signed measures with exponential moments in Y gives E[X|Y]=p. This proves uncorrelated but dependent. Finally moving arity weight has Radon-Nikodym factor exp(lambda K/sqrt(m))/mean; pass070 supplies uniform integrability and K/sqrt(m)-kappa Y_m->0 in probability, so tilt convergence applies to (X,Y).

Three roots: [conditional wheel ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conditional-wheel-ports-negative-correlation.md) warns that individually safe marks need not be jointly independent; [conditional page transport](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conditional-hypergeometric-page-transport.md) retains the conditional distribution with actual named labels; [bounded pentagon conditional-mean frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-pentagon-conditional-mean-frontier.md) exposes dependence beyond a scalar first moment. Shannon's observer conditional-independence theorem motivates keeping a second marked variable rather than incorrectly interpreting zero covariance as independence; Fermat's exact joint integer Moore clock offers a discrete counterpart. This is a weighted restricted tournament limit, not an unrestricted graph or arithmetic conjecture.
