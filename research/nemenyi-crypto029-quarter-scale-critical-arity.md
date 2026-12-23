# Critical carousel arity has a second fluctuation scale m^(1/4)

Circular pass 071 (000029 manifest only; independent analytic probability, source methods excluded). Use pass070's critical weighted self-converse spine. At a*=tau², let L be nonterminal length, K actual extra arity charge (sum j-1 over carousel steps), kappa= a* tau²/(1-a* tau)^2. At z=rho define a Boltzmann token law with weights rho^j times the critical arity weight; it is normalized by D(rho)=1. The arity charge per token has variance
v = kappa (1+a*tau)/(1-a*tau) - kappa² ≈.156164787853.
Let X be Rayleigh of scale sigma=sqrt(2)/A≈1.58947462528 (A as in 068), and let G be standard normal independent of X.

**Two-scale theorem.** At critical a*, for either vertex parity,
```
(L/sqrt(m), (K-kappa L)/m^(1/4)) -> (X, sqrt(v X) G).
```
The second coordinate is a non-Gaussian scale mixture, with variance limit v E X≈.311097594627. At the full moving window a_m=a*exp(lambda/sqrt(m)), the same result holds with X replaced by the exponentially tilted Rayleigh X_lambda of pass070, and G remains independent. In particular subtracting the macroscopic arity-length proportionality does not erase fluctuations; it reveals another genuine scale.

Proof by mixed moments. Set D(z,w)=exp(-kappa w)[S(z)+H(z)/(1-a*exp(w)H(z))]. Mark L by exp(u); the bivariate moment generating series on odd parity is (1-exp(u)D(z,w))^-1; even multiplies by S(z). Here D(rho,0)=1, D_w(rho,0)=0 and D_ww(rho,0)=v. Near rho, 1-D(z,0)=A sqrt(1-z/rho)+O(1-z/rho); D_w(z,0)=O(sqrt(1-z/rho)), and all fixed higher mark derivatives have finite Puiseux expansions. The second derivative value comes from differentiating the geometric arity law (j-1), with zero contribution from S tokens.

Differentiate p times in u and 2q times in w. Each term is a product of j derivatives of exp(u)D divided by (1-D)^(j+1), with a factor for each block in the derivative partition. A singleton w-block loses one factor of (1-D)^-1 in effective order, since D_w vanishes like its square-root denominator. Every block containing a u-derivative consumes at least one of p available u indices; every non-singleton block containing only w-derivatives consumes at least two. Thus effective denominator order is at most p+q+1. Equality requires precisely p u-singletons and q pairs of w-indices, no mixed blocks or single w-blocks. Their leading numerator is (p+q)! (2q)!/(q! 2^q) v^q. This also follows by expanding [1-D(z,0)-u-(v/2)w²]^-1 at leading order. In the even case multiply by limiting S(rho), which cancels on normalization.

The sole leading singularity and transfer therefore yield
```
lim E[(L/sqrt(m))^p ((K-kappa L)/m^(1/4))^(2q)]
= (2q-1)!! v^q E[X^(p+q)].
```
Here Rayleigh moments are E[X^j]=j! sqrt(pi)/(A^j Gamma((j+1)/2)), matching the coefficient ratios. With an odd number 2q+1 of w-derivatives the effective denominator still has order at most p+q+1, so its normalized moment tends to zero. Terms less singular are negligible by Puiseux transfer (analytic terms contribute no leading coefficient). These are exactly mixed moments of (X,sqrt(vX)G), whose joint mgf is finite near zero because E exp((s+vt²/2)X) is finite for every real s,t. The multivariate moment theorem and second-moment tightness give the assertion.

In the moving window, the critical law is reweighted by exp(lambda K/sqrt(m)). Pass070 gives uniform exponential integrability for K/sqrt(m) at every positive tilt, and K/sqrt(m)=kappa L/sqrt(m)+m^-1/4 (K-kappa L)/m^(1/4) converges jointly to kappa X. Tilt convergence gives the asserted joint distribution with unchanged conditional Gaussian kernel.

Three roots: [common Gaussian rank trace inversion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-gaussian-rank-trace-inversion.md) models a random Gaussian layer attached to an underlying rank profile; [adaptive mass lattice third-order dead zone](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-mass-lattice-third-order-dead-zone.md) distinguishes a smaller fluctuation scale after the leading mass settles; [beta-window signed Pascal triangles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-window-for-signed-pascal-triangles.md) retains a moving marked order instead of pooling moments. Shannon's actual named Walsh-sign register and Weil's arity price motivate retaining K after its leading proportionality is removed. This is a restricted weighted tournament result, not a prime or Collatz proof.
