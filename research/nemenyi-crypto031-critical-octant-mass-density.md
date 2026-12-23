# Exact critical octant mass density (nonconcentrating unlike the supercritical angle)

Circular pass 073 (000031 manifest only; independent analytic probability, source methods excluded). Continue pass072 critical size-biased mass with a*=tau². Let M_C be total paired half-size in carousel steps. Define p=C'_H(tau)/(S'_H(tau)+C'_H(tau))=1/(1+tau²), q=1-p. Then for either parity M_C/m converges to a random variable X in [0,1] with exact density
```
f(x)=p q / [2 (p²(1-x)+q² x)^(3/2)], 0<x<1.
```
In particular its mean p≈.771844506346, variance pq/3≈.058700188123 and P(X<=1/2)≈.149478257573. Thus critical mass has order-one fluctuations rather than concentrating at the extrapolated supercritical angle. This is a closed-form aggregate of the critical independent Bernoulli-colored PD(1/2,1/2) mass partition, with no need to assume a stable-law representation. More generally the result holds for any p in (0,1) arising as the share of the positive square-root coefficient of the marked token generating function.

Proof. Mark C mass by w: denominator 1-S(z)-C_(a*)(zw). The leading singular part near x=y=rho in B(x,y)=1/(1-S(x)-C_(a*)(y)) is
A^-1 [q sqrt(1-x/rho)+p sqrt(1-y/rho)]^-1.
For even objects the numerator is S(x), giving only its limiting constant in the leading derivative expansions. Differentiate j times in w at w=1. This computes the falling factorial jth moment of M_C. The leading diagonal singularity is A^-1 (1-z/rho)^(-j-1/2) times the jth derivative at t=0 of g(t)=1/(q+p sqrt(1-t)), multiplied by the even numerator constant when needed. To verify this, use t=(w-1)(z/rho)/(1-z/rho) and expand each of the analytic square-root Puiseux series; a lower-order Puiseux correction contributes a strictly less singular term after each fixed-order derivative, while (z/rho)^j tends to one. Singular transfer and division by the unmarked coefficient rho^-m/(A sqrt(pi m)) give
```
lim E[(M_C/m)^j] = g^(j)(0) Gamma(1/2)/Gamma(j+1/2).
```
Thus the generalized Stieltjes transform of a candidate law must be E[(1-tX)^(-1/2)]=1/(q+p sqrt(1-t)) near t=0. This specifies moments of a compactly supported law, hence uniqueness.

To verify the density, put a=p² and b=q²-p². For real t sufficiently near zero, differentiate sqrt((1-tx)/(a+bx)) in x:
d/dx = -(ta+b)/(2 (a+bx)^(3/2) sqrt(1-tx)).
Integrate to obtain
integral_0^1 (pq/2)(a+bx)^(-3/2)(1-tx)^(-1/2) dx
= (q-p sqrt(1-t))/(q²-p²(1-t))
= 1/(q+p sqrt(1-t)).
The exceptional zero denominator is removable by continuity; p=q case is uniform density. At t=0 normalization follows as well. This establishes the unique limiting law and convergence by compact moment determinacy. Its mean and variance follow by differentiating the transform or by conditioning on the limiting colored mass partition from pass072 (E sum of squared masses=1/3). For p!=q the CDF is pq/(q²-p²) [1/p - 1/sqrt(p²+(q²-p²)x)], giving the stated probability. All statements concern the critical arity weight; fixed supercritical a instead has deterministic limiting mass fraction and sqrt(m) Gaussian deviations (passes 025,027).

Three archive roots: [Catalan fibre mass minimum frustration](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-fibre-mass-residue-minimum-frustration.md) distinguishes prescribed total from individual width allocations; [random Pell/Chowla frozen parity calibration](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chowla-random-pell-uniform-frozen-parity-budget.md) separates fixed marks from independent complement; [Brier weighted phase capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier240-weighted-phase-capacity-and-erasure-register.md) replaces count by mass. Hardy's actual cross-incidence weighted spectral moments motivate retaining the physical mass; Gauss's separate Smith total and maximum conditioning motivates its distribution rather than a single mean. No transfer to unrestricted tournaments or actual primes claimed.
