# Eight local windows are never a regular simplex

The [eight-window example at p=17](https://github.com/eliottcassidy2000/abstract-structures/blob/2dcdd808849d1a85490589aeedbe730e5c8ad62f/abstract-concepts/fermat-local-four-windows-tetrahedral-eight-not-simplex.md) extends to every admissible test prime p≡1 mod 8. In the Gaussian limit the lag-one and lag-four correlations are strictly **below −1/7**, and lag two and lag three are strictly **above −1/7**. (Lag three need not be positive at every prime.) The regular-simplex value would be −1/7 for all distinct pairs.

## Character curvature and its strict comparison

Use c(x)=Σ_(1≤l<p) (x−l)_+ χ_p(l) on the circle of length p, with c(0)=0; see the [quarter-to-half doubling argument](https://github.com/eliottcassidy2000/math/blob/db8b36b7f1bc7fb4bbb18b491c9748fb16d9f15a/research/erdos-fermat-four-window-tetrahedral-brownian-clock.md). Put κ=p^(3/2)/(2π²). The Fourier series obtained by integrating the slope jumps twice is

    c(x)=κ Σ_(n≥1) χ_p(n) [1−cos(2πnx/p)]/n².

Indeed the quadratic Gauss sum at p≡1 mod 4 is √p, so the nth coefficient of the second derivative is χ_p(n)/√p. The additive constant is fixed by c(0)=0. With χ_8(n)=(2/n), the primitive real character modulo 8 (zero on even n), cos(πn/4)−cos(3πn/4)=√2 χ_8(n). Therefore

    c(p/2) = (3κ/2) L(2,χ_p),
    c(p/8)−c(3p/8) = −κ√2 L(2,χ_p χ_8).

Both L-series have absolutely convergent Euler products. At 2 the ratio L(2,χ_pχ_8)/L(2,χ_p) has factor 3/4; at odd primes with χ_8=1 the factor is 1. At an odd prime ℓ with χ_8(ℓ)=−1 the factor is (1−χ_p(ℓ)/ℓ²)/(1+χ_p(ℓ)/ℓ²), minimized at χ_p(ℓ)=1. Thus the ratio is at least L(2,χ_8)/ζ(2)=3/(4√2). To check the evaluation, apply the same slope-jump Fourier calculation at modulus 8: the character's Gauss sum is √8 and its integrated slope evaluated at x=4 is (4−1)−(4−3)=2, giving L(2,χ_8)=π²/(8√2). The lower bound is **strict**: CRT specifies a reduced class modulo 8p with both character values −1, and [Dirichlet's theorem](https://arxiv.org/abs/0808.1408) supplies an odd prime in it. Consequently c(p/8)−c(3p/8) < −c(p/2)/2.

## What this forces in the covariance

Let A_j be the limiting per-digit variance of j contiguous windows, j=0,…,8, as in the general covariance formula. The digit formula has the shape A_j=a u(1−u)−b c(pu), u=j/8, where a,b>0 are independent of j for fixed p. Symmetry gives A_(8−j)=A_j. Doubling gives A_2=3A_4/4 and A_1+A_3=11A_4/8 (use the doubling identity at x=p/4 for the latter). The strict character inequality gives A_1−A_3>−A_4/2, since the quadratic contributions have difference exactly −1/2 of their value at u=1/2. Therefore A_1>7A_4/16.

The consecutive-window second differences now give

    ρ(1)=ρ(4)=3A_4/(8A_1)−1 < −1/7,
    ρ(2)=−A_4/(16A_1) > −1/7,
    ρ(3)=1−A_4/(2A_1) > −1/7.

This separates the eight-window covariance from the simplex at every admissible prime. It is an exact local-model statement, not a result about which Fermat numbers are prime.
