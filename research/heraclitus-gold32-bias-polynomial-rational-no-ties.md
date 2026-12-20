# Odd lazy-walk bias switches are algebraic, with no later rational tie

[Shannon's Lambert inverse](https://github.com/eliottcassidy2000/math/blob/f7a010c12cf5a9fbd3f65f25c46919f4d365399a/research/shannon-gold32-lazy-walk-threshold-two-corrections-lambert-inverse.md) locates the odd return threshold to vanishing additive error, except near discrete ties. Here is a complementary exact result: **q₁=2/3 is the only rational switch**. For odd prime n=p the threshold has algebraic degree exactly p. A rational input can always be decided with integer arithmetic, even if an asymptotic approximation lies on the wrong side of a nearby odd index.

## A monic integral polynomial

Write x=2(1−q)/q and U=cos Θ with uniform Θ in [0,π]. The [odd threshold](https://github.com/eliottcassidy2000/math/blob/8ed0a52f455bd0e30a7d24bdcd8015c18ddf8c64/research/heraclitus-gold32-lazy-bias-crossover-ladder-asymptotic.md) is the positive root x_n of J_n(x)=E[(1−U)(x+2U)^n]. Its coefficient at x^(n−j) is binomial(n,j) times
```
m_(2k)   = binomial(2k,k),
m_(2k+1) = −binomial(2k+2,k+1)/2.
```
The even coefficients come from the central terms of (e^{iΘ}+e^{−iΘ})^(2k); the odd ones use an extra factor U. The halved central binomial coefficient is integral: complement has no fixed subset among the (k+1)-subsets of 2k+2 objects. Thus J_n is monic integral. J_1=x−1 and J_3=x³−3x²+6x−3.

The strict ladder puts 0<x_n<1 for every odd n≥3. A rational root of a monic integer polynomial would be an integer, impossible in that interval. The fractional-linear change q=2/(2+x) preserves the generated number field. If n=p is an odd prime, p divides all nonleading coefficients by the binomial factor, and the constant is −binomial(p+1,(p+1)/2)/2. The numerator factorial has exactly one p and the two denominator factorials have none, so Eisenstein at p applies. The bias itself therefore has degree p. This does not require the other odd-index polynomials to be irreducible.

For a rational x=A/B∈[0,1] in lowest terms, J_n(x) has denominator dividing B^n and is nonzero for odd n≥3. Moreover |J'_n|≤n·3^(n−1) on [0,1], by the integral and E(1−U)=1. Hence |x−x_n|≥1/[B^n n·3^(n−1)], and the analogous separation in q is at least 2/9 times that. This bound is coarse; it certifies no exact tie, not that a given floating-point calculation suffices.

## Integer comparator

Let q=a/b in lowest terms, c=2(b−a), and U_j=(2b)^j p_j(q). Equivalently U_j is the central coefficient of (a z+c+a/z)^j. Its generating function in the step variable is (1−2c t+(c²−4a²)t²)^(-1/2): expand the central coefficient in pairs of opposite steps and sum the resulting binomial series. Differentiating gives
```
U_0=1, U_1=c,
(j+1)U_(j+1)=(2j+1)c U_j + j(4a²−c²) U_(j−1).
```
The sign of 2b U_j−U_(j+1) is the exact sign of p_j−p_(j+1). The strict odd ladder makes the negative signs an initial block of odd indices. This exact comparator can check two candidate odd indices suggested by Lambert's inverse, or find the first nonnegative odd index by an exponential bracket followed by binary search. For q=2/3, equality at j=1 is explicit; it never recurs at a rational activity.

| Rational activity | Last failing odd index | First positive odd index |
|---|---:|---:|
| 3/4 | 3 | 5 |
| 9/10 | 17 | 19 |
| 19/20 | 49 | 51 |
| 99/100 | 357 | 359 |
| 999/1000 | 4939 | 4941 |

The arithmetic here is about a comparison-cube model for the elliptic trace study, not a claim about rank or BSD.
