# Fixed-credit Pell survival has a sharp n^(-3/2) prefactor

The [proportional-credit tails](https://github.com/eliottcassidy2000/math/blob/d58a785f59110bd501aee64fb539b41357a0cc77/research/collatz-square-marked-pell-transition-sharp-tails.md) exclude fixed rung. Fix k≥12 and sample the Pell family on this rung by asymptotic frequencies up to real height, with the height limit taken first. Then the fraction not dropping through the fixed prefix followed by n extra steps is
```
    Θ_k(n^(-3/2) · 2^(-(1−H₂(α))n)),   α=log₃2.
```
This is an order estimate with fixed-k constants, not a claim of a single limiting prefactor: the endpoint lattice offset depends on n.

Set c=log₂3. The remaining credit is fixed A=k log₂(9/8)+log₂(3/8)>0. Under uniform bits subsequent credit increments are X=c·bit−1. Tilt the bit probability to α; the tilted X is centered and has bounded step, span c. For a tape with terminal surplus S_n=sum X, its fair probability is its tilted probability times
```
  exp(−n J − θ S_n),  J=(1−H₂(α))log 2,  θ=log(α/(1−α))/c>0.
```
Survival is min_(i≤n)(A+S_i)≥0. For the lower bound take paths staying strictly above 0 from zero and ending at the unique lattice value y_n∈[c,2c) of S_n (for large n it is attainable). The lattice conditioned local limit theorem of [Vatutin–Wachtel, Theorem 5](https://arxiv.org/abs/0711.1302) gives tilted probability comparable to n^(−3/2), uniformly there: after canceling the survival probability from the formula, its numerator is the ascending ladder renewal value at y_n, which is bounded above and below on that interval. The tilt weight there is a bounded factor times exp(−nJ).

For the upper bound cover the possible end credits A+S_n≥0 by unit intervals [u,u+1), u nonnegative integer. Split the walk into thirds. The first third must stay above −A; its probability is at most C(1+A)/√n. The reversed last third must have all partial sums of X at most u+1; its probability is at most C(2+u)/√n, by the same centered one-sided survival bound applied to −X. Here the bound P_x(no exit by m)≤C(1+x)/√m is the standard finite-variance ladder-renewal bound (see for example [Caravenna–Chaumont, random walk bridges conditioned to stay positive](https://arxiv.org/abs/1204.6148)). These two events use disjoint thirds. Conditional on their full letters, the middle third must end in an interval of length one, whose probability is O(1/√n) by binomial anti-concentration. Thus the killed endpoint interval has mass ≤C_A(2+u)n^(−3/2). Multiplying by exp(−θ(u−A)) and summing proves the upper bound. Even if equality is allowed in these estimates the conclusion is unchanged. The fixed-rung height frequency agrees with the coefficient survival probability by the exact dyadic counting and finite exception calculation, keeping both joins throughout.

The n^(−3/2) records all prefix constraints. Counting only the final height would give n^(−1/2) instead. This is conditional sampling on the marked Pell family, with no claim on an individual seed.
