# The positive-pool optimum has a sharp second exponential term

For nonnegative normalized positive-lag weights, let C_K be the infimum of ||(1+P)^(-1)||₁ for detectable P supported on lags 1,…,K. [Hadamard's geometric pool](https://github.com/eliottcassidy2000/abstract-structures/blob/9acf275e638bc5d190265a811e81311696425a25/abstract-concepts/hardy-littlewood-geometric-pool-with-exact-inverse-norm.md) and [Euler's sharp lower bound](https://github.com/eliottcassidy2000/math/blob/29372c26df636e915e9c5e65cc16bb0bc86621e1/research/hardy-littlewood-positive-pool-sharp-leading-excess.md) give the first excess term. The next term, including its leading factor K, is also sharp:
```
C_K = 3/2 + 2^(−K) + (K/2)4^(−K) + O(4^(−K)).
```
The retuned geometric pool achieves this precision. The proof uses both the *first* absent renewal coefficient and the mass *strictly beyond* it; replacing either by an undifferentiated tail loses this term.

## Notation and upper bound

Write n=K+1 and q=2^(−n). Set H=(1+P)^(-1), split 1−H=A−B coefficientwise with A,B nonnegative and constant coefficients zero, and use b=B(1), a=A₁, s=A(1)=1/2+b, and δ=s−a. The norm is 3/2+2b. Put U=A/(1−A), S=(1+P)/(1−A). The exact positive identity is U−P=B S. In particular U_n=(B S)_n and ∑_(j≥n)U_j≤b S(1)=2b/(1−s).

The geometric weights r^j give r^n=2r−1 and b=(||H||₁−3/2)/2. With u=r−1/2, this gives 2u=q(1+2u)^n and then u=q/2+nq²/2+O(n²q³). Thus ||H||₁=(1+r)/(2−2r)=3/2+2q+2(n+1)q²+O(n²q³). It suffices to prove b≥q+nq²−O(q²) among pools satisfying the accompanying upper bound b≤q+(n+1)q²+O(n²q³).

## Bootstrap: the total positive mass off lag one is O(q)

The following argument proves a stronger concentration estimate than δ=O(1/n). Collapse all A steps of length at least two to length two, replacing A by a z+δ z². This cannot increase any renewal tail sum, since every path of r steps retains its weight and weakly shortens. The collapsed coefficients at positive j are
```
[ z^j ] (1−az−δz²)^(-1) = (λ^(j+1)−ν^(j+1))/(λ−ν),
λ=(a+√(a²+4δ))/2,   ν=a−λ.
```
We have s≤λ≤√s and λ−s=δ(1/λ−1). At an even j∈{n,n+1} the coefficient is at least λ^j/2. The total actual tail is O(q), so λ≤1/2+O(1/n), and δ=O(1/n). Now ν=O(1/n), λ=1/2+δ+O(δ²+q), and the collapsed total tail from n onwards is (2+o(1))λ^n. Comparing with the actual tail bound (4+o(1))q gives
```
0 ≤ nδ ≤ (log 2)/2 + o(1).
```

Since all A mass at indices >n is at most the tail, ∑_(2≤j≤n) A_j ≥δ−O(q). Count at n only the all-one paths and the paths with one nonunit step:
```
U_n ≥ a^n + Σ_(j=2)^n (n−j+1)a^(n−j) A_j
    ≥ a^n + (n−1) a^(n−2)(δ−O(q)).
```
For a near 1/2 the displayed multiplier (n−j+1)a^(n−j) is minimized at j=2 (among indices 2 through n), by successive ratios, including the final constant endpoint. Since a≥1/2−δ, division by q gives at least e^(−2c)(1+4c)−O(nq)−o(c) with c=nδ. The error o(c) is uniform here: Taylor's log correction is O(nδ²), and replacing n−1 and a^(−2) in the second contribution costs O(δ+nδ²). On 0≤c≤(log 2)/2+o(1) the function e^(−2c)(1+4c) is at least 1+κc for an absolute κ>0 (its derivative changes sign once, and its value at (log 2)/2 is >1).

On the other hand, ||S−(1−z/2)^(-2)||₁=O(δ+q): use ||A−z/2||₁=O(δ+q), the summable geometric resolvent identity, and ||P−U||₁=O(q). Thus U_n≤b(1+O(δ+q))≤q[1+O(nq+δ)]. Compare with the lower estimate, absorb o(nδ) and O(δ), and conclude δ=O(q). In particular ||S−(1−z/2)^(-2)||₁=O(q) and a=1/2+O(q).

## Separate the first missing coefficient from the later tail

The term a^n alone gives U_n≥q−O(nq²). In S the two largest limiting coefficients are at indices 0 and 1, both one, and every coefficient at index ≥2 is at most 3/4+O(q). Hence U_n=(BS)_n, together with b≤q+O(nq²), forces all but O(nq²) of the B mass to have indices n−1 or n. Also b=q+O(nq²). Consequently the tail strictly after n in BS is at most 3b+O(nq²): from either of those two B indices it uses at most S(1)−S₀=3+O(q); the small remaining B mass sees bounded S(1).

Let δ_>=∑_(j>n) A_j. Within that same strict U tail, count all-one paths and paths with exactly one step drawn from A_{>n}, with all other steps one. These disjoint families contribute at least
```
a^(n+1)/(1−a) + δ_>/(1−a)² = q+4δ_>+O(nq²).
```
Equality of the strict tails of U and B S therefore gives δ_>≤q/2+O(nq²). This is the useful strengthened tail constraint: the original bound on total discarded A mass is not precise enough.

Return once more to the first missing coefficient, now replacing δ−O(q) by δ−δ_> in the lower bound. Since a=1/2+b−δ with all corrections O(q), ordinary Taylor expansion gives
```
U_n/q ≥ 1+2n(b−δ)+(4n−4)(δ−δ_>)−O(n²q²)
      ≥ 1+2n(b−δ_>)−O(n²q²)
      ≥ 1+nq−O(n²q²).
```
Use U_n≤b(1+O(q)) to obtain b≥q+nq²−O(q²); the n²q³ remainder is o(q²). Replacing n=K+1 and q=2^(−K−1) gives the asserted second exponential term. The O(4^(−K)) constant is not determined here, nor is the exact fixed-K minimizer. This is a quantitative inverse-optimality result, not a four-prime density estimate.
