# Diamond stability of the regular angle determinant

Fix 0<λ<2. For a regular tournament T of odd order n, define P_λ(T)=det(I−λA_T/n), with ordinary adjacency A_T. Let I_n be the cyclic interval tournament, and D(T) count induced four-site cards consisting of a cyclic triangle and a source or sink. There are positive constants c_λ,C_λ independent of n and T such that
```
c_λ D(T)/n⁴ ≤ P_λ(T)−P_λ(I_n) ≤ C_λ D(T)/n⁴.
```
In particular determinant sequences asymptotically minimize this observable exactly when they can be edited into a carousel in o(n²) arcs. If the uniform subcritical determinant approximation in the score-assisted angle model is used, this characterizes asymptotically hardest regular-board sequences in that model. The theorem here compares determinants, not exact finite-n recovery probabilities.

## Two-sided comparison

Put S=A−Aᵀ, d=(n−1)/2, a=1+λ/(2n), b=λ/(2n), τ=b/a. Regularity gives S1=0, hence
```
P_λ(T)=(1−λd/n)a^(n−1) Σ_r τ^(2r) Σ_{|U|=2r} Pf(S[U])².
```
The [coefficientwise Pfaffian floor](https://github.com/eliottcassidy2000/each-problem/blob/19565d7242a7646502c71ba32c6527445b9823c5/tournaments/nemenyi-carousel-coefficientwise-minimum-20261227.md) says all these squares are at least one and all are one for the carousel. The r=2 summand difference is exactly 8D(T); all others are nonnegative. This proves the lower bound since the outside factor is at least 1−λ/2 and nτ is bounded away from zero for fixed λ>0.

For the upper bound a card U without a diamond has Pfaffian square one. To see this, switch signs so one vertex becomes a source; each four-principal Pfaffian magnitude is switching invariant, so absence of diamonds is preserved. A triangle among the remaining vertices would now form a diamond with that source. The remaining orientation is therefore transitive and so is the switched card. Thus for each r≥2, at most D(T) binom(n−4,2r−4) terms can differ from one. Each difference is bounded by ((2r−1)!!)^2. Use τ≤λ/(2n), a^(n−1)≤exp(λ/2) and binom(n−4,2r−4)≤n^(2r−4)/(2r−4)!. This gives the explicit permissible constant
```
C_λ = e^(λ/2) Σ_{r≥2} (λ/2)^(2r) (2r)_4 binom(2r,r)/4^r
    = e^(λ/2) z⁴ (d/dz)^4 (1−z²)^(−1/2) |_{z=λ/2}.
```
The series converges on the entire subcritical range, so higher minors do not require trimming to any fixed order.

## Edit stability

A diamond has just one special source/sink. Hence the sum over roots of the number of cyclic triples in their two shores is D(T). A root with at most D(T)/n such triples gives, by the [rooted repair lemma](https://github.com/eliottcassidy2000/each-problem/commit/d672b44fac58ecce0486c7a8341e397ceed0202a), at most 4 sqrt((n−1)D(T)/n) arcs to a carousel. In the other direction each changed arc can affect at most binom(n−2,2) four-cards. Thus D=o(n⁴) is equivalent to o(n²) edit distance. In particular a positive normalized edit distance produces a uniform positive gap for each *fixed* 0<λ<2, though the constants above are not uniform at the endpoints.

Archive links: the [Pfaffian extremal floor](https://github.com/eliottcassidy2000/each-problem/blob/19565d7242a7646502c71ba32c6527445b9823c5/tournaments/nemenyi-carousel-coefficientwise-minimum-20261227.md) fixes the sign of every coefficient; [rooted triangle localization](https://github.com/eliottcassidy2000/each-problem/commit/6851293d7088f488809a931a64573bb7f04fdc98) detects the actual physical defect before summing it; [rooted carousel repair](https://github.com/eliottcassidy2000/each-problem/commit/d672b44fac58ecce0486c7a8341e397ceed0202a) converts that one-root defect to named edits. This does not transfer the same stability conclusion to Hamilton path counts or to arbitrary nonregular score classes.
