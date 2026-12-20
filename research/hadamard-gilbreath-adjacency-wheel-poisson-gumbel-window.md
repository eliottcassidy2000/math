# Uniform coupon-collector transition for a marked adjacency wheel

Start with the [exact after-span wheel](https://github.com/eliottcassidy2000/math/blob/bf78cb2d73520593e74272e7dea043c6a86491e5/research/hadamard-gilbreath-adjacency-wheel-pure-death-tail.md). Fix one marked-safe phase through an integer B at least the tape span. It leaves j named holes and k protected marks. At each subsequent wheel prime p the experiment is an independent draw: each named hole has its own distinct allowed residue, of probability 1/d_p where d_p=p−k; the other permitted residues hit none of those holes. Thus the problem is an inhomogeneous coupon collector with a null outcome. This conditions on a particular phase through B; it is not a probability statement about actual prime tuples.

Set s=∏(1−1/d_p), λ=js, and D=∏(1−1/(d_p−1)²), with products over B<p≤Y. For j≥2 and U the number of holes not yet hit,
```
E U = λ,
Var U = λ + j(j−1)s²D − λ².
```
The two-hole computation is exact: (1−2/d)/(1−1/d)² = 1−1/(d−1)². For j=1 the pair term is absent.

**Coupling and uniform bound.** Condition on hole i never being hit. At each draw originally landing on i, replace it with an independent draw from the allowed residues other than i. Keep all other draws. This gives the correct independent conditional laws and can only create new hits on other holes, so their non-hit indicators are negatively related. The standard [Stein–Chen variance bound for negative relation](https://user.math.uzh.ch/barbour/pub/Barbour/BBrown_PointProcess.pdf#page=3) gives
```
TV(Law(U), Poisson(λ))
 ≤ (1−exp(−λ)) [s + (j−1)s(1−D)]
 ≤ (1−exp(−λ)) [s + λ/(B−k−1)]
```
for B−k>1. The second line uses the sum of 1/(p−k−1)², bounded by the corresponding integer tail. There is also a one-sided bound Pr(U=0) ≤ (1−s)^j: the conditional coupling shows that conditioning on i surviving makes any named set of other holes *more* likely to be fully hit. Bayes then gives Pr(i is hit | that set is fully hit) ≤ 1−s; multiply along an ordering of the holes.

**Gumbel completion window.** Use the clock t(Y)=−log s(Y), not the prime cutoff itself. At t=log j+c with c bounded, λ=e^(−c), so the probability of full coverage is exp(−e^(−c))+O_c(1/j) uniformly over marked tapes and starting phases. Indeed there are at least j+k distinct integer offsets in the span, so B−k≥j−1. The bound also holds at the first prime crossing the designated clock value, since each clock step is O(1/j) in this regime. The result is a moving-pattern theorem; it does not take a fixed-pattern first-order approximation and substitute a growing number of holes. If the initial phase is random rather than fixed, condition on its hole count and mix these Poisson laws. The mixing variable is generally necessary.

In the prime-site problem one still has to produce a simultaneous marked-prime hit in an appropriate residue class. The coupon limit establishes no such hit.
