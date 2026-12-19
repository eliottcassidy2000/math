# Closed form for the optimal ordered-bin continuation

The [limiting feedback value](./absolute-shtuka-ordered-bin-tail-exact-feedback-limit.md) has the exact formula
```
F(alpha) = (1+3 sqrt(alpha))/(3(1+sqrt(alpha))³).
p_opt(alpha) = alpha/(1+sqrt(alpha))².
```
The optimal transition adds exactly one to the inverse square root of the current fraction. In particular
`F(1/2)=(16 sqrt(2)-22)/3=0.2091389993...`.
There is also a finite-size comparison, uniform for rational 4/A² < alpha <=1 and A>=4: the normalized deficit of the exact rational-bin construction differs from F(alpha) by at most 13/A². This concerns the ordered-bin tail, not all joint Gaussian laws.

## Exact verification and the clock

Write t=sqrt(p), s=sqrt(alpha). The proposed F turns the Bellman objective into
```
p²/alpha + (1-p)³ F(p)
 = 1/3 - 2t² + (8/3)t³ + (1/alpha-1)t⁴.
```
Its derivative is 4t[(1/alpha-1)t²+2t-1], so its unique minimizer is t=s/(1+s). Substitution gives F(alpha) again. To see that this fixed point is the value, sum its Bellman inequality over arbitrary finite paths ending with the ideal payoff 1/3 at least F. This gives a lower bound. Along its own minimizing policy the new inverse square root rises by one, so F at the moving endpoint tends to 1/3. The discount is at most one, and finite truncations followed by the ideal thin tail recover F in the limit. This proves equality and uniqueness of the optimizing next fraction.

If initial r=alpha^(-1/2), after k switches the fraction is (r+k)^(-2), and the width scale multiplier is exactly (r+1)(r+k)/[r(r+k+1)]. Total width thus approaches A(1+sqrt(alpha)), rather than diverging on the limiting optimal route. Expanding the exact value recovers [Euler's three-halves term](https://github.com/eliottcassidy2000/math/blob/5166116d7f9ce44b7ad9397d2f4ca334e02993ed/research/absolute-shtuka-ordered-bin-tail-thin-three-halves-law.md) and gives all subsequent terms: for |sqrt(alpha)|<1 the coefficient of alpha^(n/2) is (-1)^n(1-n²)/3. In particular the next two coefficients are -5 and +8.

## Finite-size comparison

Let delta=A^-2, and normalize stage costs at their current total width B by B³. At a state beta=a/B and next fraction p, the difference between the continuous and exact stage costs is
```
p²/beta - p²/(beta+B^-2 p) <= delta p³/beta².
```
As long as beta>=8 delta, if p<=2 beta the difference is at most 4 delta p. This also holds for all p when beta>=1/2. In the remaining case p>=2 beta and beta<=1/2, the Bellman objective as a function of p has second derivative 2(1/beta-1)+2/sqrt(p). Its residual above F(beta) is at least (p-p_opt)²/(2 beta) >=p²/(8 beta), which covers the lost cost since delta p/beta<=1/8. Thus every step before first beta<8 delta pays at least the drop of F minus 4 delta p. In starting units, these errors sum to at most 4 delta: the weight before a step is W=(A/B)³ and W_new=W(1-p)³, so sum Wp <=1. At first beta<8 delta, the previous cubic lower potential gives remaining local cost >=(1-beta-delta)_+³/3 >= F(beta)-9 delta. If the path terminates earlier, the normalized stop cost 1/(beta+B^-2) exceeds F(beta). This proves the lower bound F-13 delta even when the initial state starts below the cutoff.

For the other direction follow the exact continuum minimizer until first beta<=4 delta. Starting above that cutoff, all switches are strictly feasible: beta B²>4, and p_opt>beta/4 for beta<1, while beta=1 gives p_opt=1/4 and B²>=16. At the last state beta>=delta, so beta B²>=1 strictly and the [explicit thin tail](./absolute-shtuka-ordered-bin-tail-cubic-budget.md) is available. Its local cost is at most 1/3+B^-2, exceeding F(beta) by at most beta+delta <=5 delta (use the cubic lower bound or the derivative bound |F'|<=1). All stage costs were no larger than the continuous costs. The switch list is finite; if its entries are irrational, strict feasibility allows simultaneous rational approximation, preserving the inequality in the infimum. Thus the upper error is at most 5 delta. The finite cost estimate does not assert the continuum policy is the exact finite optimizer.
