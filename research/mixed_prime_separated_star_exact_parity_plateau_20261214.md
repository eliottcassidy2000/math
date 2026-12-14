# The exact parity price at a separated singleton-star median

The [singleton-star formula](https://github.com/eliottcassidy2000/math/blob/430969c05a05fa563281ffde059c002904f3073b/research/mixed_prime_linear_budget_full_denominator_singleton_shifts_20261214.md) converts the center choice into a [parity-constrained median](https://github.com/eliottcassidy2000/math/blob/8f8e56e06c1d64a9df31213b43573a6fcbbd219d/research/mixed_prime_three_cube_optimum_and_four_cube_full_denominator_20261214.md). One separation condition yields a closed form: no subset-sum search is required.

**Theorem.** Let p₁<⋯<p_s be distinct sheet primes, s≥4, and let D=2^(s−1), S=Σp_i, L=p₁+⋯+p_{s−3}. Suppose **p_{s−2}>L**. Define W as the total residual sum over the lower half of the residual multiset described below. The unrestricted minimizing center interval is [L,p_{s−2}], with normalized cost S−W/D. For the full denominator D the exact answer is:
- W odd: every integer center in the interval wins, with the same cost.
- W even: the sole winner is center **L−1**, at cost **S−W/D+3/D**.

The optimization here is within equally signed singleton-shift stars. It is not a lower bound for other trades or a result on the unrestricted Erdős #600 conjecture.

**Proof.** For each subset I of sheet indices put R(I)=Σ_{i∈I}p_i−max_{i∈I}p_i, taking it to be zero when I is empty. The array having central weight c and one unit shifted cube of weight p_i in each direction costs
```
C(c)=S+c−Σ_I min(c,R(I))/D.
```
At a nonzero residual from retained subset J (the indices left after dropping the largest), let i be its maximum index. It occurs s−i times, because any larger index can be the dropped one. Count with multiplicities even when subset sums collide. In particular the two highest possible retained indices s−2 and s−1 each account for 2^(s−2) observations. Exactly D observations therefore lie on those two levels, and every one is at least p_{s−2}. The other D lie at most L, with maximum L occurring exactly three times, from the full set of the first s−3 indices and each of three removed larger indices. The median interval and cost follow at once. The integer update D(C(c+1)−C(c))=D−#{R>c} makes convexity and all endpoint claims explicit.

On the median interval the subtracted numerator is W+Dc, so its parity is W mod 2. When W is even, lowering c from L to L−1 raises cost by 3/D, because precisely the three observations at L change from saturated to unsaturated. It flips the numerator to odd. Further left strictly raises the cost by convexity. Moving right, only observations of multiplicity two are crossed until reaching p_{s−1}, even if some residuals on that level collide. Thus the numerator stays even on the right through c=p_{s−1}. For any c≥p_{s−1}+1 the increase over the plateau is at least 2(c−p_{s−2})/D, because at least two observations at p_{s−2} became saturated immediately past that endpoint. This is at least 4/D, so the right cannot tie the left repair.

**Linear-size readout.** For i≤s−3 there are 2^(i−1) retained subsets with maximum i. Their total residual is 2^(i−1)p_i+2^(i−2)Σ_{j<i}p_j, with the second term zero at i=1. Multiply by s−i and sum to obtain W; zero residuals contribute nothing. The formula does not rely on uniqueness of subset sums among the older primes.

For {2,3,5,7} one gets L=2, W=6, and the unique center 1 gives 133/8. For {3,5,11,23} one gets L=3, W=9, and centers 3 through 5 all give 327/8. For {2,3,5,17,31,67,131} one gets L=27 and W=700; the unique center 26 gives 15687/64. Here the first eligible center is 4, far below the cheapest one. Direct enumeration of every integer center through the largest residual plus one checked eight banks of ranks four through eight, including both parities. Beyond that range cost grows by one per step.
