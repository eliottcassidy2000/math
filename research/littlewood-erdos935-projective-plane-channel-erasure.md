# Projective-plane coefficient budgets: exact channel erasure costs

The [identical-menu overlap reduction](https://github.com/eliottcassidy2000/math/blob/02018551d38ca21c1ba86c8e5362865397e5b4d3/research/littlewood-erdos-higher-full-overlapping-pair-channels-odd-cycles.md) works with hyperedges, not just pairs: for odd squarefree r, place a vertex at each prime p|r, let a channel s see exactly the primes not dividing s, give it cost r+s, and put demand a_p=1/(p−1). The leading comparison exponent on k identical sites is k/2 times the minimum weighted fractional cover. This is also the [overlap hypergraph comparison](https://github.com/eliottcassidy2000/math/blob/0bcdbd6aa2253b18f4d628c03b38608647ab3634/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md). The following calculation adds an exact **physical channel deletion** rule.

Put the prime names on points of a projective plane of order q. For each line ℓ allow just s_ℓ=r/∏_(p∈ℓ)p. Let M be point-by-line incidence, c the line cost vector, t=M⁻¹a and y=M⁻ᵀc. Taking fixed many sufficiently close large primes makes both t and y strictly positive by continuity from uniform demands and costs. In that case t is the unique optimum: it is primal feasible and y is a positive dual certificate, requiring all demands tight. The matrix identities are

    MMᵀ=qI+J,
    M⁻¹=(Mᵀ−J/(q+1))/q.

Delete a line ℓ of minimum mass t_ℓ. Then the exact increase in minimum cover cost is

    q(q+1) t_ℓ min_(p not on ℓ) y_p.

Indeed any new feasible cover t' has a nonnegative surplus b=Mt'−a and costs exactly yᵀb extra. To make t'_ℓ=0, the inverse formula forces total surplus at off-line points to be at least q(q+1)t_ℓ; surplus on the line only increases the required amount. Attain the bound by placing that full surplus on the cheapest off-line point p. Every line through p gains q t_ℓ, every other line loses t_ℓ. Minimality of t_ℓ ensures that all new masses are nonnegative. The statement also holds for any deleted line which is minimum among the lines not through its cheapest off-line point. Multiply this cost by k/2 for the comparison exponent; no claim of an integer realization is made.

## Fano witness on seven actual comparison primes

Use labels 0,…,6 with primes (101,103,107,109,113,127,131) and lines (012,034,056,135,146,236,245). Here r=228098450046409. With D=∏(p−1)=214220837376000, the seven values of 6D t are

    5282497624320, 4607667832320, 2963084785920, 3844093559040,
    3474634544640, 3449396240640, 3393813911040.

The values of 6y, in point order, are

    456197340717532, 456197312143396, 456197276925100,
    456197246535196, 456197213163988, 456197101455988,
    456197072578876.

Delete line 056. The cheapest off-line point is 4 (prime 113). The entire correction raises just the three lines through point 4 by twice the erased mass, and lowers the other four lines by the erased mass. The exact cost before the common k/2 factor is 1351751021705315988833448960 / 1285325024256000. In contrast with the degree-two cycle case, the central mechanism is the two-level inverse coming from one incidence at every pair of points; it both predicts the correction and certifies its minimum price.
