# The second split-conductor budget at odd cardinality divisible by three

2026-12-12. Continues [Gauss's minimum-layout theorem](https://github.com/eliottcassidy2000/math/commit/f77d9a6f5102c77582639b2a7e0d57ea0b23632c/05-knowledge/results/gauss_erdos25_unrestricted_axis_and_prime_derivative_budget_20261212.md) and the [split-conductor formulation](https://github.com/eliottcassidy2000/math/commit/c9b8a9dada5edebc578410e4a78ba7e2f91ff8ee). For k distinct integer marks A let D(A)=lcm_(i∈A) ∏_(j∈A,j≠i)|i−j|, and normalize by (k−1)!. For odd k≥3:

1. There is no layout with normalized budget 2.
2. A layout of normalized budget 3 exists iff 3 divides k. Then the only layouts, up to translation and reflection, are 0,1,…,k with the mark k/3 removed. This is the exact second-cheapest layout in that case.
3. If a layout of normalized budget 4 exists, then either it is a one-hole layout (impossible for odd k), or k=4t²−1 and its only possible form, up to translation, is 0,…,k+1 with the two marks (k+1)/2±t deleted. This is a necessary condition only.

## Endpoint test

Write k=2c−1, c≥2, and translate so the extremes are 0 and L. The product of their derivative magnitudes is L² times the product of x(L−x) over the 2c−3 interior marks. At fixed L the minimum is attained by using the closest positions to the two endpoints: take both positions at each distance 1,…,c−2, plus one at distance c−1. The resulting lower bound is increasing in L, since both L and each x(L−x) with fixed x increase. At span L=k+1=2c its square root normalized by (k−1)! is

    2(2c−1)/sqrt((c−1)(c+1)) > 3.

At span L=k+2=2c+1 it is

    2(2c+1)(2c−1)/[(c+1)sqrt((c−1)(c+2))] > 4.

The inequalities follow by squaring (and hold also at c=2). The lcm is at least the larger endpoint magnitude and hence at least their geometric mean. Thus budgets 2 and 3 force span at most k. Span k−1 is consecutive and costs 1. Span k is a one-hole layout, whose exact normalized cost is k/gcd(k,h) for a hole at h by Gauss's formula. This proves the first two statements, including the classification when 3 divides k. For completeness the integrality of a normalized budget follows from Lagrange interpolation of binom(T,k−1): its leading coefficient is 1/(k−1)!, and the interpolation coefficients have denominators dividing D(A) at these integer evaluation points.

## The remaining budget-4 candidate

Only span L=k+1=2c remains. Write its two holes as c+x,c+y with x<y. The endpoint derivatives normalized by (k−1)! are k(k+1)/[(c+x)(c+y)] and k(k+1)/[(c−x)(c−y)]. To be ≤4 both require

    xy−c|x+y| ≥ −c/2.

If s=|x+y|≥1, then xy−cs≤s²/4−cs≤1/4−c<−c/2, since s<2c and the middle quadratic decreases over that range. Thus y=−x and put t=|x|. The quotient of the proposed conductor 4(k−1)! by either endpoint derivative is 4(c²−t²)/(2c(2c−1)). It is at least one but strictly less than two, and must be an integer. It therefore equals one, forcing c=2t² and giving the stated candidate. Controlling the interior derivatives may rule out further candidates; it is not assumed here.
