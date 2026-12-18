# Project Zeros: keep the mean, absolute cost, and squared cost together

Normalize to a probability coupling in [0,1] with E X=E Y=μ. Put w=E|Y−X|, d=w/2, s=E(Y−X)², and M=E(Y²−X²). The two precedents are the [joint squared-cost bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff7f84fa88e5b4d1174d03ff21dfd20acbe3756e/sources/heraclitus-project-zeros-sharp-joint-transport-second-moment.md) and the [off-center mean envelope](https://github.com/eliottcassidy2000/math/blob/eea26ed7d181e83473854148b3ea4d29075d8138/research/erdos-project-zeros-off-center-transport-sharp-envelope.md). They imply the two upper bounds w−s and w−d²/[μ(1−μ)]. The minimum of the two is **not** generally sharp.

### Exact regimes

Suppose 0<μ<1 and 0<d≤min(μ,1−μ). Define s₀=d²/[μ(1−μ)].

1. With unrestricted matching the full feasible range of s is [4d²,2d], and throughout **s₀≤s≤2d** the exact maximum of |M| is **w−s**. At s<s₀ the mean-only upper bound is strict.
2. If the coupling is monotone, every pair satisfies **s≤d** after integration. For d≤μ(1−μ), the exact maximum is still w−s at every **s₀≤s≤d**, and all these s occur.
3. At the unrestricted lower endpoint **s=4d²**, the exact maximum is **2w min(μ,1−μ)−w²**. For example μ=1/4, w=1/4, s=1/16 gives maximum 1/16; the minimum of the two older bounds is 1/6.

To see the unrestricted range, Cauchy–Schwarz and |Y−X|≤1 give 4d²≤s≤2d. A constant absolute displacement w is attainable with equal masses on positive and negative moves: for μ≤1/2 take targets 2μ and 0, and sources 2μ−w and w. Reflect the interval to treat μ≥1/2. At constant absolute displacement the two masses are forced to be equal; the largest possible positive-minus-negative target mean difference is 2min(μ,1−μ), giving item 3. The upper endpoint 2d is attained by moving mass d each way between 0 and 1 and placing the remaining mass at endpoints to meet the common mean. Convex mixtures cover intermediate s.

For item 1, keep Y at the endpoints with probabilities μ and 1−μ. On Y=1, the positive displacement has integral d and squared integral in [d²/μ,d]; on Y=0 the negative displacement gives [d²/(1−μ),d]. All intermediate values are realized by mixing constant and endpoint displacements within each group. On endpoint-target moves M=w−s identically. Conversely equality in that bound requires actual positive moves to end at 1 and negative moves at 0, so the directional Cauchy bounds require s≥s₀. Equality in the *mean-only* bound is already confined to constant displacement on each endpoint group, hence to s=s₀, which proves strictness below it. Compactness of the probability measures on the square makes the strict upper bound strict for the supremum as well.

For item 2, call the largest essential positive and negative displacements a and b. Any positive and negative pair in a monotone support have comparable coordinate order; their displacements sum to at most 1, by subtracting the ordered gaps in the two coordinates. Thus a+b≤1 and s≤d(a+b)≤d. When d≤μ(1−μ), choose a≥d/μ, b≥d/(1−μ) with a+b=1. In the endpoint-target construction, cap positive and negative displacements by a and b. Every source sent to 0 is at most b, and every source sent to 1 is at least 1−a=b, so the coupling is monotone. The largest second moment there is d(a+b)=d, obtained by mixtures of zero and the respective cap; the constant within each group gives s₀. Mixing at fixed caps gives every value between.

## Exact finite-dimensional optimization for the remaining unrestricted range

Here is a sharp reduction, without a limiting discretization, for fixed (μ,d,s) anywhere in the feasible region. For a pair with displacement magnitude z, keep z and its sign fixed. Its admissible target y lies in [z,1] for a positive move or [0,1−z] for a negative move. The moment expression is affine in y at fixed signed displacement. Split each pair into endpoint targets of that interval in proportions preserving y. This preserves y's mean, the mean of x, absolute and squared cost, and the objective exactly.

There are now four types. For each type i take mass m_i, integrated displacement d_i and integrated squared displacement s_i:

| Type | (x,y) | Contribution to E Y | Contribution to M |
|---|---|---:|---:|
| P₀ | (0,z) | d_i | s_i |
| P₁ | (1−z,1) | m_i | 2d_i−s_i |
| N₀ | (z,0) | 0 | −s_i |
| N₁ | (1,1−z) | m_i−d_i | −2d_i+s_i |

Impose Σm_i=1; the positive and negative d_i each sum to d; Σs_i=s; the E Y column sums to μ; and, for each i,
```
0≤s_i≤d_i≤m_i,     d_i²≤m_i s_i.
```
These are linear and rotated second-order cone constraints. Maximize the sum of the last column. Every feasible point is an actual coupling: if d_i>0, put mass d_i²/s_i at z=s_i/d_i and the rest of m_i at z=0; otherwise the whole type is stationary. Therefore the optimal value is the exact moment envelope, attained with at most eight atoms. Interchanging X,Y negates M, so the same optimum gives |M|. This optimization does **not** preserve monotone matching in the interior range, and no monotone claim is made there.

For the pinned [Project Zeros chart-rank identity](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M07097.lean#L47-L78), undo normalization by multiplying M by mass times window width squared, then divide by two for the rank-sum comparison at equal mean and cutoff. This uses the [common-height normalization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md), [the actual marked coupling rather than the marginal lists](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-markov-seam-and-truncation-tower.md), and the [common physical slot rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md). It is a finite-measure extremal model, not a global descent or ring compatibility statement.
