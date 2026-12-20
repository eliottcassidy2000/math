# The complete binary bank has an exact finite-depth envelope

The [depth-five extremizer](https://github.com/eliottcassidy2000/math/blob/fe06b586df72359cb1858b187f559de76e88efe3/research/gauss-project11-binary-bundles-exact-depth-five.md) uses one unbroken path and a heavier bank of eight paths. For this whole class of shapes, the optimal prices and ratio can be computed at any depth without enumerating marked trie types. The theorem is restricted to this class and is not a claim of global optimality at another depth.

Suppose the main bank of total price A shares its first s charged levels, then uses a complete binary split over r levels, followed by no further splits for the remaining n−r levels, with n≥r≥1. There are 2^r marked main paths. A second bank consists of one path of price c, already distinct at the first charged level. Allow arbitrary positive prices on the main paths, restrict A/2≤c≤A and require the lone path to maximize mass after the first split, and charge all s+n levels equally. Put

    R = sum_(j=1)^n 2^(−min(j,r))
      = 1 + (n−r−1) 2^(−r),
    x = max(1/2, (s+R)/(s+n)).

Then the maximum ratio in this class is exactly

    (s+n)/(n+s x).

Equality is attained with equal prices A/2^r on the main paths and c=A x. For s=2,n=r=3, R=7/8 and x=23/40; this gives the five-level ratio 100/83 and its prices. For example s=3,n=r=3 gives an unconditional six-level witness with ratio 96/79, and s=3,n=r=4 gives a seven-level witness with ratio 784/637. The six-level value was also [independently certified globally](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b52ba5946a70032d9259e41a07f7e9a7793f3663/research/hadamard-project11-binary-bundle-exact-five-six-depth.md); the seven-level value here is a witness, not a global upper bound.

## Optimize the split for a fixed total depth d

Use r=n: increasing r only decreases R and hence weakly increases the ratio. Then the best split is s=floor(d/2) and n=ceil(d/2) for d≥2. Indeed the denominator at s is the larger of d−s/2 and

    d−s + [s²+s−s·2^(s−d)]/d.

Below floor(d/2) both expressions decrease: the difference of the second for s→s+1 is [−d+2s+2−(s+2)2^(s−d)]/d. At floor(d/2) the second is already the larger of the two (equivalently s+R≥d/2), and for floor(d/2)≤s≤d−2 its difference is positive. To see this for all these s, the difference numerator is concave as a function of real s≥0, since (s+2)2^(s−d) is convex. Its endpoints are positive: at the midpoint end it is at least 1−(floor(d/2)+2)/2^ceil(d/2)>0 for d≥3, and at d−2 it equals 3d/4−2>0. The d=2 case has only one split. The resulting explicit all-depth lower bound tends to 4/3, and its deficit from 4/3 is O(1/d).

## Why balancing is optimal on this shape

The separate cost on the first s levels is sc. At any of the remaining levels it is at most A, since the lone path has weight c. For equal main prices each first child weighs A/2≤c, and the latter loss is exactly A. To compare arbitrary main prices without assuming the separate denominator stays fixed, let m_j be the largest main class mass at level j after the split. Then the separate cost is

    D = sc + nA − E,    E = sum_(j=1)^n (m_j−c)_+.

A useful upper bound on the premium would have to control the effect of E. Instead, for the exact envelope stated here impose that the lone path is a maximizer at each of the latter levels (equivalently, the two first children both weigh at most c). This leaves all equal-price extremizers and is part of the class being optimized. Then E=0 and D=sc+nA for every allowed price vector.

Choose a random main leaf with probability proportional to its weight. Its expected matched weight on each post-split level is (sum of squared class masses)/A, at least A/2^min(j,r) by Cauchy–Schwarz. Thus some main ray scores at least A(s+R), and equal prices make every main ray score exactly that. The other ray scores c(s+n). As the denominator is fixed, equal main prices maximize the ratio at each c, and the common loss is the total weight of all layers minus the larger of these two scores.

Normalize c by A. Below the crossing c/A=(s+R)/(s+n) the resulting ratio increases with c/A: the derivative numerator after cancelling linear terms is n²+sR>0. Above the crossing the common loss is constant and the denominator increases. The constrained optimum is therefore the displayed x. The proof computes an exact shaped-bank answer and retains all the splitter levels rather than pricing only the endpoints. This concerns finite selector costs, not integral descent.
