# One off-center transport simultaneously maximizes every convex test

**PROVED** for a specified coupling with fixed common mean and absolute displacement. This joins the [sharp off-center second moment](https://github.com/eliottcassidy2000/math/blob/eea26ed7d181e83473854148b3ea4d29075d8138/research/erdos-project-zeros-off-center-transport-sharp-envelope.md), the [monotone range check](https://github.com/eliottcassidy2000/math/blob/1a3f1e8ee6b13b19e50af6dadf0e4237e6af6532/research/weil-project-zeros-mean-aware-sharp-moment-transport.md), and the [centered joint-cost all-even-moment result](https://github.com/eliottcassidy2000/math/blob/0bb8411c393a2c7d03d403979084616229e6872d/research/project-zeros-joint-transport-all-even-moments-envelope.md). Here the second transport moment is not prescribed.

Use unit mass on [0,1], common mean 0<μ<1, and w=E|Y−X| in [0,2min(μ,1−μ)]. For **every convex** f on [0,1],
```
|E f(Y)−E f(X)| ≤
 μ [f(1)−f(1−w/(2μ))]
 +(1−μ) [f(0)−f(w/(2(1−μ)))].
```
The same two-atom coupling gives equality on the positive side simultaneously for every f. This includes all f(t)=Φ((t−c)²) with increasing convex Φ, for any center c, not just the midpoint. The negative side follows by exchanging the two marginals.

## Proof

Condition on (X,Y)=(x,y). If y≥x, move y to 1 with probability (y−x)/(1−x) and to x otherwise; if y<x, move y to 0 with probability (x−y)/x and to x otherwise. Interpret stationary endpoint cases as unchanged. The conditional y mean and absolute displacement are unchanged, and the target convex expectation does not decrease. Every remaining diagonal pair (x,x) is now replaced by a shared Bernoulli endpoint, taking (1,1) with probability x and (0,0) otherwise. This preserves both means, preserves zero displacement, and leaves the difference of the two convex expectations unchanged. After this second step the target is genuinely endpoint supported, including the formerly stationary mass.

Condition on the endpoint. The upper target gets mass μ and carries exactly w/2 of the displacement, since the lower target carries the other w/2 by the equality of means. Thus the source averages on the two target groups are 1−w/(2μ) and w/(2(1−μ)). Apply Jensen separately. Choosing exactly those source values gives equality for all convex tests at once. For strictly convex f and w>0, equality in the first rounding and conditional Jensen forces precisely that positive extremizer up to splitting its two atoms: stationary interior target pairs cannot remain, and any stationary endpoint mass would make the corresponding conditional source nonconstant (both displacement directions carry positive mass).

## Monotone and arithmetic scope

The two source values are in ascending order with the target values iff w≤2μ(1−μ). This is indeed the entire feasible range for monotone couplings at fixed common mean. For comparison, the common monotone coupling minimizes absolute displacement for its fixed marginals (uncrossing the cost |x−y|). The independent coupling of those *same* marginals has absolute displacement at most E[X+Y−2XY]=2μ(1−μ), using |x−y|≤x+y−2xy for [0,1]. Thus the same convex envelope is also sharp among monotone couplings throughout their feasible range.

For f(t)=t² the formula is w−w²/(4μ(1−μ)), which feeds the original chart-rank identity. For a nonsymmetric convex f the terms are signed separately; one need not mistake this for the absolute losses on the two sides. Rounding is an extremal comparison of probability laws, not an operation on the arithmetic filtrations or an asserted identity for higher chart-rank observables.
