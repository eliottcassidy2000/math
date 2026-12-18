# Disconnected deadline labels cannot improve worst-prior compression on an interval

The [fixed-prior deadline logger](https://github.com/eliottcassidy2000/math/blob/9f14828c8d9c7a12fed66799c533db8b00f15ff9/research/gilbreath-deadline-fixed-prior-compression-exact-minimax.md) has an exact minimax value with contiguous labels. The same value holds for **arbitrary measurable deterministic labels**, and every optimal partition is contiguous up to endpoint assignment. The new step is the capacity of a compact, possibly fractal, deadline set.

## Compact deadline cells

Use log masses and put g(t)=(1−e^(−t)) exp(−t/(e^t−1)) as in the [geometric-grid calculation](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md). If the nonempty allowed set S has compact closure K, let |K| denote its Lebesgue measure. Write ℓ_j for the lengths of the open intervals complementary to K *inside its convex hull*. Its capacity is exactly
```
exp(C(S)) = 1 + |K|/e + Σ_j g(ℓ_j).
```
In particular a positive-length hole incurs a strictly positive contribution, even though it contains no available input.

For any finite menu in K, treat each edge separately. Inside that edge split off finitely many complementary intervals. The score does not decrease on splitting, by concavity and g(0)=0. Bound the remaining parts by their lengths divided by e, and let the selected holes exhaust all holes. This gives the upper bound (and unused portions of K only enlarge the bound). For the lower bound, include the two endpoints of the hull, include both endpoints of each hole longer than δ/2, and add a finite δ/4-net in K. Any gap between consecutive selected points longer than δ is exactly a complementary hole. Indeed the middle portion farther than δ/4 from both selected points contains no point of K. The hole covering that middle portion has length >δ/2 and has both endpoints selected, so it is the entire gap. Every small menu gap contributes at least its length times inf_(0<t≤δ) g(t)/t, which tends to 1/e. Their total length is at least |K|, and any fixed finite set of actual holes is included as exact gaps for all sufficiently small δ. This proves the limit lower bound. Points of K can be approximated by points of S in each finite menu by continuity of g.

Finite menus suffice for capacity even allowing general priors. In the [continuous channel](https://github.com/eliottcassidy2000/math/blob/8225c17ace1db4cf29759d24894fd959bbec239f/research/littlewood-gilbreath-continuum-deadline-prior-stability.md), the row densities relative to the base atom plus Lebesgue measure are ≤1 and continuous in the input in L¹. Approximate any prior by moving its input points onto finite nets in S. The row and output terms in mutual information converge: x log x is uniformly continuous on [0,1], and the common dominating measure has finite mass. This also explains why taking the closure in the formula is legitimate.

## Exact minimax and rigidity

Label the entire log interval [0,T], T>0, with at most k deterministic measurable labels, with cells S_i. By the conditional-information chain rule, the worst loss over input priors is sup_i C(S_i): the adversary can realize any one cell's capacity arbitrarily closely by keeping its entire prior there. The compact-cell formula gives exp(C(S_i))−1≥|closure(S_i)|/e≥|S_i|/e. The cell measures sum to T. Thus the minimax loss is at least log(1+T/(ek)), attained by equal contiguous log intervals.

At equality every label is used and every cell has measure T/k. Its closure has that same measure and cannot have any positive-length complementary hole, since g of the hole would strictly increase its score. So the closures are intervals of length T/k, with pairwise disjoint interiors because their total length is T and they cover [0,T]. Their interiors must belong to their own cells; only boundary points can be assigned either way. This proves rigidity without a contiguity assumption.

This statement is for deterministic logging and the supplied continuous suffix model. It does not apply to randomized encoders, and it does not bound the prime-gap law.
