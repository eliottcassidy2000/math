# One prescribed shape coefficient makes the Hall gauge degree exactly n

The [degree-n upper bound for a prescribed-shape Hall proxy](https://github.com/eliottcassidy2000/math/blob/5c2a013136916e141f454765326db623a24ae224/research/ramanujan_hall_gauge_algebraic_degree_multivalent_proxy_20261214.md) is sharp for every n≥2. The physical matrix can have all nonzero coefficients **one**. Use an n-cycle (two parallel oppositely indexed rows at n=2), and let all prescribed shape entries be 1 except one **incoming** entry equal to 2. Then the best worst-column error is
```
ε_n = 1 − 2^(−1/n) ,
```
of degree exactly n over Q. This includes even bipartite cycles. In the ordinary unweighted shape model, the [cycle bound is n−1](https://github.com/eliottcassidy2000/math/blob/376b0037bff0d16779c8b50b4f0d46d682b388af/research/erdos600_hall_cycle_gauge_error_sharp_algebraic_degree_20261214.md); it is the prescribed shape, not branching, that breaks its cancellation.

## A product equation beyond the unweighted cycle

At vertex i let a′_i and b′_i be the outgoing and incoming physical proxy coefficients. Let α_i and β_i be their prescribed shape factors at that vertex. If the proxy uses positive row scales s_i and parent scales μ_i, then
```
a′_i = s_i α_i/μ_i,   b′_i = s_(i−1) β_i/μ_i .
```
Consequently Π(a′_i/b′_i)=W, with W=Π(α_i/β_i). Conversely positive coefficients with that one product identity admit row and parent scales: start with μ₁=1 and propagate μ_(i+1)=μ_i (a′_i/α_i)(β_(i+1)/b′_(i+1)); its final factor around the loop is one.

More generally suppose the two physical input coefficients at i are both c_i>0. For ε<min_i c_i the condition |a′_i−c_i|+|b′_i−c_i|≤ε gives
```
1−ε/c_i ≤ a′_i/b′_i ≤ (1−ε/c_i)^(-1).
```
For the lower bound write u=|a′_i−c_i|/c_i and v=|b′_i−c_i|/c_i; then the ratio is ≥(1−u)/(1+v)≥1−u−v. The upper bound follows by swapping the slots. The extremes are attained by putting the whole budget on the outgoing drop or the incoming drop, respectively. All intermediate ratios are attained by continuity in the convex positive budget set. It follows that the sharp error is the unique ε solving
```
Π_i (1−ε/c_i) = min(W,W^(-1))
```
if W≠1, and is zero otherwise. The solution is below min c_i since the product strictly decreases from one to zero. When W<1 the optimal proxy is unique: every ratio must equal its lower endpoint, and for positive ε equality forces b′_i=c_i and a′_i=c_i−ε. For W>1 swap the slots.

## The sharp example and its scale

For c_i=1 and W=1/2, the equation is (1−ε)^n=1/2. Its unique proxy has incoming coefficients exactly one and outgoing coefficients q=2^(−1/n). One realization is μ_1=1 and μ_(i+1)=q(β_(i+1)/α_i)μ_i. Since 1/(1−ε)=2^(1/n) and X^n−2 is Eisenstein at 2, ε has degree n. In particular the loss tends to zero as (log 2)/n despite maximal degree. Deleting any row turns the cycle into a path, on which the original physical input satisfies every remaining shape with zero error by propagation. This is gauge-approximation error, not fixed-matrix leakage and not a claim about Erdős #600.

## Three structural comparisons

- [Finite Hall–Collatz holonomy shadows](https://github.com/eliottcassidy2000/math/blob/29c0c21d27e7eb52d830e5d004c19228aebbfa91/research/ramanujan_hall_collatz_finite_holonomy_shadows_20261214.md): forest transport leaves only the closed-loop multiplier, here a prescribed W=1/2.
- [The local gauge and physical error atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/17cad57a9774d4a60253b65b37d979c51ab65a0a/abstract-concepts/local-gauge-quotient-tree-and-physical-error.md) motivates keeping the shape holonomy and the physical norm as separate marks.
- [Simplicial carry fibers](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md): a local budget admits a simple interval of states, but the global gluing condition is not a local read.
