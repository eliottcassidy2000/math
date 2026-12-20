# The A₄ identity-bit optimum has only a bounded endgame

[Erdős's identity-bit frontier](https://github.com/eliottcassidy2000/math/blob/db7789e138d15482d55b9102a8e3645232a59ad9/research/erdos-gilbreath-a4-adaptive-identity-read-budget.md) gives the limiting cost versus information. At a fixed price λ>0 per query, the exact finite-horizon optimizer has a time-independent cutoff until a bounded number of faces remain. In the sector that starts by querying, its Lagrange-value advantage over the infinite-horizon limit is exactly of order
```
F^(-3/2) (sqrt(11)/6)^F .
```
This is the product-reference information experiment from the source, with payoff equal to its tilted completion probability. It does not optimize encoders changing the bit itself.

## The finite and limiting cutoffs

Use deficit state z=11^s with s equal to identities minus nonidentities so far. Under the ordinary law the next s increases with probability 1/12 and decreases with probability 11/12. With t faces left, let V_t(z) be maximum tilted-completion payoff minus λ times ordinary mean queries. Dynamic programming gives
```
V_0(z)=z,
V_t(z)=max(0, (V_(t−1)(11z)+11 V_(t−1)(z/11))/12−λ).
```
The V_t are nondecreasing in z and decrease in t. The cited limiting frontier, rescaled by z, gives
```
V∞(z)=max_(a=0,1,…) [z(1−11^(−a))−6λa/5].
```
Indeed the expected budget of an optimizing strategy is bounded by z/λ, and the limiting frontier has straight segments between these points. In particular V∞>0 exactly for z>c=33λ/25. If z<c, consider the largest lattice state strictly below c; it lies in [c/11,c). At that state the limit of the continuation term is 5z/6−11λ/10<0, using that an optimal threshold at 11z has a=1 (allowing ties) and V∞(z/11)=0. Thus for sufficiently large t this state and every smaller one stop.

The strict equality z=c, when it occurs on the lattice, is on the *continuing* side for all finite t. Its limiting continuation is zero, but V_t(11c)>V∞(11c) for every finite t: truncate an optimal limiting threshold policy at t, and pay the actual terminal score instead of its strictly smaller continuation value on the positive-probability surviving event. More generally V_t(x)>V∞(x) for finite t whenever V∞(x)>0 by the same argument. It follows that there is a fixed T(λ) such that for t>T the exact rule is “continue iff z≥33λ/25.” The last T decisions can still depend on time. At a critical price, this chooses the higher-mean-cost of the two tied limiting thresholds.

## The sharp approach to the limit

Write h for the last integer s with 11^s<c. When the initial s=0 is above h, both the finite and limiting strategies use the same barrier until time n=F−T. Consequently their initial values differ by
```
E_0[ 1_(min_{j≤n} S_j>h) · (V_T(11^S_n)−V∞(11^S_n)) ].
```
The bracket is nonnegative and is O_λ(1+max(S_n,0)): bound V_T by its undiscounted terminal reward 11^S_n and in V∞ choose a so that 11^(S_n−a) is bounded. At any fixed sufficiently high endpoint it is strictly positive by the truncation argument.

Here is the required killed-walk estimate. For fixed h<0 the reflection count of surviving paths ending at u>h is the difference of two binomial coefficients at indices (n+u)/2 and (n+u−2h)/2 when the parity matches. Each path has ordinary probability (sqrt(11)/12)^n·11^(−u/2). Telescoping adjacent binomial differences bounds their count by O_h((1+|u|)2^n n^(−3/2)); this follows from the adjacent-binomial ratio and the central binomial bound (use symmetry for indices below the center). For each fixed matching-parity u>h the difference is also asymptotic to a positive constant times 2^n n^(−3/2), by the same adjacent-ratio formula. Sum the upper bound against the bracket using the geometric endpoint weight. For the lower bound choose either of two consecutive fixed high endpoints so that the parity matches and the bracket is positive. This gives the stated sharp order. If the initial state is in the strictly stopping sector, the finite optimum instead equals the limit exactly once the horizon is long enough.

The endgame estimate concerns the finite identity-bit information model, not prime labels or arbitrary adaptive encodings.
