# A shrinking far-edge rectangle would settle the Hardy–Littlewood deficit

The [fixed far-edge rectangle](https://github.com/eliottcassidy2000/math/blob/c0fc9c6ff9149509f0a5ac31c4937532b02f411b/research/hardy-littlewood-parallel-quadruples-far-edge-cross-rectangle.md) can discard any fixed fraction of the separations below X. The same idea works when the *retained fraction tends to zero*. A quantitative estimate confined to separations
```
X(1−O(1/log log X)) < h ≤ X
```
is sufficient for the twin main term. The proof needs an exactly timed recurrence and a uniform lower bound not available from one individual shrinking window.

## The sufficient arithmetic target

Write t=log X, A(X) for twin starts through X, and V(X)=2C₂∫₂ˣ du/log²u. For sufficiently large t define
```
H(t)=1/log t,   S(t)=t−H(t),
k(t)=ceil(log t · log log t),   R(t)=S iterated k(t) times at t.
```
Then t−R(t)=log log t+O(1/log t), and both exp(R(t)−t) and 1−exp(S(t)−t) are asymptotic to 1/log t. Suppose that for some fixed c>0, uniformly at all sufficiently large X, the number of parallel prime quadruples counted as pairs of twin starts p,q with
```
p ≤ exp(R(t)),    exp(S(t)) < q ≤ X
```
equals
```
V(exp(R(t))) · [ V(X)−V(exp(S(t))) ] · (1+O(t^(−c))).
```
This one aggregate has expected size of order X²/[log⁴X (log log X)²]. Every separation in it lies in the displayed shrinking far band. **This estimate implies the Hardy–Littlewood twin main term and triangle-deficit bound.** The converse is not claimed from a qualitative twin asymptotic: the late window is shrinking and the hypothesis has a quantitative relative error.

## Recurrence and why a stays away from zero

Set a(t)=A(exp t)/V(exp t), and b(t)=V(exp S(t))/V(exp t). The standard upper sieve, also used in the fixed-cut proof, gives a(t)≤C. The rectangle identity gives
```
a(t)=b(t)a(S(t))+(1−b(t))(1+η(t))/a(R(t)),
η(t)=O(t^(−c)),          1−b(t) ≍ H(t).
```
Large t positivity for the denominator follows directly from the positive rectangle. But because 1−b(t) tends to zero, using this identity only once would not give a uniform lower bound.

Suppose a(T)=z is small. For u∈[T−1,T], monotonicity of A and bounded log-derivative of V(exp u) give a(u)≤C₁ z. For all s∈[T+log log T−0.9,T+log log T−0.1], our delay formula puts R(s) inside [T−1,T] for large T. Iterate the recurrence downwards from the right end of that s interval, following S, until it exits the interval. The sum of the H(s) steps taken is bounded below by a positive constant. Products of the b(s) along the way telescope into ratios of V and are bounded below on that fixed-length interval. Each injected term is ≥c₁H(s)/z. Their sum is ≥c₂/z, contradicting the upper bound unless z≫1. Thus a(t) lies in a fixed compact subinterval of (0,∞).

## Locked moving delays still contract

Take u(t)=log a(t). By integrating the partial derivatives of the log-sum-exp between zero input and the two bounded inputs u(S(t)) and −u(R(t)),
```
u(t)=w(t)u(S(t))−(1−w(t))u(R(t))+e(t),
c₃ H(t) ≤ 1−w(t) ≤ C₃ H(t),   |e(t)|≪H(t)t^(−c).
```
Unroll only the positive S-branch exactly k(t) times. The resulting positive path lands at the same R(t) as the first negative term, even though the other negative branches have varying lengths. Before merging these two terms, the total absolute coefficient is at most one. After merging, it falls by twice the minimum of 1−w(t) and the product of the k(t) positive weights. The first is ≳1/log t; the product is ≥exp(−C₄∑H)≥(log t)^(−C₅). All resulting addresses are in [t−C₆ log log t,t), and the injected errors sum to O(t^(−c)log log t). In particular some fixed C₇ gives
```
|u(t)| ≤ (1−c₇(log t)^(−C₇)) · sup_[t−C₆ log log t,t) |u| + O(t^(−c)log log t).
```
One may use the **finite maximum on the resulting addresses** rather than the displayed interval supremum. Repeatedly follow a maximizing resulting address for Θ(t/log log t) generations, choosing the implicit constant small enough that all addresses remain ≥t/2. Each iteration contracts at least c₈(log t)^(−C₇). The contribution of bounded initial error thus tends to zero exponentially in t/[(log t)^(C₇) log log t], and the accumulated errors are O(t^(−c)(log t)^(C₇)log log t). This proves u(t)→0 and the desired asymptotic.

The ordinary fixed-band statement follows from a qualitative asymptotic on one fixed cross rectangle. Here the tradeoff is explicit: the band shrinks to the far endpoint but the arithmetic input must be quantitatively uniform. No such estimate for parallel prime quadruples is proved here.
