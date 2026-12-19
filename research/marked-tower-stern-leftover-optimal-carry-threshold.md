# The hidden Stern carry has a single optimal fractional threshold

Extend the [endpoint carry estimates](https://github.com/eliottcassidy2000/math/blob/8133592d9863df8307e75ea3940e9e0e524d4b7e/research/heraclitus-marked-tower-stern-leftover-hidden-carry-endpoints.md) to the whole fractional axis. Let X=Σ_(j≥1) D_j 2^(−j) for independent uniform digits 0,1,2. Tilt by e^(−uX), u≥0, and put I=floor X, F=X−I. The optimal decision for I from F alone is a **single threshold**: predict I=1 below F_*(u) and I=0 above it. The threshold is the unique address where the descending Stern–Brocot odds cross e^u. In particular if e^u=k is an integer, the threshold is exactly F_*(u)=2^(−k). Before tilting (u=0) the very first fractional bit is already optimal, even if all future bits are available; the error probability is exactly 1/3.

## From endpoint recurrence to every cylinder

Let ν_i be the unweighted conditional law of F given I=i; both carries have prior 1/2 before tilt. For any binary suffix cylinder C write v(C)=(ν₀(C),ν₁(C))ᵀ. Splitting on the first digit of X, as in the endpoint argument, gives

    v(0C)= (1/3) [[1,0],[1,1]] v(C),
    v(1C)= (1/3) [[1,1],[0,1]] v(C).

For the ratio ν₁/ν₀ the two actions are L(r)=1+r and R(r)=r/(1+r). A binary prefix w localizes the ratio, even after any refinement, to the interval M_w([0,∞]), where M_w composes these maps in prefix order. Each map increases and the interval for bit zero lies to the right of that for bit one. The two child intervals cover the parent and meet only at their common mediant. Thus the ratio intervals descend in the opposite order to the fractional bins.

The common tilt e^(−uF) cancels in the posterior odds at a given fraction, while the carry contributes the constant e^(−u). More formally, a bin whose ratio interval lies wholly above e^u satisfies ν₁≥e^u ν₀ there as measures: first check on every dyadic refinement, then extend by uniqueness of finite measures on cylinders. It remains true after multiplying both measures by e^(−uF). The converse inequality holds for a bin wholly below. At most one bin at each resolution contains e^u in the interior of its ratio interval. The unresolved fractional bins shrink to a single point, which has zero mass. If e^u hits a mediant exactly, the unresolved bin splits into two decided bins at that depth. These facts give a deterministic threshold and prove its optimality without requiring continuous densities.

The prefix 0^k1 has fraction in [2^(−k−1),2^(−k)] and ratio in [k,k+1]. Thus the integer thresholds are the boundaries stated above. For u=0 the two half-intervals already settle the odds. From the matrices the conditional mass of the mistaken half under each carry is 1/3, proving the exact global error. This does not contradict the much smaller endpoint-bin errors: those concern selected, shrinking subsets.

## Seeing only finitely many fractional bits

At depth n only the bin containing F_*(u) in its interior can benefit from further reads. Its mixed probability is at most C_u (φ/3)^n, where φ=(1+sqrt 5)/2. To see this, before the tilt each cylinder vector is 3^(−n) times a product of the two displayed unit shears applied to (1,1); the larger and smaller coordinates are componentwise bounded by consecutive Fibonacci numbers by induction on n. The tilt changes probabilities by a bounded factor at fixed u, uniformly also for u∈[1,2]. Therefore the depth-n Bayes error exceeds the full-information Bayes error by at most C_u (φ/3)^n, and if the threshold is dyadic it agrees exactly once that boundary is read. This is a global excess-risk bound, not a claim of exponential confidence inside the extreme endpoint bins.
