# The projective carry law is supported on countably many reset arcs

The [near-balance logarithmic phase census](https://github.com/eliottcassidy2000/math/blob/04a1d70ec9b23747a7675750e3f0e27d689d4009/research/euler-omission-near-balance-log-phase-census.md) uses a stationary law on the two-dimensional ratio region. That law admits an exact reduction to a one-dimensional random recursion. This is separate from the [BBA concentration certificate](https://github.com/eliottcassidy2000/math/blob/4a12b45cff592dc55dcc20857ca8f074fdc4d3bc/research/hadamard-erdos-fair-near-balance-log-phase-oscillates.md), which concerns a projection of the law.

Let A occur with probability p∈(0,1), and let B occur with probability q=1−p. In the invariant region write ratios (t,s)=(u/v,w/v). The repeat sends (t,s) to (2t/3,1/6), and the switch is the map
```
B(t,s)=(1/[4(t+s)], t/(t+s)).
```
Write L(t)=(t,1/6), 0≤t≤1. Let ξ denote the law of the ratio immediately after A in stationarity. Define the scalar map f_j(t)=(2/3) times the first coordinate of B^j L(t). The complete stationary rank-two ratio law is
```
μ = Σ_(j≥0) p q^j (B^j L)_* ξ,     ξ = Σ_(j≥0) p q^j (f_j)_* ξ.
```
Indeed the number of switches since the last repeat has geometric weights p q^j and is independent of the ratio right after that repeat. Applying A to the mixture gives the scalar fixed-point equation. Conversely a solution of the scalar equation lifts by the mixture to an invariant probability of the original chain (shift the mixture by B, and use the fixed-point equation for A). Uniqueness follows from shared-letter synchronization with the positive B^5 block; its probability q^5 is positive for every such bias.

In particular μ is carried by a countable union of compact projective line segments B^j L([0,1]). The map B comes from an invertible linear 3×3 matrix, so it carries projective lines to projective lines. Even the topological support has Hausdorff dimension at most one: the entire segments B^j L([0,1]) converge uniformly to the single Perron point of B, by applying the positive-block ratio contraction to the deterministic B orbit. The union plus that one limit point is closed. Truncating the mixture after j=J loses at most q^(J+1) in probability mass, independently of any discretization of ξ. The line-segment support does not imply that the scalar post-switch ratio law has dimension less than one or a density. This is a statement about the reference carry, not either unrestricted Erdős problem.
