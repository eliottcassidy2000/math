# The critical log-log-square gauge has infinite measure

The [critical-gauge bracket](https://github.com/eliottcassidy2000/math/blob/a3396a85c5f9a4e1e1ed1398bb2de8bb10cec601/research/heraclitus-gilbreath-crt-mass-fiber-sharp-score-dimension.md) leaves the equality case open. For the usual full cube-spaced fiber (with the published separation constant, or any C>2), at each sufficiently small fixed mass the endpoint is **infinite**, not zero or finite positive. This holds for the raw score at a fixed background with strictly negative quadratic coefficient, and for every centered analytic moment read of order k>=2.

Write α=4/3, η=2/3 and D=k+1/3 (D=7/3 for raw score). Put d=2/D and
```text
h(r) = r^d exp[(log log(1/r))²/(2 log α)].
```
The argument uses **gauge-weighted**, rather than uniform, conditional probabilities. The exact constant in the one-step gauge ratio beats the only logarithmic loss in an interval that meets several children.

## One-level growth in gauge mass

Use the established full-annulus tree: at residual t, keep every prime leaving t' = u t^α with 1<=u<=2. Put L=log(1/t). The number M(t) of children is (1+o(1))exp(η L)/L: the denominator interval has length (1+o(1))t^(−2/3), and the [short-interval PNT](https://doi.org/10.1007/BF01418933) applies. The known separation estimates give pairwise child-cylinder gaps at least c t^(D+η), uniformly for small t.

Since log(1/t')=α L−log u, expanding the **exact gauge quotient** gives, uniformly on 1<=u<=2,
```text
h(t'^D)/h(t^D)
  = (1+o(1)) D sqrt(α) L exp(−η L) u².
```
Indeed the power term contributes exp(−η L)u², and the log-log-square term contributes sqrt(α) D L (1+o(1)). Thus the sum of child gauges divided by the parent gauge is at least D sqrt(α)(1+o(1)). Choose a constant λ with α^d<λ<D sqrt(α), possible for every D>=7/3. Shrink the initial mass until every node has sum of child gauges at least λ h(t^D). Also the individual child gauges are comparable to each other uniformly, because u is between 1 and 2.

Give each child probability equal to its h(t'^D) divided by the sum of those values over siblings. A node v at depth n then has probability at most λ^(−n) h(t_v^D)/h(t_root^D). Its individual child probabilities, relative to its own, are O(1/M(t_v)).

## Intervals crossing several children

For an interval of length r that meets more than one address, let v be the last common ancestor of all addresses it meets. Write t=t_v. The gap bound gives r>=c t^(D+η) and at most O(r/t^(D+η)) children hit. Therefore
```text
μ(I) <= C μ(v) min(1, L r/t^D).
```
If r<=t^D, then h(r)>=h(t^D)(r/t^D)^d, since the exponential log-log factor only increases as r decreases. As 0<d<1, min(1,Ls)/s^d<=L^d for 0<s<=1. If r>=t^D, monotonicity of h at small scales gives the same bound more easily. Hence
```text
μ(I)/h(r) <= C' λ^(−n) L^d <= C'' (α^d/λ)^n.
```
The final inequality uses the uniform recursion L_next=α L+O(1). An interval meeting just one address has zero measure. Since all finite-level gaps are positive, n tends uniformly to infinity as r tends to zero for intervals meeting multiple addresses. Thus μ(I)/h(r) tends uniformly to zero, which gives infinite h-Hausdorff measure by the mass distribution principle.

The conclusion concerns fixed-mass readout sets before imposing the optimizer's zero-score equation. It does not establish exact optimizer ties or actual consecutive-prime adjacency.
