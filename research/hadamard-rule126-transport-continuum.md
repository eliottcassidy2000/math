# The limiting Rule 126 transport frontier is continuous above the minimum cap

Consider the fixed public Rule 126 crossing-versus-panel relocation and let F_k(h) be the least fraction of triples moved at a displacement cap of floor(2^k h), for width 2^k. Let b be the [unconstrained limiting bottleneck](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md), about 0.13954. Then **F_k(h) converges at every h>b**. The limiting frontier is continuous there. It becomes constant at the [stationary-first bottleneck](https://github.com/eliottcassidy2000/math/blob/1615412e6e51593eda3f10e31f3e7b0fcdb3dc02/research/hadamard-rule126-stationary-bottleneck-limit.md), between 0.33447 and 0.33451. The proof does not claim pointwise convergence at h=b under the floor convention.

## Limit theorem

Let μ and ν be the limiting source and target probability measures including all triples, and κ their largest common submeasure (the canceled mass before residual transport). The signed-band argument in the stationary-first proof gives weak convergence of the finite residuals and hence of the finite common mass κ_k to κ. The three measures are non-atomic, and μ and ν have full support on [0,1]. Write A,B for the source and target CDFs. The limit is
```
  F(h) = 1 − max { σ([0,1]) :
      0 ≤ σ ≤ κ and (A−S)(x) ≤ (B−S)(min(x+h,1)) for every x ∈ [0,1] },
```
where S is the CDF of σ. This compares actual reserved mass, not aggregate matched bins. The other (rightward) CDF inequality is unchanged when the same σ is removed from both sides. Sorted residual pairing therefore certifies sufficiency; deadline necessity proves the reverse. Compactness and the absence of atoms give the maximum and show that any weak limit of finite optimal reservations is feasible.

For the converse, fix any feasible σ and retain only (1−ε)σ. On the compact interval x≤1−h, the **uncanceled** deadline has uniformly positive slack: B(x+h)−A(x)>0 because h>b and B is strictly increasing. For example choose b<h'<h, then this gap is at least B(x+h)−B(x+h'), uniformly positive on that interval. Scaling σ down makes all these deadline margins positive by at least ε times this uniform slack. On the remaining interval x+h≥1 the deadline follows from the domination by μ regardless of slack. Approximate (1−ε)σ by submeasures of κ_k: first on any fixed dyadic grid take each bin at the prescribed fraction of its κ_k mass, then send the grid depth slowly to infinity. Their CDFs converge uniformly by continuity, as do the original source and target CDFs. Thus the scaled reservations are feasible eventually, even with the cap rounded down. The exact finite argument for integer histograms still applies to these possibly fractional reservations, because the interval-quota greedy optimum is integral when the inputs are integral. Let ε tend to zero. The same compactness and uniform-slack argument with h' tending to h proves continuity of the limiting optimum inside h>b. Finally, for h below the stationary-first bottleneck but above b, the level F(h) is strictly above the absolute minimum: achieving that minimum requires σ=κ, whose residuals need the stationary-first limiting cap computed by critical-bin quantiles in the linked proof.

## Exact numerical brackets without approximating the layer boundaries

Project both full measures and κ onto the left endpoints of dyadic bins of mesh δ. In the projected finite allocation, use κ(bin) as the cap for stationary reservations, **not** min(μ(bin),ν(bin)). The interval-quota calculation otherwise remains unchanged. Projecting a legitimate continuous plan increases any individual displacement by at most δ. Conversely any reserved amount up to κ(bin) lifts to an actual shared submeasure in that bin; after removing it the ordered pairing of the true residuals projects to the ordered pairing of the bin totals. The lifted displacement exceeds its binned value by at most δ. Therefore the finite quota solver at h+δ gives a lower bound for F(h), and at h−δ an upper bound.

At mesh 2^(-14) the exact brackets are:

| Allowed move as a fraction of panel width | Limiting fraction of triples moved |
|---:|---:|
| 3/16 | 0.238631–0.238637 |
| 1/4 | 0.206793–0.206794 |
| 5/16 | 0.182360–0.182366 |

The [replay](../04-computation/hadamard_rule126_transport_continuum.js) keeps all Perron masses and all quota comparisons in Q(sqrt(17)); floating point only proposes rounded bounds which are then checked exactly. The [finite solver](./hadamard-rule126-transport-frontier.md) and its [integer lower-bound certificate](https://github.com/eliottcassidy2000/math/blob/c817fc41edde86521a0ea4967df21c515753ca62/research/rule126-transport-frontier-dual-certified-quotas.md) use the same interval constraints. This is a theorem for fixed public Rule 126 only.
