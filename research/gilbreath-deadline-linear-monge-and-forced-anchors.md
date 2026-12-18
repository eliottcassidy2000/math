# Linear work per deadline layer, even with an anchored menu

The [sharp log-gap and Monge calculation](gilbreath-deadline-capacity-sharp-log-loss-and-monge.md) reduces finite selection to O(km log m) by monotone divide-and-conquer. The triangular constraint can in fact be handled in O(km) exact arithmetic comparisons, including when some deadlines cannot be dropped. There is also a greedy allocation rule for forced anchors in the continuous model.

## The triangular table really is totally monotone

Use rows b (ending deadline) and columns a (predecessor). For one DP layer let H(b,a)=V(a)+g(x_b−x_a) for allowed a<b with finite previous value, where g is the increasing concave log-gap kernel. For the initial zero mass the added edge weight is the constant 1. Discard columns with previous value −∞. On the remaining columns, pad the invalid suffix a≥b of each row with distinct strictly *decreasing* negative scores, say −1−a; all genuine scores are nonnegative.

For b<b' and a<a', suppose H(b,a)≤H(b,a'). Then a' cannot be a padded entry of row b: a true score beats any pad, and two pads decrease to the right. Thus all four entries are genuine, and concavity gives H(b',a)≤H(b',a') by the Monge inequality. This implication for every row and column pair is the **total** monotonicity condition, not merely monotonicity of the full-row maximizers. Rows with only dummy values represent unattainable endpoints and are set to −∞ afterwards. The [Aggarwal–Klawe–Moran–Shor–Wilber matrix search](https://research.ibm.com/publications/geometric-applications-of-a-matrix-searching-algorithm) therefore finds each layer's maxima using O(m) queries; each query evaluates one edge. Record the predecessor to reconstruct the named menu.

A required anchor forbids jumping across it. Partition the endpoint rows into strips consisting of deadlines after one anchor through the next anchor **inclusive**. In a strip the allowed predecessor columns start at its left anchor and end just before its right anchor, still cut off by a<b. The last strip can have a free endpoint. Apply the same padded calculation independently in each strip. Only boundary columns might be replicated, so the total row and column count per layer remains O(m). Thus O(km) also covers forced anchors, with arbitrary allowed final endpoints. This is an exact real-comparison complexity, not a bound on floating-point precision.

## Continuous marks: the exact allocation rule

Fix positive anchors with consecutive log spans D_i>0 and a total of J positive gaps, at least one per span. If span i receives n_i gaps, strict log-gap concavity makes the unique within-span placement equally spaced. Its contribution is
```
F_i(n_i)=n_i g(D_i/n_i).
```
The sequence F_i is increasing and concave in n_i: the derivative is g(z)−z g'(z)>0, with z=D_i/n_i, and the second derivative is z²g''(z)/n_i<0. Therefore start with one gap in each span and repeatedly buy the available gap of largest marginal gain F_i(n_i+1)−F_i(n_i). This is globally optimal: the marginal gains for any one span decrease, so choosing the largest unused gains automatically respects the per-span prefix constraint. No equal-spacing condition is imposed across unequal anchor spans.

For a single span of width D with k named deadlines (thus k−1 gaps), the exact loss against the continuum limit is
```
log[(1+D/e)/(1+(k−1)g(D/(k−1)))]
  = D³/[24(e+D)(k−1)²] + O_D((k−1)^−4).
```
The e in this display is Euler's number. This makes the fixed-span correction smaller than using the uniform local loss coefficient alone. These optimize a synthetic information channel, not the prime-gap law or a global arithmetic comparison.
