# The one-error adaptive pair budget is exact at every size

In the clean-anchor dark-circle problem let r≥4 be the number of unresolved side bits (omit the anchor and the possible antipode). Each extra named pair reads the xor of its two bits, at most one answer may be wrong, and no pair can be reread. The [finite replay through nine labels](https://github.com/eliottcassidy2000/math/blob/5de49477014672ee72d40e2ded07b64dc658a27e/research/cauchy-dark-circle-adaptive-one-error-exact-small-budgets.md) met the counting bound. In fact the optimum for every r≥4 is

    r−1+K,  where K is the least integer with r+K ≤ 2^K.

This is a direct graph construction, not a finite search. It applies equally to the [band-edge energy circle](https://github.com/eliottcassidy2000/math/blob/07a1fe2d3855f98964bc68638abd768f9602c4a5/research/tournament-clock-second-jet-recovers-marked-energy-circle.md) and the [strict-gap logarithmic circle](https://github.com/eliottcassidy2000/math/blob/4780f91c8fb2fb7c7e68e4dd50ef7bd333e532ad/research/cauchy-tournament-clock-hyperbolic-log-energy-circle.md), as both turn each such pair into a bit.

**Lower bound.** Up to reflection there are 2^(r−1) sign patterns, all physically possible if the anchor distances are distinct and strictly between zero and a half turn. A depth-d adaptive binary strategy must give each pattern d+1 distinct transcripts (no error, or one at each position), and these sets cannot intersect. A variable-depth strategy can be padded for this counting argument. Thus 2^(r−1)(d+1)≤2^d, exactly the displayed threshold.

**Construction.** Stage 1 is a cycle on L₁=min(r,2^(K−1)) labels. It has at least four labels. At every later stage j use a new path of L_j edges between two different already certified labels, with L_j−1 fresh labels in its interior; take as many fresh labels as remain up to 2^(K−j)−1. These paths are often called ears. If every stage passes, all r labels fit by stage K−1 because the total capacity is

    2^(K−1)+Σ_(j=2)^(K−1)(2^(K−j)−1) = 2^K−K.

For the cycle check the xor of its answers. For a path check its xor against the known xor of its ends. If a check passes, none of its edges suffered the allowed single error. If it fails, the error is spent and belongs to that stage.

- In the first cycle, the [cycle syndrome bisection](https://github.com/eliottcassidy2000/math/blob/5c5eb4367570c1458cdd7d672e6fab995a670561/research/cauchy-dark-circle-adaptive-single-fault-cycle-syndrome.md) identifies the bad edge in at most ceil(log₂ L₁) fresh questions.
- In a failed later path, choose any third already certified label (different from both ends). Reading its pair with an internal path vertex gives the true parity from the start of the path to that vertex, using the certified signs. Compare against the reported prefix parity: disagreement says the bad edge is in the prefix. Ordinary binary search uses at most ceil(log₂ L_j) such queries. Each midpoint is fresh, none is an edge of the queried path, and no previous stage saw an internal label of the current path.

Then recover all remaining untouched labels with one pair per label to a known reference, since the sole error has already been corrected. If stage j fails after V labels have appeared, the number read before searching is V−1+j: the cycle adds one surplus edge, as does each path. Finish in at most r−1+j+ceil(log₂ L_j)≤r−1+K. If all stages pass the budget is at most r−1+(K−1). All read pairs are distinct on any execution.

For example, r=5 is handled by a four-cycle followed by a two-edge path, giving seven extra comparisons. At r=10, a first cycle of eight and then a path of three edges attain thirteen. The argument requires a clean anchor and only one possible bad extra answer; it does not address unanchored noisy geometry or the noiseless unrestricted fixed-bank problem.
