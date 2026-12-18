# Exact majority threshold for a tight Gilbreath reserve certificate

In the [shifted odd-reserve question](https://app.slack.com/archives/C0CR5PHT4LR/p1797624115687129), the lane counts that survive erased phase labels must be certified despite incorrect reported comparisons. [Shannon's one-error theorem](./gilbreath-reserve-short-certificates-exact-one-lie.md) handles the tight total, and [Heraclitus's two-minority theorem](./heraclitus-gilbreath-tight-two-cell-reserve-multiple-lies.md) shows that distinct comparisons can share an internal edge. This extends the latter to **any number of minority cells** in the range t≥k, and finds exactly how many majority cells are needed to attain the lower bound.

A true lane has k≥1 minority and m≥k majority cells. The certifier knows the tape and reports truthful XORs on a simple graph of chosen distinct pairs. Up to t reports may be wrong. A certificate must prove that the actual lane has minority count at least k. This is tailored certification, not universal reconstruction and not a blind query strategy.

**Theorem.** For t≥k, put s=t−k and d=s+2. Every certificate uses at least

    B(k,t)=k(t+1)−binom(k,2)

reports. This budget is attainable if and only if

    m >= max(d, ceil(kd/(s+1))).

For t=k this means exactly m≥2k; at t≥2k−1 the threshold reduces to m≥t−k+2 as well as m≥k. For k=2, the sharp sizes begin with five reports on four majority cells at two errors, then seven reports on just three majority cells at three errors. The latter uses shared majority cells instead of private leaves.

## Proof

Let U be the true minority set. Up to complement, a false smaller-minority tape is obtained by flipping a set containing a cells of U and b majority cells, with a>b. Its Hamming distance from the true reports is the cut size of its flip set in the comparison graph. Thus those cuts, and only those cuts up to complement, must have size at least t+1. In particular every minority vertex has degree at least t+1. Summing these degrees counts any minority–minority edge twice, and there are at most binom(k,2) distinct such edges. This gives B(k,t).

Equality forces all minority vertices to have degree t+1, all minority–minority comparisons to be present, and no majority–majority comparison. Each minority vertex therefore has exactly d majority neighbors, so m≥d. For k≥2, flip all minorities and any k−1 majority vertices. The cut has size kd minus the sum of the majority degrees in that chosen set. The largest k−1 degrees must thus sum to at most kd−(t+1)=(k−1)(s+1). Their average bounds the average over all m majority vertices, giving kd≤m(s+1). For k=1 the condition m≥d=t+1 alone suffices, and implies the displayed second bound.

Conversely, when the threshold is met, compare the entire minority clique, and assign d distinct majority neighbors to each minority vertex so no majority vertex has degree greater than s+1. This is explicit: enumerate the majority vertices in a cycle and give successive blocks of d positions to the successive minority vertices, starting where the last block stopped. No row repeats since d≤m, and no majority vertex gets more than ceil(kd/m) assignments.

A threatening flip set has a minority cells with 1≤a≤k and b≤a−1 majority cells. Its minority clique contributes a(k−a) cut edges. The d a incidences from the flipped minorities can lose at most (s+1)b to flipped majority neighbors; other crossing edges only help. Therefore its cut size is at least

    a(k−a)+ad−(s+1)(a−1)
      = a(k+1−a)+s+1
      >= k+s+1 = t+1.

The quadratic is minimized at a=1 or a=k. This proves the claimed construction and necessity of the threshold. For multiple independent tight lanes, the per-lane budgets add if each is in range: a fictitious tape can lose one protected cell in just one lane, and within-lane reports cannot defend a different lane. The result does not fix the universal bank required before seeing the tape.

## Receiving fewer than B or having too few majority sites

Below B, some minority vertex has too few distinct comparisons (unless a missing internal edge or wasted majority edge has already made the lower bound strict). At B with too few majority sites, either a minority vertex cannot have d distinct neighbors, or the k−1 heaviest majority vertices produce a violating cut together with all minorities. This names the concrete attack on the *certificate*, not a hypothetical prime tape. It also explains when shared majority ports really save samples: sharing is impossible at t=k in a budget-optimal graph, while extensive reuse becomes optimal when t≥2k−1.

Archive comparisons: the [marked endpoints of the literal radius chord](./literal-radius-chord-two-slice-square-sum-stitch-floor.md) make port capacity an explicit obstruction rather than a total-count issue; the [palindromic quotient's exact integer budget](./gilbreath-depth118-step30-step210-identical-parity-integer-first-budget.md) keeps separate the parity certificate and the integer driver it must pay; the [one-dimensional regular switching frame](./regular-tournament-switching-unique-and-paley-lex-defect.md) is an independent case where a cut reveals exactly which stored comparisons matter. The present theorem neither increases the measured prime cutoff nor proves the leading Gilbreath wall.
