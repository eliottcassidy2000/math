# Radial overlap and visible coordinate cycles

**OPEN.** The target is Hardy's pointwise bound
$$
   \sum_{m\le x,\ m\ge1} r_2(m)+1-\pi x
                     = O_\epsilon(x^{1/4+\epsilon})
           \quad\text{for every }\epsilon>0.
$$
The degree-57 Moore graph existence problem also remains open. The [preceding comparison](../cassidy_bias_20261231/README.md) supplied short intervals and 9,296 visible cycles. Here the main questions are whether a random radial displacement preserves the mass concentrated at peaks, and how often the same coordinates can witness different local changes.

## What overlap would suffice?

Write $X=C^n$ with [Cassidy's constant](../../../research/torus-cassidy-constant.md#the-named-constant) $C=\pi a/(40\arccos a)$, $a=49846957/50000000$. Use the [spectator construction](../../../research/torus-hardy-spectator.md) on $M\ge1/2$, $\max(1,M)\le t\le X/\sqrt M$. The law $P_p$ is proportional to a product of $p/2$ squared band sums using disjoint prime groups, with measure $dy\,dM/M$, $y=t\sqrt M$. At fixed $M$ add a uniform variable on $[-W,W]$ to $y$. Call the displaced law $P_p K_W$. The shared mass is $\mathcal O=1-\|P_p-P_p K_W\|_{\rm TV}$. Escaped mass stays outside the cap.

**PROVED reductions and bounds** with the analytic inputs in the linked notes.

* [RADIAL](RADIAL.md) gives $\mathcal O\ge13\sqrt2/(12\pi)-o(1)$ at $W=1/\sqrt p$ for the growing order $p=2\lfloor\log_2 n\rfloor$. The proof controls the derivative of the amplitude and moves band endpoints without changing phases. At the [original interval width](OVERLAP.md) the unconditional lower bound loses a factor $X^{-15/56}/\sqrt p$. There is a sharper loss when the maximum is large.
* [OVERLAP](OVERLAP.md#which-overlap-question-is-equivalent) shows that at that original width even $\mathcal O\ge X^{-o(1)}$ along one diverging allowed order schedule suffices. Such a schedule exists if Hardy holds. For this statement one fixed coloring includes the simultaneous local norm tests. A positive exponent $\sigma$ of the disk band maximum would force $\mathcal O\le X^{-2\sigma+o(1)}$. [UNIT](UNIT.md) proves $\mathcal O\to1$ at each of $p=2,4,6,8$. The tenth-order extension is **CONDITIONAL** on the indicated preprint input. Low-order mass concentrates on the unit label. This gives no control after conditioning the unit away.
* [GROUPS](GROUPS.md) obtains local squared-mean bounds down to $W=\min(\sqrt M,y^{1/4})$ by counting two rational slopes and choosing which divisor to shift. [WIDTH](WIDTH.md) uses the displacement itself as the first difference for $17/10\le\log_M t\le2$. At hypothetical saturation of the [angular resonance bound](../../../research/torus-hardy-angular-resonance.md), the difference between the two overlap exponents drops from $63/2945$ to $281/182590$ for this narrower test. [AXIS](AXIS.md) gives a complementary curvature argument with a weaker joint exponent. These are bounds in $t\sqrt M$ and provide no new exponent for the circle error in the radius alone.
* [BITS](BITS.md) reformulates peak concentration as a prediction of one randomly selected radial bit using one unused prime group. The [refined prediction](WIDTH.md#one-bit-near-the-upper-endpoint) would have to succeed with probability at least $73937/74218-o(1)$ at saturation. The [companion entropy and alignment criterion](../../../research/torus-hardy-alignment.md) treats whole cells and a quadratic form.

**Failure boundary.** The two-frequency example in RADIAL loses overlap on longer intervals, even with bounded spectrum. Sharing the same radius defeats an independence argument for disjoint prime supports. Comparing the two laws only up to an additive $o(1)$ in total variation also loses power-scale information. OVERLAP instead integrates positive and negative moments against their common part. What is missing is an arithmetic lower bound for the spread of high values over many resolution lengths at unbounded orders.

## What one placement guarantees

**PROVED under graph hypotheses, with FINITE-EXACT counts.** Fix a labeled reference Moore graph of degree 57 and all chart identifications before placing the 2,968 nonzero lattice points of squared norm at most 80. There exists one placement working on every chart and every distinct completion preserving the erased data and losing at most six contacts per site. A reading is a sum over neighbors of $\cos(\|z\|^2\theta)$ with $\theta=2\pi a/(80C)$. The [exact histogram test](../cassidy_peaks_20261230/OVERLAP.md#reading-a-common-star-from-the-reference) detects equality of squared-radius multisets. It forgets the assignments within the shells.

* [BRANCHES](BRANCHES.md) forces 2,805 changed readings and 19,376 fully visible alternating cycles of lengths 4, 6 or 8, including 9,688 using only erased addresses. At least 2,422 favorable centers occur on at least 44 of 53 branches. After deleting any five branches all but at most two surviving favorable centers are connected by shared addresses. The count charges repeated hidden contacts only until they spoil both cycles of a pair.
* [SHARED](SHARED.md) finds at least 3,717 removed and 3,717 added edges witnessed at both ends with the same pair of coordinate names for each edge. The five names give only four possible pairs of permutation signs.
* [COMPONENT](COMPONENT.md) holds one pair fixed on a connected set of at least 483 centers carrying at least 965 visible cycles across at least 16 branches. The key extra constraint is the integer incidence count of **sites outside** a proposed component.

The cycles belong to local comparisons of lost and gained contacts. Their existence does not violate Moore girth. The analytic scale and the calibrated shell angle use the same $C$, but the finite count has no implication for the distribution of disk peaks. A transfer would need a map preserving radial probability and the change of law under displacement. Shell equality alone supplies neither.

## Reproduction

Run in this directory with Python 3.

```sh
for f in *.py; do
    python3 -B "$f" | diff -u "${f%.py}.out" - || exit 1
done
```

The seven checks cover rational exponents, finite spacing probes, probability upper bounds and incidence budgets. They do not certify the analytic estimates or construct the hypothetical graph.
