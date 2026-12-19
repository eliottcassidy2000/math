# A rigorous high-bias region where the cold forest is dyadic

In [Gauss's unrestricted endpoint model](https://github.com/eliottcassidy2000/math/blob/b6594e40c221c7f91d83275770ac059c85f3c1ce/research/gauss-gilbreath-biased-cold-forest-optimal-order.md), start with n=2^d singleton endpoint bits, independent Bernoulli(p). Every pair is available and work stops at the first unequal pair. Intermediate-bias counterexamples rule out smallest-first in general. For these dyadic sizes it nevertheless is exactly optimal for
[
0<t=\frac{\min(p,1-p)}{\max(p,1-p)}<\frac1{1+(n-1)2^n}.
]
The optimal size schedule is unique: finish all singleton pairings, then all pair–pair merges, then all four–four merges, and so on. This does not specify labels within an equal size.

## Coefficient proof

Normalize by the common factor max(p,1-p)^n. The expected cost of a merge schedule is then the evaluation of the integer polynomial
[
Q(t)=\sum_{\pi\ \text{before a read}}\prod_{C\in\pi}(1+t^{|C|}).
]
Feedback introduces no other continuing branch. The constant coefficient is n−1. In degree 1, each partition contributes just its number of singletons. After k merges the least possible singleton count is max(0,n−2k). It is attained pointwise by pairing singletons, and equality in the total coefficient forces exactly that entire first stage.

Inductively suppose the earlier stages are fixed and we have just reached all components of size s=2^j. None of the later partitions includes a component of size below s, so their contributions below degree s are fixed at zero except the constant. At degree s each such partition counts only components of size exactly s. This cannot decrease by more than two per query. The stage that pairs s-sized components achieves the minimum count pointwise, leaves only 2s-sized components, and, in a tie in the coefficient at degree s, is forced throughout. Every intermediate degree between stages is independent of the later schedule. Induction proves the unique lexicographic minimum of the coefficient vector, up to relabeling.

For two candidate polynomials the first nonzero coefficient of Q_other−Q_dyadic is thus an integer at least 1. Every coefficient has absolute difference at most (n−1)2^n. The tail after factoring the first nonzero power is bounded in absolute value by (n−1)2^n t/(1−t)<1. This converts the lexicographic claim to the explicit interval above.

The dyadic polynomial itself can be written
[
\sum_{j=0}^{d-1}\sum_{k=0}^{n/(2s)-1}
 (1+t^s)^{n/s-2k}(1+t^{2s})^k,\qquad s=2^j.
]
This bound on the bias interval is sufficient, not a claimed crossover threshold. Existing physical dyadic windows need not offer every pair, and this model does not concern actual prime gaps.

The [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md#discrete-geometry-and-dynamics) suggests three distinct transfers: forest rank fixes worst-case reads; dyadic refinement organizes the nested optimal schedules; unlike a first-hit marginal, the biased expected cost keeps all surviving intermediate partitions.
