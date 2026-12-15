# Exact polynomial optimization of nested-primary Witt precision profiles

The [nested-primary radius law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4d07d58c477ef7a327ab063f57287af71e6377f2/sources/witt-clock-nested-primary-radius-exact-graph-realizability.md) restricts which tables can come from clocks whose coefficient orders are powers of one prime. It also makes the corresponding **integer** selection problem tractable, even when the conflict graph is nonbipartite. The [general double-cover cut](https://github.com/eliottcassidy2000/math/blob/ed955b878bc9eee8f26818f2456fdb64b659787c/research/witt-precision-double-cover-cut-half-integral-persistency_20261215.md) only certifies a relaxation for arbitrary tables.

For chart \(i\), keep digits \(k_i\le c_i\), with nondecreasing additive utility \(U_i(k_i)\). The exact feasibility conditions are \(\min(k_i,k_j)\le w_{ij}\); include singleton limits in the caps \(c_i\). Let \(e_i\) be the exponent of its primary order. Assume that for each digit \(t\), in the graph with edges \(w_{ij}\ge t\), any path from \(i\) to \(j\) whose vertices all have exponents at least \(\min(e_i,e_j)\) forces the edge \(ij\). This is precisely the cited nested-primary hypothesis; ordinary unrelated radius tables need not obey it.

## One maximal anchor per digit suffices

At retained digit \(t\), define the saturated anchor set
\[
 S_t(j)=\{i:c_i\ge t,\ e_i\le e_j,\ i=j\ \text{or}\ w_{ij}\ge t\},
 \qquad c_j\ge t .
\]
Any two members agree: their length-two path through the anchor has adequate order, so invokes the path law. Every feasible active set is contained in some \(S_t(j)\), by choosing its maximum-order member \(j\) as anchor. Empty sets are represented by an empty state that cannot revive at higher digits.

In a feasible profile with active sets \(A_t=\{i:k_i\ge t\}\), choose a maximum-order \(j_t\in A_t\). Then \(e_{j_{t+1}}\le e_{j_t}\) and \(j_{t+1}\) is present in \(S_t(j_t)\). More generally, these two conditions guarantee
\[
 S_{t+1}(j_{t+1})\subseteq S_t(j_t).
\]
Indeed any \(i\) in the left set has \(e_i\le e_{j_{t+1}}\le e_{j_t}\), and its path \(i,j_{t+1},j_t\) is legal at digit \(t\) with all exponents at least \(e_i\). This forces agreement of \(i,j_t\). Consequently **saturating every active set preserves nesting and feasibility**. It never reduces monotone utility. Hence some optimum is described entirely by a sequence of single maximal-order anchors, with precisely this transition rule.

## Compress the depth intervals and take a longest path

Partition the digits into maximal intervals on which all eligibility flags \(c_i\ge t\) and all equality flags \(w_{ij}\ge t\) stay constant. The endpoints come from the finite caps and pair radii, so the number of intervals is \(O(n^2)\); infinitely large radii need no event. For a single interval \([a,b]\) and a saturated set \(S(j)\), give its state weight
\[
 \sum_{i\in S(j)}\bigl(U_i(b)-U_i(a-1)\bigr).
\]
There is an optimum using a constant anchor on each interval. For a saturated solution which changes anchor within an interval, keep the first set throughout the interval. It dominates the old later sets there and still contains the next interval's initial anchor; the next transition remains allowed. This change does not affect earlier levels. Repeat per interval.

Build a directed acyclic graph of the available \(j\) plus the empty state at each interval. Connect one state to the next exactly when the latter anchor belongs to the former saturated set, with no revival from empty. The same path-law argument gives all necessary nested containments. A maximum-weight path is therefore an exact optimum. After forming the sets, one may use \(O(n^2)\) transition checks per interval. Only utility evaluations at compressed breakpoints are needed, so very large binary-encoded caps do not inflate the number of states. This selects a profile; the [unequal-digit descent](https://github.com/eliottcassidy2000/math/blob/803502f32ea152c074e3b19245ef8b936f22d0ef/research/witt-clock-unequal-digit-budgets-exact-gluing.md) then produces a frame in the corresponding exact cyclic-clock model.

No analogous one-anchor claim is made for several coefficient primes: a chart of maximum order on one primary factor need not dominate the others. This finite optimization does not supply any hypotheses to the original Witt-frame completion.
