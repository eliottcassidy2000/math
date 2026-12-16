# Sharp cancellation budget after the first Gilbreath half-guard excursion

The [triangular energy identity](https://github.com/eliottcassidy2000/math/blob/6788c51d704c3d3fcaecd094f6ab42c2aa4d6635/research/gilbreath-half-guard-exact-triangular-energy.md) gives the exact aggregate interaction; the [isolated and equal-double fixtures](https://github.com/eliottcassidy2000/abstract-structures/blob/a4d719d69fbe2d7ff7341ff64d39bef07557277f/abstract-concepts/gilbreath-half-guard-excursion-area-and-reflection-flux.md) give its two extremes. There is a sharp interpolation with a **finite deadline and an arbitrary later height budget**. It does not require complete isolation.

Write the odd wall as \(1+2b_t\) and the doubled half-unit guard as \(1+2e_t\). Its exact recurrence is
\[
e_{t+1}=\max(2b_t-e_t,e_t-2b_t-1).
\]
Let the first nonunit wall be \(2d+1\). Just after consuming it, restart indexing the guard at \(E_0=2d\). At later fold \(j\), let the half-excess of the wall be \(b_j\), with \(0\le b_j\le c_j\), and assume the total later budget is \(\sum b_j\le C\). We impose only upper bounds, not that any prescribed amount be spent. Then, simultaneously for every \(j\),
\[
E_j\ \ge\ L_j:=\max\bigl(0,\ 2d-j-2\min(C,c_1+\cdots+c_j)\bigr).
\]
One trajectory attains **every** equality. In particular the sharp minimum pooled excess through deadline \(J\) is \(2d+\sum_{j=1}^{J}L_j\). The same trajectory minimizes all nonnegatively weighted depth sums at once. A delay before a follow-up can be encoded by zero caps, so it is not interchangeable with the same mass spent immediately.

## Proof and attainment

The second fold branch gives \(E_j\ge E_{j-1}-2b_j-1\). Sum over the elapsed steps and use both bounds on cumulative spend. For the attaining trajectory, choose a wall input
\[
b_j=\min\left(c_j,\ C-\sum_{i<j}b_i,\ \lfloor E_{j-1}/2\rfloor\right).
\]
As long as the new lower envelope is positive, the floor cap cannot bind, and all offered budget is spent as early as permitted. On the first step where it reaches zero, the input \(b=\lfloor E_{j-1}/2\rfloor\) is allowed if needed and resets the guard: both \(E_{j-1}=2b\) and \(E_{j-1}=2b+1\) give zero. Subsequently choose zero. This verifies all equalities, including when some caps vanish or when the total budget is never spent.

For clarity, the attaining \(b_j\)'s can be part of a genuine finite absolute-difference cone. Prefix a unit wall before the first failure and prescribe every subsequent odd wall. Starting at the final singleton, successively reconstruct each parent from its prescribed left entry by cumulative sums of the supplied child. These rows are strictly increasing, their first positions are odd, their tails even, and all folds are exact. Integrating one last time from 2 turns the first difference row with leading 1 into a strictly increasing synthetic tape beginning 2,3 and then odd. This is not a consecutive-prime construction.

## Uncapped follow-ups: quantitative near-isolation

Allow the entire later budget \(C\) at the very first later fold, and observe through reset. With \(r=(d-C)_+\), the exact minimum is
\[
2d + r(2r-1).
\]
The endpoint \(C=0\) gives \(d(2d+1)\); \(C\ge d\) gives \(2d\). In particular a quadratic signal does not need literal isolation: if all later wall half-excess before depth \(2d\) is at most \((1-\delta)d\), the pooled excursion through that deadline is at least \(2d+\lceil\delta d\rceil(2\lceil\delta d\rceil-1)\), for \(0\le\delta\le1\). Conversely, a pooled excess \(A\ge2d\) through that deadline requires at least
\[
\max\left(0,\ d-\left\lfloor\frac{1+\sqrt{1+8(A-2d)}}4\right\rfloor\right)
\]
units of *subsequent true-wall half-excess*. Thus a small aggregate after a high first failure forces a compensating cluster rather than merely permitting one.

## Dictionary and scope

The profile \(j\mapsto L_j\) is an exact integer Ferrers staircase. The mandatory unit countdown removes one per row, while each released cancellation unit removes two per remaining row until the boundary hits zero. This is the geometry of an allowed-release budget, not the [zero-guard matching with lower height demands](https://github.com/eliottcassidy2000/math/blob/2ca47460113302dbb334eba494cf67efc64dc129/research/gilbreath-zero-guard-matching-and-isolated-spike.md): that optimization prescribes lower bounds on the wall and uses the integer zero guard, while here we control the *maximum* allowed follow-up and keep the half-guard's entire prefix profile. It also differs from the [one-bit endpoint certificate](https://github.com/eliottcassidy2000/math/blob/811d03f879a5a86ea6f049eb36a901f9ab7ba4df/research/heraclitus_gilbreath_pooled_loss_two_endpoint_marks_wall_certificate_20261216.md), which knows whether a wall failed but not the excursion's mass. No upper bound on guard excess or on follow-up mass has been proved for the actual primes.
