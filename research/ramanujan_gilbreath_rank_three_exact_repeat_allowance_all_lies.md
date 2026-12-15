# Rank-three witness cube: exact repeat allowance under any number of lies

The [fresh-menu obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/8dd6b2476bfba481e7d3cbd5e6167a5067b3dbd8) rules out two lies with no repetitions on the seven nonzero rank-three XOR forms. The [all-fault zero-test](https://github.com/eliottcassidy2000/math/blob/a1a75faa01567b2f8b39a9854be30a9264ef47f3/research/gilbreath-248-three-flag-adaptive-all-fault-budgets.md) gives optimal query count T(e)=g(e+1)+e, where g(d)=d+ceil(d/2)+ceil(d/4). Here is the missing **repeat allowance** frontier. Count each use of a form already used on that transcript as one repeat.

* With one lie: zero repeats cost six reads; one repeat permits the optimal five.
* With every e≥2: fewer than T(e)−7 repeats are impossible at **any** total budget. With exactly T(e)−7 permitted repeats, the optimal T(e) reads are achievable.

Thus two lies need **one** repeat (eight reads); three need **three** (ten reads); four need **seven** (fourteen reads). The lower bounds count quotient forms, not raw masks that may coincide on the witness cube.

## Proof

At most seven calls on any path can be fresh. A tree with fewer than T(e)−7 repeats would have depth strictly less than the known optimum. For e=2, query all seven distinct forms. Every nonzero state gives weight four. Reports of weight 0 or 1 accept, and weight above 2 rejects. At observed weight two, any remaining nonzero state must be 1 at both positive positions and has spent both lies; the reference has also spent both. Re-read either positive position and decide. This uses exactly one repeat in the worst case.

For e≥3, put d=e+1≥4. The optimal fixed distance-d bank can be chosen to contain all seven forms: take floor(d/4) copies of the entire distance-four simplex bank, and append the optimal bank for the residual distance 0,1,2,or 3. The lengths add to g(d). Order the first occurrences of all seven at the front. As in the adaptive zero-test, advance through that bank on a reported zero, re-query the current form on a one, and reject at the (e+1)-st one. It accepts the reference under every e-lie pattern. Every nonzero state must falsify the answers in at least d bank slots to advance through them, which exceeds its lie allowance.

On a branch that reaches all seven distinct forms, the repeat count is at most T(e)−7. On a branch that rejects before reaching them, at most e repeats were used, since the target form has not yet repeated in the ordered base bank and the final nonzero reply does not cause a further query. Since g(d)≥7, that is at most T(e)−7 as well. The one-lie case is the [fresh-form bound](https://github.com/eliottcassidy2000/math/blob/8507816b154404c3f5f406762cee0a5297cc5078/research/weil_gilbreath_witness_cube_adaptive_one_lie_zero_test.md) and the [adaptive parity certificate](https://github.com/eliottcassidy2000/math/blob/49da8544808855eea8c65a51a0c6e0a582955fc0/research/ramanujan_gilbreath_widened_hot_guard_adaptive_fault_certificate.md).

This prices verifying the actual passing row under the three-witness envelope, not reconstructing all guard verdicts or certifying the envelope from prime arithmetic.
