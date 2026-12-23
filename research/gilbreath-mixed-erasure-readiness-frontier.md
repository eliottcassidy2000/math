# Mixed exact erasure and binary readiness for coarse Gilbreath certificates

This combines the [exact-erasure frontier](https://github.com/eliottcassidy2000/math/commit/8935366f00acd9a0f12076857300215792e8d5ba) with the [no-parity binary-readiness criterion](https://github.com/eliottcassidy2000/math/commit/90277735dce30102347e8a536b784e702093e739). Every block uses its own permitted set of alternatives, including any parity read its exact-erasure certificate requires. This theorem does not assume one can drop those reads.

Let E_d be a block certified to restore its exact affected reference interval at row d in isolated replay. Let R_d be a block certified to have only binary cells at row d in isolated replay, with binary reference exterior neighbors through the target row. Use one common reference tape whose target row is binary. For any two disjoint named blocks separated by g fixed input sites, the following thresholds suffice:

    E_d, E_h : g >= min(d,h)
    R_d, R_h : g >= max(d,h)
    E_d, R_h : g >= d.

In particular the mixed threshold is the actual erasure depth, not either universal min or universal max. At time t the affected interval of input block [a,e) is [a−t,e), clipped to the row. Two active cones can first contribute to the same new cell at time g+1. Until the erasure time, every E cone follows its isolated evolution: any other E has already erased when the first meeting is possible, or this E is already erased; an R cone cannot interfere before this E erases. After erasure there is no remaining E discrepancy. Thus every R cone likewise follows its isolated evolution until readiness, because an E has vanished before it can interfere and another R is ready on both sides by the time they meet. After readiness, closure of {0,1} under absolute differences suffices, using the binary reference boundary for outside neighbors. Induction establishes a binary target row simultaneously for every allowed choice. Check thresholds across all pairs, not only adjacent blocks.

## A compact scan frontier

At candidate start a, keep U_E=max(e+d) over selected E blocks, V_R=max(e) and U_R=max(e+d) over selected R blocks. Empty maxima impose no constraint. In addition keep F(h)=max(e+min(d,h)) over selected E blocks at each prospective depth h. Then:

    admit E_h iff a >= max(F(h), V_R+h)
    admit R_h iff a >= max(U_E, U_R, V_R+h).

These are exactly the three pairwise thresholds, maximized over the previous choices. Updating an E affects only F and U_E. Updating an R affects only U_R and V_R. The old erasure bitmask compression applies to max(0,F(h)−a) with increments in {0,1}, plus a guard against raw overlap. The three scalar registers can likewise be clipped behind the current start (for V_R retain its relative position only through maximum queried depth). This gives an exact weighted scan DP for the sufficient model: equal frontiers have identical future compatibility and can share the best current objective. It does not assert actual census savings without recomputing both input banks against the same coarse representative.

Archive ingredients: the [live-cone erasure skyline](https://github.com/eliottcassidy2000/math/commit/8935366f00acd9a0f12076857300215792e8d5ba) carries a whole min-depth family; the [marked operator repair](https://github.com/eliottcassidy2000/math/commit/60ad3b0bd8c6349425c94723cd2b7ef8e79d8190) retains the exterior rather than estimating it; the [signed-table false-join test](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640) distinguishes equality from merely entering an invariant set. The lemma certifies a finite row, not universal Gilbreath.
