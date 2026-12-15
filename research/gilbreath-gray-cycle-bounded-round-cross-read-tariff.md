# A sharp general lower bound for bounded-round Gray repair

Keep the [matched Gray-cycle first panel](https://github.com/eliottcassidy2000/math/blob/b7fe2a731ab9315fcd12d4ebbb78d9f28cbeb828/research/gilbreath-matched-gray-cycles-exact-parallel-repair.md) and a branch where one cycle fails. Let L=N/2 and let t be its faulty edge along the cycle, with unknown layer complement γ. In a repair batch, a same-layer query is an interval test on t, while a cross-layer query is γ XOR a threshold. The lie has already been spent.

**First batch with an unknown γ.** If the batch has k queries and at least one cross-layer comparison, XOR that comparison into every other cross-layer comparison. The resulting k−1 answers are functions only of t, each an interval test: the XOR of two thresholds is an interval. The untouched first answer depends on γ and is available for either value at every t. Therefore some transcript leaves at least ceil(L/max(1,2(k−1))) possible t, with exactly one γ per surviving t. This improves a naive 2^k information bound for wide batches and gives the existing L/2+1 obstruction in one round.

If no cross-layer comparison is made in a batch, all its answers depend only on t and give at most max(1,2k) signatures. Once some earlier answer determines γ as a threshold function of t on the current candidate set, **every** future named edge comparison reduces to an interval in t: a cross comparison is again the XOR of two thresholds after a known bit is removed. The statement remains true even when the candidate set has gaps, because interval intersections remain contiguous in its order.

Therefore along any deterministic correct strategy there is a worst-case branch using k_i reads in the successive nonempty batches, where
```
L ≤ product_i max(1,2(k_i−1_{i is the first batch with a cross comparison})).
```
Indeed always choose a signature with the largest number of still-live t values, choosing either value for a newly revealed γ report. Each t must remain represented on the chosen branch. At least one batch with a cross read is mandatory to distinguish the two γ values. In particular, after charging exactly one cross read, the same unrestricted integer product lower bound applies as for the [fixed nonwrapping audit panel](https://github.com/eliottcassidy2000/math/blob/40380e5b80e132559a1e12d51bcc9c09bb1d8a7b/research/gilbreath-two-audit-bounded-feedback-batch-tradeoff.md). When r divides log₂ L and 1≤r≤log₂ L, at least 1+r·2^((log₂ L)/r−1) additional comparisons are required.

This is a lower bound for the named aligned Gray-panel model. It does not automatically provide matching multi-round upper constructions: the interval signatures used in the other panel may use unaligned comparisons. The exact one-round construction remains the source's Gray-chord construction.
