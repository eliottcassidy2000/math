# A deterministic sharp excess budget for the odd Gilbreath wall

The [anchored growing-wheel model](littlewood-gilbreath-growing-wheel-anchored-model.md) proves eventual wall value 1 once its bulk inputs have cooled and keep supplying ones. The following calculation handles arbitrary late hot inputs, with no randomness assumption. It builds separately on the [marked cooling ledger](ramanujan_gilbreath_post_merge_cooling_ledger_20261213.md).

Let A_i be the odd wall height just before reading the nonnegative integer bulk half-height b_i. The actual rule is A_(i+1)=|A_i−2b_i|. Normalize R_i=(A_i−1)/2, so
```
R_(i+1)=max(R_i−b_i, b_i−R_i−1).
```
In particular b_i=0 holds the state, b_i=1 spends one unit down to zero, and b_i>1 may add debt. On the clock that counts nonzero drivers, for every horizon n,
```
#{i<n : b_i>0, A_(i+1)>1} ≤ (R_0−1)_+ + Σ_(i<n) (b_i−1)_+.
```

Proof: keep potential P_i=(R_i−1)_+. For b_i=0, both sides of the single-step budget are zero. For b_i=1, the indicator of R_(i+1)>0 equals P_i−P_(i+1). For b_i≥2, indicator plus P_(i+1) equals R_(i+1), which is at most P_i+b_i−1 by the displayed update. Add the one-step inequalities and discard final nonnegative potential. The coefficient 1 on excess is sharp even after many shocks: from zero insert a driver b=h+1, then at least h unit drivers before the next shock. It produces exactly h positive post-update reads on the active clock and fully drains. The initial term is separately sharp by servicing a positive initial height with unit drivers.

Two versions preserve exact marked information:
1. To convert to ordinary time, attach to each active post-update read its holding-block length (one plus following zero drivers). The total failed raw reads is the sum of those lengths over the bad active reads, plus any initial zero-driver block on which A_0>1. Hence the sum of the largest lengths up to the budget is always a deterministic upper bound. An arbitrary number of zero drivers makes an unweighted raw-time bound impossible.
2. For a pointwise certificate, the same recurrence gives
```
R_n ≤ max(0, R_0−Σ_(i<n)b_i, max_(j<n)(b_j−1−Σ_(j<i<n)b_i)).
```
This is obtained by iterating the upper envelope max(R_i−b_i,b_i−1,0). It singles out the latest unpaid high driver. It is a sufficient pointwise test, not equality in general; cancellations can improve the wall. If this envelope is indecisive and only a starting interval [l,u] is known, propagate its exact image: lower endpoint max(0,l−b,b−u−1) and upper endpoint max(u−b,b−l−1). Every intermediate integer occurs because successive images differ by at most one.

Thus small total excess compared with the number of active drivers gives a density bound on failed wall reads *even with dependencies and infinitely many hot inputs*. It cannot give eventual equality to 1 with infinitely many hot inputs: after a wall at 1, any b≥2 immediately makes it fail. For the actual prime-2 wall, the b_i are the named first half-heights of the even bulk difference array; none of these identities gives the needed arithmetic bound on those b_i.
