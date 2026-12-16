# The prefix deficit is the exact finite-collar height ceiling

Given nonnegative integer companions c₁,…,c_w from wall outward, let F(x) be the folded half-height obtained by applying |x−c_i| in reverse list order. Put S=Σc_i and M=max(0,max_i(c_i−Σ_{j<i}c_j)). Then
```
F(x)=x−S for x≥S,
max_{0≤x≤S} F(x)=M.
```
In particular F(x)≤max(M,x−S) for all x, with a known witness for the interior ceiling. The single cutoff test at level one is a special case of an exact profile over *all* allowed half-height thresholds.

## Direct ceiling and a marked witness

For each shorter prefix use S' and M' for its total and ceiling. Appending an outer companion c gives F_new(x)=F_old(|x−c|). As x ranges from 0 to S'+c, the inside argument ranges over all integers from zero to max(S',c). The old linear tail then makes the new maximum exactly max(M',c−S'). The linear tail itself follows by subtracting every companion without reflection when x≥S. This proves the assertions by induction, including zero companions.

For each index i attaining a nonnegative deficit δ_i=c_i−Σ_{j<i}c_j, take x_i=Σ_{j>i}c_j. All outer folds subtract exactly down to zero, the i-th makes c_i, and the inner folds subtract their total without reflection. Thus F(x_i)=δ_i. These witnesses need not exhaust the maximizers.

## Recover the last unsafe input for every threshold

Fix a nonnegative integer H. If M≤H, the safe set is exactly [0,S+H]. Otherwise let i be the first index with δ_i>H and let P_i=Σ_{j<i}c_j. The previous inverse is still the full interval [0,H+P_i]. The first failure leaves its highest hole at c_i−H−P_i−1. By the [permanent-hole identity](https://github.com/eliottcassidy2000/math/blob/f622fe0148d454f2d70dc8f72bf578144eea4faf/research/gilbreath-collar-permanent-holes-and-quadratic-size-rank-summary.md), the highest unsafe input at or below S+H is therefore
```
x_last = S−2P_i−H−1,       F(x_last)=H+1.
```
For the value assertion, translate back through every outer fold and then reflect at c_i. The input to the earlier prefix is H+P_i+1, on its linear tail. Thus the width of the final safe run below the cutoff is exactly 2(H+P_i)+1, and its very first excluded neighbor fails by one.

Only strict prefix records of δ_i and the corresponding earlier totals P_i are required to answer all the highest-hole queries. Store those record pairs as an increasing list; find the first record exceeding H by binary search. The entire detailed safe set may still have exponentially many components. This gives a compact exact threshold readout of possible incoming half-heights; it does not show which half-height an actual consecutive prime provides.
