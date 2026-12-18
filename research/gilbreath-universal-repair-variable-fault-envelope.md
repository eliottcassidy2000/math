# Universal cap-three repair with a growing outage budget

The [zero-density universal repair theorem](https://github.com/eliottcassidy2000/math/blob/121cf61667c6278860212eb3bd4e2fe5d5bb898e/research/gilbreath-prime-parity-universal-zero-density-cap-three-repair.md) tolerates a fixed number of erased marks. The same interval model permits an increasing number, with a precise per-window budget and a deterministic universal construction.

Fix the parity tape, and write I_N for the final k_N positions of prefix N, where k_N is its first all-even fold (past the forced initial prefix). Suppose k_N→∞. For any nonnegative integer demands d_N≤k_N such that
```
d_N / k_N → 0,
```
there is one predetermined set S of marked interior sites of natural density zero with |S∩I_N|≥d_N whenever the unprotected constraints apply. In particular take d_N=1+floor(sqrt(k_N)) once k_N≥2, capped at k_N: the repair then tolerates up to floor(sqrt(k_N)) ordinary mark erasures inside each sufficiently late window. The erasure allowances need not come from a single finite global outage budget. The mandatory first 1 and any early exceptional sites may still be protected. On the actual prime parity tape, the prerequisite k_N→∞ is proved in the cited theorem, so this applies to that tape with **synthetic cap-three heights**.

## A single sparse set for all window lengths at once

Index sites starting at one. Put
```
ε_i = sup_(N≥i) d_N/k_N,
p_i = min(1, 2 ε_i + i^(-1/2)).
```
This decreasing envelope tends to zero. Mark i if floor(Σ_(j≤i) p_j) increases there. In any interval I ending at N this places at least Σ_(i∈I)p_i−1 marks, from telescoping the floor differences. For all i≤N, ε_i≥d_N/k_N. If 2d_N/k_N≤1, then p_i≥2d_N/k_N and |S∩I_N|≥2d_N−1≥d_N for positive demand. If 2d_N/k_N>1, then p_i=1 throughout I_N and every site is marked. This proves the claim even for highly discontinuous k_N or demands. The total number marked through N is floor(Σ_(i≤N)p_i)=o(N) by Cesàro averaging. The construction is predetermined, though not necessarily online because of its tail supremum.

In the worst decoration every optional site is extreme. Surviving marks hit each final-window obstruction exactly as in the full-wall test, so converting S to parity-compatible interiors guarantees safety after any reversion pattern obeying each window's allowance. Adding protected initial points preserves the density. No statement is made about altering actual prime heights or about capping their maximum.

## A necessary obstruction to density zero

For any proposed universal S with |S∩I_N|≥d_N, its prefix count through N is at least d_N, so necessarily d_N=o(N). In particular if k_N/N stays bounded below along a subsequence, demands that cost a positive fraction of those windows rule out density zero. The sufficient condition d_N=o(k_N) need not be necessary for windows very short compared with their endpoints, and no claim is made that it is.
