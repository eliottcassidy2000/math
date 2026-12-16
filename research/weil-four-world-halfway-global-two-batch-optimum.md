# Global two-batch optimum at the four-world halfway profile

For t=2n lies in the [equal-distance four-world family](https://github.com/eliottcassidy2000/abstract-structures/commit/13374897c81270dbfdda60a9dcf790ea5ad114f9) at s=n, the exact global two-batch budget at every n≥1 is
```
6n + 2 + ceil((n+1)/7).
```
The [balanced all-pair opening](https://github.com/eliottcassidy2000/math/commit/e0dc48de1850b32f596024ab3d72e745f4a0e54d) already gives the upper bound. The new lower bound works for **every** first batch, including ones that read common flags or leave some pairs unread. It gives 39 at twelve lies and 46 at fourteen. The claim is for fixed second batches after feedback, not unrestricted adaptive depth.

## Notation and three lower bounds

Call the rivals 1,2,3. In the opening read c common flags, k_i private to i, and n−p_i flags from the pair omitting i. Thus 0≤c,p_i≤n, 0≤k_i≤n+1, and the opening size is S=3n+c+Σk_i−Σp_i. Constants can be omitted. Put r_* = ceil((n+1)/7). For an opening report let w be its ones and h_i its ones *outside* rival i's support. The baseline survives if w≤2n. Rival i survives precisely when
```
 w−2h_i ≥ c+k_i−p_j−p_k .
```
If it survives with the baseline, the final batch needs at least
```
D_i = 2n+1−c + p_j+p_k−k_i−2h_i
```
distinguishing coordinates for that pair. This is the sum of their residual lie budgets plus one.

The following lower bounds count the opening as well.
1. If just i must be covered with h_i=0, the cost is at least 5n+1−p_i+k_j+k_k.
2. If i,j both must be covered with h_i=h_j=0, their remaining common stock is at most n−c+p_k. Subtract that from D_i+D_j and add the opening: the cost is at least 6n+2+k_k.
3. If all three survive, the total credit for sharing in the tail is at most 2(n−c)+Σp_i. Subtract it from ΣD_i and add S: the cost is at least 7n+3−2Σh_i.
The lower bounds hold even if some available flags are not needed by an actual optimal tail.

## Producing an adverse first report

If max(k_i)≥r_* and none exceeds n, leave a maximum-private rival out and keep the other two, i and j. Put all report ones in their shared opening, with count w=max(0,c+k_i−p_j−p_k,c+k_j−p_i−p_k). It is at most 2n and no greater than their common stock c+n−p_k, since k_i,k_j≤n. Both h values are zero. Lower bound 2 gives the result. If exactly one k_i equals n+1, leave that rival out and use the same argument.

If two or three private openings have size n+1, take i to be the nonmaximal one when there are exactly two, or one with least p_i when there are three. If p_i≤n+1−r_*, choose enough ones within i's opening to keep it (all h_i=0). The required w≤2n except when c=n and all three private counts are n+1 and all p's are zero; in that exceptional case the opening alone suffices. Since the other two private counts are n+1, lower bound 1 now gives 7n+3−p_i≥6n+2+r_*. If instead p_i>n+1−r_*, use the pair consisting of i and one high-private rival, leaving another high-private rival out. When there are exactly two high-private rivals, the high one's shared-capacity condition is k_j≤n+p_i, which holds since p_i≥1; the other has k_i≤n. In the three-high case every p is ≥1 so both conditions hold. The required shared w≤2n since the appropriate opposite p is positive whenever k=n+1. Thus lower bound 2 applies again.

It remains that r=max(k_i)<r_*. First pretend every pair group was opened. Put ones on all c opened common flags, none on privates, and w₀ ones on pairs. Take K=Σk_i and choose w₀=K if all three private counts have the same parity, or K+1 otherwise. Then w₀≤3r and the pair omitting i can be assigned o_i≤floor((w₀−k_i)/2) ones with Σo_i=w₀: the three upper bounds sum to at least w₀. This keeps all rivals alive in the pretend opening. In the actual opening replace each o_i by min(o_i,n−p_i). Removing Δ_i ones from the pair omitting i costs at most p_i and helps i's viability; it can only reduce another rival's left-hand side by Δ_i, while that rival's right-hand side drops by p_i. Thus all rivals still live. The baseline survives because c+w₀≤n+3r≤2n. Here Σh_i≤w₀≤3r, and lower bound 3 gives 7n+3−6r≥6n+2+r_*.

This proves the global lower bound from the physical pair/core/private inventories. Equal pair distances alone do not determine it. No implication is claimed for prime occurrence or unrestricted-feedback optimal depth.
