# Exact statistical strength of the first anonymous residue-tree distinction

The [multi-query indistinguishability hierarchy](https://github.com/eliottcassidy2000/math/commit/4531781fe3865e03d69e6d6af49cebf8a649457f) has a very small gap even at its first distinguishing order. Let Δ_k be the total variation distance between the two full anonymous k-query laws at the first distinguishing k (which doubles under each four-slot graft). The law includes sorted valuations, each likelihood ratio, and the full labeled matrix of query-to-query distances, but no absolute addresses. Then
```
Δ_2 = 8 p^(−4−a−b)     for the base depths a<b<c,
Δ_(2k) = 4 C(2k,k) p^(−4k) Δ_k².
```
Consequently, at k=2,4,8,... on charts with 2k² marks,
```
−log Δ_k = (2 log p − log 2) k log_2 k + O_(p,a,b,c)(k).
```
A nonzero distinguishing probability is therefore not the same as a practical identification scheme. Independent k-probe batches need at least order 1/Δ_k batches to achieve constant distinguishing advantage (by product TV subadditivity). This is not a lower bound for addressed, adaptive, or larger-batch schemes.

## Base total variation

Let μ_ℓ be the local one-query report of a two-mark slot of type ℓ. For d<ℓ the branch-exit report has valuations (d,d), probability (1−1/p)p^(−d), and likelihood p^d/(1−1/p). At the split level ℓ an exit missing both occupied next digits has that same repeated valuation pair but likelihood p^ℓ(1−2/p)/(1−1/p)² (absent if p=2). Entry into one of the two split digits gives unequal valuations. Thus the split reports are supported off the pre-split reports, and the possible exit depth is encoded in the observation.

Write U=μ_a−μ_b and W=μ_c−μ_b. The two laws in U agree before level a and have disjoint support from their respective subsequent mass p^(−a); similarly for W at level b. Wherever both signed differences have nonzero density they are on the common negative μ_b split support. Hence there is no cancellation in U⊗W+W⊗U, whose L1 norm is 2·(2p^(−a))·(2p^(−b)). The ordered sibling placements in (a,c)|(b,b) minus those in (a,b)|(b,c) give precisely that signed tensor, multiplied by p^(−4). The opposite-parent placements give its negative, since the total over all distinct slots depends only on the multiset of types. They occur in disjoint distance strata (query distance valuation one versus zero). Observations within the same slot or outside filled slots agree. Taking half the sum of the two L1 norms gives Δ_2.

## Exact graft recursion

At 2k probes, if at most one slot contains k or more probes, the same symmetry as in the indistinguishability proof gives no discrepancy. The only possible differences have two slots with k probes each. The partition of the labeled probes into their two k-sets is visible from the query distances at depth two. For one such unordered partition, order its two groups by the group containing the first query. Write μ,ν for the local k-probe laws, and L=μ−ν. The ordered sibling slot assignments give a difference
```
2 p^(−4k) · (L⊗L).
```
The opposite-parent assignments give its negative. The slot weights are p^(−4k) because there are 2k samples in prescribed depth-two slots. The two signs are again on disjoint observed strata. Each L⊗L has L1 norm (2Δ_k)², giving TV of 8 p^(−4k) Δ_k² per partition. There are C(2k,k)/2 partitions. Stirling and division by the new k give the asymptotic formula by summing a constant overhead per doubling.

For example p=2 with depths (0,1,2) gives Δ_2=1/4, Δ_4=3/512 and Δ_8=315/2³¹. These probabilities are local observation laws, not global Smith invariants.
