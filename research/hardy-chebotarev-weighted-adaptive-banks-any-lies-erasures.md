# Exact adaptive costs for weighted banks with any lies and erasures

The [one-fault weighted-bank theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c853000255fdf98e493784dfa28943152313898b/research/chebotarev-psl2-exact-adaptive-one-fault-weighted-bank.md) has a direct extension to any integers t,b≥0. A report reads one of s independent coordinates, each with at least two possible values. The physical report slots are separately fallible; another read of the same coordinate is allowed and costs again. Up to t reports can be arbitrarily wrong and up to b additional reports can be flagged as erased. Sort coordinate costs w₁≥⋯≥w_s, and put
```
S=Σw_i,   M=max_i(w_i−Σ_{j>i}w_j).
```
The sharp adaptive worst-case cost is
```
(t+1)S + t M + b w₁.
```
A fixed report bank costs (2t+b+1)S. The result transfers to the split-torus resolvent rows and weight conditions of the one-fault theorem, without changing their arithmetic scope.

## Upper bound: only visible corruptions reduce later budgets

Process coordinates in sorted order. If r is the remaining lie budget, read the current coordinate until some value has been seen r+1 times, ignoring flagged erasures and reissuing their reports. That value is necessarily truthful. The remaining nonerased reports on this coordinate were visible corruptions. If there were c_i of them, charge them to the common lie budget and use r−c_i for the next coordinate. The cost before erasures is therefore
```
Σ_i (t+1−Σ_{j<i}c_j+c_i)w_i
 = (t+1)S + Σ_i c_i (w_i−Σ_{j>i}w_j)
 ≤ (t+1)S+t M.
```
The erasures cost at most b w₁. This works with arbitrary corrupt alphabet values, not only binary swaps.

## Lower bound: attack the (t+1)-st read, not the first

Restrict each coordinate to a binary choice. Erase the first b reads of a heaviest coordinate regardless of transcript, then ignore erasures when numbering reads. Every successful path must query that coordinate until it has a nonerased report, so these erasures cost exactly b w₁. Along the all-zero nonerased transcript each coordinate needs at least t+1 reports, or its single-coordinate flip is still compatible with t lies.

Order coordinates by when their (t+1)-st nonerased report occurs on this baseline transcript. For a chosen coordinate i, follow baseline until just before that report. Now give value one on the next t nonerased reports of i, and zero everywhere else and thereafter. Until the 2t+1-st report of i, both the all-zero input and the input flipped only at i are feasible: the first t zero reports would be lies for the flipped input, and the next t one reports are lies for the zero input. Thus the algorithm must make at least 2t+1 nonerased reports of i. All coordinates preceding it in the order already paid t+1. Each coordinate later in the order must pay at least one in total, because leaving it entirely unread allows its single-coordinate flip with the same t lies at i. The resulting cost is at least (t+1)S+t(w_i−Σ_{j>i}w_j)+b w₁ in that order.

This works against any interleaving. The minimum over orderings of the maximum bracket is attained in descending order: replacing adjacent a<b by b,a with later total R changes the local maximum from b−R to max(b−a−R,a−R), which cannot increase it. For the fixed lower bound a pair differing in one coordinate must have transcript distance at least 2t+b+1; uniform replication attains it.

## Split-torus bank consequence

Use the [same hard binary product and simulation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c853000255fdf98e493784dfa28943152313898b/research/chebotarev-psl2-exact-adaptive-one-fault-weighted-bank.md#2-realization-and-lower-bound-reduction): a batched action is no cheaper than the separate coordinates it actually reads. A physical corruption in one of the simulating coordinate reads produces at most one corrupt simulated report. A flagged erasure can similarly mark the entire current simulated report as erased, with no extra cost. Thus the same lower bound applies to arbitrary transitive coset actions where the source simulation is valid. The upper construction simply reissues separately fallible Borel reports. In the source’s one-bit pure prime-power exception the corresponding formula is (2t+b+1)pT; in the zero-live-coordinate two-type case it is (2t+b+1)(p+1).

For the full-inertia slice at p=109, weights are 2,970 and 220. Two lies cost **15,070** adaptively versus **15,950** fixed. With one extra flagged erasure, the costs are **18,040** and **19,140**. For p=1471 with mark 7 and prime-to-7 inertia the weights are 10,304, 7,360, 4,416; two lies cost **75,072** adaptively versus **110,400** fixed. This is recovery of the abstract pair, not recovery of a named Frobenius generator and not an arithmetic Chebotarev error estimate.
