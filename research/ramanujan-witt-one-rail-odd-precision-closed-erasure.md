# A closed one-rail erasure formula at odd Witt precision

The [exact rail count](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md) colors the full bank. The [erasure note](https://github.com/eliottcassidy2000/math/blob/5eeb35a426468f6117aa5212c44f8c32128b3389/research/rh-witt-rail-erasure-resilience-and-one-rail-matching.md) closes the even one-rail case, and reduces odd precision to a family of bipartite matchings. For the full prime-power bank **no matching search or prefix scan is needed at odd precision either**.

## Formula and certificate

Let p be prime, k≥1 and D≥0. Taps are the positive multiples of p at most D. Distinct taps i,j conflict iff i+j≤D and w(i)+w(j)>k, where w=min(k,v_p). Put a=floor(k/2), L=p^a, M=pL, n=floor(D/M). The low taps are the nonmultiples of M. They are pairwise compatible. Call a high tap *safe* if it has no low neighbor.

1. If k=1, all highs are safe (there are no lows).
2. For even k, the only possibly safe high is nM, if present.
3. For odd k≥3, all indices j with p∤j give safe highs jM. The only possible extra is nM when p divides n.

In cases 2 and 3 the exceptional last high, if relevant, is safe iff e>a or D−nM<p^e, for e=max(1,k+1−w(nM)). For n=0 ignore this test.

Let F(x) count safe high degrees at most x and put T=floor(D/2). To evaluate F(x), clamp j=floor(x/M) to the range [0,n]. For k=1 take j; for even k start at zero; for odd k≥3 start at j−floor(j/p). In the last two cases add the exceptional safe high if present and j=n. Let s be the largest safe high degree at most T, if any. In units of M it is floor(T/M) for k=1; for odd k≥3 it is the same index unless divisible by p, in which case subtract one. Omit it if nonpositive. There is no such s for even k. The last high, when present, always lies above T.

The exact one-rail deletion cost is
```
E(1) = n − [F(D)−F(T)] − 1{s exists and F(D−s)=F(T)}.
```
In particular, at fixed odd k≥3,
```
E(1) = (p+1)D/(2pM) + O(1).
```
At even k it is n or n−1, as already proved in the erasure note. At k=1 the bank is the pure degree threshold graph and the deletion cost is max(0,floor((n−1)/2)).

Proof: Suppose a≥1. Order the unsafe highs as x1>x2>⋯, descending. Every unsafe high can conflict with a low of valuation exactly a whenever that low is in degree range: this is the definition of the high valuation threshold in even precision, and in odd precision an unsafe high must have valuation ≥a+2. For each r≥1 the degree (r−1)M+L has valuation exactly a. If D−x1≥L, give x_r this low: consecutive distinct high degrees differ by at least M. If D−x1<L, give x1 any one of its low neighbors (necessarily of valuation below a), then give x_r for r≥2 the shell tap (r−2)M+L. The latter is within range since M>L. We have paired every unsafe high with a *distinct* low. An independent set containing an unsafe high cannot contain its paired low. Replacing all its unsafe highs by their paired lows simultaneously preserves cardinality and compatibility with any safe highs. We can therefore take a maximum bank to include all lows and only safe highs. The formula for which degrees are safe follows by testing the smallest possible neighbor p^e; for non-last highs there is room at least M, so every eligible valuation has room.

Among safe highs above T there is no conflict, and among those at most T any two conflict. If we keep one lower safe high, the largest choice s maximizes its feasible upper tail, which is exactly the safe degrees >D−s. Adding s improves on keeping the entire tail by one iff it erases none. This proves the formula, with the chosen bank as a certificate. For k=1 skip matching and use the same tail argument on all highs.

For p=2,k=3,D=80, M=4, the formula gives 14 deletions from 40 taps, so 26 on one rail, matching the earlier bipartite calculation. At fixed odd k≥3, strictly more highs can share one rail as the finite cutoff grows: the best subset contains (1−1/p)D/(2M)+O(1) high taps along with the lows. Under a **permanent** compatible subset for all cutoffs at most one high can be kept, since every high-high pair eventually conflicts. Keeping M with all lows attains that permanent bound. This complements the [online color recourse theorem](https://github.com/eliottcassidy2000/math/blob/047c4d27a3e64034b64129b78e39b217e028579a/research/rh-witt-rails-growing-cutoff-optimal-recourse.md), which optimizes an assignment of all taps, not one retained rail. Neither optimum is the [total physical length optimum](https://github.com/eliottcassidy2000/math/blob/748bece5ed2846b90341fb9da1e3388b85b34192/research/rh-witt-independent-rail-length-sharp-leading-budget.md).

## The named-anchor refinement

The independently derived [unanchored closed form](https://github.com/eliottcassidy2000/math/blob/a3ac4d6f75bebf33e80c4da97449af709387db6c/research/rh-witt-one-rail-erasure-closed-form-odd-precision.md) answers how many deletions if the layout may choose any survivor. The shell method also removes matching search when a **prescribed high x≤D/2 must survive**, even if x has low neighbors. The difference can be linear in D.

Set R=D−x, u=w(x), b=k−u, e=max(1,b+1), c=floor(R/M). Start by keeping x. The available lows are all lows except those of degree at most R with valuation at least e. The number removed is floor(R/p^e)−c if e≤a, otherwise zero. The only possible other highs are the tail y>R, which is independent even before discarding its low conflicts.

For a tail high y, any low neighbor z satisfies z≤D−y<x≤R. It escaped the initial removal exactly when its valuation is at most b. Thus if b=0 there are no residual conflicts. Otherwise the only possibly unsafe tail highs have w(y)>u. All such highs are multiples of p^(u+1), and the remaining common neighbor shell is degree p^b with translations by p^(b+1): those taps all have valuation b, survive the initial removal, and suffice to conflict with any such high in degree range. Since b<u, this spacing is no greater than the gap between the offending highs. The same descending exchange matches every unsafe tail high to a different available low. For the nearest high to D, if p^b is too large, match it to a smaller-valued residual neighbor if it has one; all following matches can use the valuation-b shell. If the shell were not low this branch would be empty: for a high anchor b≤a.

For a closed count let N_bad be the count of multiples of p^(u+1) in (R,D], computed by two divisions. When b=0 put N_bad=0. When b≥1 and this interval contains such a multiple, its largest multiple Y is a nonoffender and must be subtracted from N_bad exactly if D−Y < p^max(1,k+1−w(Y)). Every earlier multiple is far enough from D. The exact maximum bank size with the anchor is then

    1 + (# initially available lows) + (n−c) − adjusted N_bad.

For mod 8 at degree 80, the unanchored maximum is 26. Keeping the historically favored anchor M=4 cuts it to 22; keeping x=8 cuts it to 5. The latter has the concrete witness {8,74,76,78,80}. At fixed odd k≥3, keeping M leaves only one possible extra safe high, the last high; the gap from the unanchored maximum is (1−1/p)D/(2M)+O(1). Conversely every safe high **above** the midpoint occurs in some unanchored maximum: the construction keeps the entire upper safe tail and adds a lower pivot only when it erases none.

The marked-anchor formula was separately checked by enumerating all tail subsets in 14,601 cases over p in {2,3,5,7,11}, k=1,…,10, D=0,…,176 for which the tail has at most 11 highs. This is an independent optimization from smallest rail count, total rail length, and product-phase read budget.

## Why this also erases higher interactions between distinct retained taps

The [higher-arity calculation](https://github.com/eliottcassidy2000/math/blob/e808b3a4dd673377be2190d5af772fb232d2550e/research/rh-witt-genuine-three-tap-cutoff-and-higher-order-dilation.md) gives a useful scope check. A surviving mixed monomial on distinct taps has total degree at most D and sum of the nonnegative coefficient deficits k−w(i) less than k. Each of its pairs therefore already conflicts. So every surviving mixed support spans a clique, and the maximum compatible bank deletes exactly enough taps to remove **all** mixed supports of order at least two in the distinct Euler-factor model. This does not erase [the carry from repeatedly powering one ghost element](https://github.com/eliottcassidy2000/math/blob/26d0c91c9c62c21d2c75d9cc84ba1fec8f14a09b/research/heraclitus_rh_witt_ghost_kernel_exact_cyclic_clocks.md), which isn't a distinct-factor monomial.

## What breaks when forgetting the full shell

For p=2,k=2,D=14, keep only the named taps {2,8,12}. Both highs have a low neighbor, but they share a single one and the two highs are mutually compatible. There is no simultaneous exchange. So neither the full-bank matching nor its answer holds on arbitrary selected banks. In particular it cannot bypass the [multi-prime pentagon obstruction](https://github.com/eliottcassidy2000/math/commit/604e440293c39848ea2d3c8d8464f03d27221b39): a single local shell exchange does not give common colors across primes.

The [March Witt/necklace session](https://github.com/eliottcassidy2000/math/blob/56030c366ed557b628ca44438ad618a329b04992/04-computation/witt_necklace_s90at.py) distinguishes primitive periods from power-sum traces. In [Hazewinkel, §17.11–17.15](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/Hazewinkel-Witt.pdf), the cyclotomic identity makes lcm and gcd enter necklace multiplication via periods of product orbits. This explains why a necklace retained by rank or a trace is not automatically an independent **labeled Euler-factor tap**: here the exact integer degree (not just a cyclic shift or orbit count) bounds whether two selected terms can meet. The [normal-basis necklace card](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md) has a parallel but different loss: retaining orbit length alone does not fix a common coordinate subset. No estimate for RH or absolute spectral heights is used or claimed.

## Exact checks

For p in {2,3,5,7,11,13}, k=1,…,11 and D=0,…,317 the formula and matching certificate were checked in 20,988 cases. Independent exhaustive high-subset enumeration applied to the 17,880 cases with n≤11. For any such subset, accept iff all high pairs are compatible and append every compatible low; maximize the resulting cardinality. For larger cases directly enumerate safe high pivots as an independent check of the closed formula. The general conclusion is from the proof, not extrapolation.
