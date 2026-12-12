# First shortening k-hub switch after all smaller cuts pass

This extends the [exact four-hub threshold](https://github.com/eliottcassidy2000/abstract-structures/commit/70ef3acd98a5c0409df44bba818372c5c743f10a), not the quartic minimization. Write n=2h+ε, ε=1 or 2. Assume h≥2k, and k≥2 for ε=1 or k≥3 for ε=2. Among supports for which all cuts on fewer than k vertices are nonshortening but some k-cut shortens, the exact minimum number of support edges is

    kh − ceil(k(k−ε)/2) + 1.

Every witness at the minimum consists of an independent set of k hubs meeting every support edge. Its hub deficits sum to ceil(k(k−ε)/2)−1. This gives 4h−5 and 4h−3 in the prior odd/even four-hub case, and continues to arbitrary k under a uniform linear size condition.

## Lower bound and equality

For a proposed switching set S of size j let D(S)=Σ_(v∈S)(h−deg(v)), and e(S) count internal support edges. The switching cut has j(n−j) entries, of which jh−D(S)−2e(S) lie in the support. It shortens precisely when

    D(S)+2e(S) < τ_j := j(j−ε)/2.

The integer Q=D(S)+2e(S) is therefore at most ceil(τ_k)−1 for a shortening k-set. At least kh−D(S)−e(S)=kh−Q+e(S) edges meet S. This is at least kh−ceil(τ_k)+1, and equality forces e(S)=0, equality in Q, and no edges away from S. This argument uses only the marked shortening set, not the smaller-cut constraints.

## Balanced deficits attain the bound with every smaller cut safe

Put d=ceil(τ_k)−1, take k independent hubs, divide d into k nonnegative integers δ_i as evenly as possible, and give hub i exactly h−δ_i distinct neighbors chosen among the n−k nonhubs. There is enough room because h≥2k. This uses kh−d edges and each nonhub has degree at most k. To check cuts, first consider a j-subset of hubs with j<k.

- If k−ε is odd, every hub deficit is at least floor((k−ε)/2), which is at least (j−ε)/2. This covers both parities of n whenever k−ε is odd, including the case where the remainder vanishes.
- If k−ε is even, all hub deficits are (k−ε)/2 except one less by one. Thus for j≥2 their sum is at least j(k−ε)/2−1≥τ_j, because k−j≥1. For j=1 deficits are nonnegative, which suffices.

Now add t nonhubs to a subset of j−t hubs to form a smaller j-cut. Those vertices contribute at least t(h−k)≥tk, whereas τ_j−τ_(j−t)≤tk. Internal support edges can only increase Q. Hence no smaller cut shortens, while the k-hub cut shortens because d<τ_k.

The statement concerns plain switching cuts. If one also allows global reversal, complemented cuts are automatically safe for these constructed witnesses: their smallest possible size is at least h², whereas 2(kh−d)≤h² from h≥2k and d≥0. In particular this upper witness is still legal for the smaller-cut test in the full switching-and-reversal equivalence. The result says nothing about which legal support minimizes the quartic profile at that edit count.

## Related seam ideas

[The actual-degree quartic ledger](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a) needs the true hub deficit, not the degree of a reconstructed regular model; [partial dyadic overlaps](https://github.com/eliottcassidy2000/math/commit/9f62704f818ad127f2c8d634cdc445d38d9e6e32) separate pair overlap from a higher-order phase read; and [the finite cube carry](https://github.com/eliottcassidy2000/math/commit/c9e2ffa6bc476d12a300af613807d6860d876c50) uses an extra sign read when the original faces all agree. Here smaller cuts can all be correct until one independent hub panel reaches its exact total deficit threshold.
