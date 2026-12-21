# Group the seam signatures before decoding near-dyadic Pascal charge

In [Euclid's near-dyadic decoder](./euclid-gilbreath-near-dyadic-distance-path-syndrome.md), distance j=M−c and s local source bits yield residue paths after applying D^c. Each path contributes one two-choice toggle on the first h=min(c,s) source bits. The straightforward XOR dynamic program charges up to min(M,s+j) passes over the 2^h-state bank. In fact the exponential part needs **fewer than 3·2^ceil(log2(h)) passes**, independent of M. This holds with arbitrary nonnegative physical report costs.

## The toggle is a short Lucas window

For each residue path q mod M its toggle is the XOR of the h-bit column signatures of the physical bits belonging to that path. But every index i contributing to one of the first h equations lies at i<=j+h−1<=M−1. So at most one such physical index is on a given residue path: the toggle signature is exactly the length-h Lucas column at q.

Now set P=2^ceil(log2(h)). By the [short-window Lucas catalog](./gauss-gilbreath-local-charge-low-bit-catalog.md), a signature either lies inside one P-block, or crosses one boundary. Inside an occupied block there are at most P−h+1 patterns, all from one motif. For the h−1 possible boundary splits there are at most three nonzero occupancy configurations 01,10,11. Allow one additional zero pattern. This bounds the number of nonzero distinct signatures by
```
(P-h+1)+3(h-1) = P+2h-2 <= 3P-2.
```
Taking a subset of the signatures (because the physical window may be shorter than M) cannot increase this number.

## One priced switch per signature

First put every residue path in its cheaper orientation and subtract the resulting syndrome from the target. For each nonzero signature a, group all the paths with toggle a. An even number of switches has cheapest cost zero; an odd number has cheapest cost equal to the minimum orientation-cost difference in that group. Thus discard all but one cheapest switch per nonzero signature. Apply the XOR dynamic program to those representatives, and add back the cost of the cheaper base orientations. No assumption on whether different groups reach the same cheaper syndrome is needed: the dynamic program still glues them exactly.

The work is O((s+j)c + (P+2h)2^h) by the straightforward construction of the low signatures; this replaces Euclid's factor min(M,s+j) in the second term. If c shares a factor u=2^v with M (take v=v_2(c) for c<M), first decimate using the exact u-lane splitting. Each lane has deficit c/u, hence bank size at most 2^(c/u). In particular c=2^v gives independent two-state seams and no exponential cost in c, even with unequal costs and unequal lane lengths. Neither compression changes the charge or the original parity model.

At c=3, the two odd-dependent eight-entry charge tables are the unweighted short example; the grouped dynamic program also handles arbitrarily long and nonuniformly priced windows. This concerns local charging on the anchored Gilbreath pipeline, not an infinite prime claim.
