# Three physical Pascal views need 11,797 rank, with at most four per endpoint

The [pure/mixed two-selector bound](https://github.com/eliottcassidy2000/math/blob/608e0dbdce82abab0b753d504e0ffe49ff842224/research/gilbreath-prime2-both-selector-caps-joint-3933-to-7865.md) can be strengthened by retaining the **odd pure** physical bank too. The three views are A, B and A XOR B. An individual ternary endpoint contributes at most **four** to the sum of their ranks, not six. On the same actual-prime terminal collar, the free endpoint matrices must have sum of ranks at least **11,797** strictly after depth 33,554,431. Consequently **C+B≥2,950** for the count of free clusters plus their dyadic-merger chains (here B denotes the chain count, not the matrix), hence at least **1,475** actual free clusters. This is a necessary condition for first failure, not an exclusion of all routes.

## Physical rank of all three views

As in the prior note, set H=floor(s/P), P=8192. Every low column is a polynomial of degree ≤H in the high index. The pure even bank f(2t) selects the even high Newton degrees; the mixed bank f(2t)+f(2t+1) selects the odd degrees. The pure odd bank f(2t+1) has degree ≤floor(H/2) in t, by Lucas on binom(2t+1,j). Its low-column polynomials are independent too: a nonzero relation would persist on the aligned raw odd selector, which is the certified pure bank with start shifted by P. The raw anchor has full rank at each shifted phase.

If H=2m the pure even and pure odd physical banks each have m observations and degree bound m, while the mixed bank has m observations and degree bound m−1. If H=2m+1 the even pure has m+1 observations for degree m, and both the mixed and odd pure have m observations for degree m. In both cases the sum of the three physical ranks is at least 3P−2. Only complete q-blocks are used, so the possible corrected endpoint is absent.

Apply K=2048 high differences in each bank and the common Newton/filter construction, retaining all but the last two columns in each. The loss on the terminal subpath is at most L=735 under the published gap cap. As before the early terms through 2PK−1 are gone, and exterior run terms and costly turns cost at most 3L+4 per view. The remaining rank sum is at least
```
3(P−K)−2−3(3·735+4)−6 = 11797.
```

## Exact three-view table for one endpoint

By the [flat joint mask identity](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/research/gilbreath-prime2-flat-joint-pascal-mask-and-rank-veto.md), let A be the first half of the exact mask (pure even) and B the second half (mixed). Pure odd is A+B: shifting the source argument by P gives binom(c+P,z)=binom(c,z)+binom(c,z−P) in characteristic two. If the physical banks have different numbers of rows, extend the formulas to a common height first and then restrict, which cannot increase ranks.

Write E=2Pd+εP+r and c=2Ps+δP+a with 0≤r,a<P. Let U be the low mask with entries at v=r−k for submasks k of a with k≤r; let W have entries at v=P+r−k for submasks k of a with k>r. Both are restricted to v≤P−3. Their supports are disjoint. Let X and Y be the two high vectors, at degrees d and d−1. Omitting outer-product symbols, the exact table is
```
δ ε   A            B            A+B
0 0   X U          Y W          X U + Y W
0 1   X W          X U          X (U+W)
1 0   X U+Y W      Y (U+W)      (X+Y) U
1 1   X (U+W)      X U+Y W      (X+Y) W
```
It follows by splitting the low submask at k=r and including the high low-digit bit P only when δ=1. All rows of the table have sum of ranks at most four. The second row costs at most three, and if W is empty the sum is at most three regardless of parity. Thus every ternary endpoint, merged or unmerged, can be counted at most four times across the three views. Their additive contributions (with all exact mask cancellations still valid) give 4(C+B)≥11797. Exact repeated high labels or absent submask parts may further reduce the contribution.

The relevant archive transfers are [the unnamed common-frame comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md), [the four-vertex XOR cut](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), and [the dyadic merger for same-frame seams](https://github.com/eliottcassidy2000/math/blob/d784bc7a2fd4a0a6f7964d08508cb0affc874410/research/gilbreath-prime2-dyadic-straight-gaps-merge-turn-packet-endpoints.md). The third view is not an independent arbitrary bank: its exact XOR relation is what makes the combined rank charge stronger. Actual arithmetic must still rule out the surviving route.
