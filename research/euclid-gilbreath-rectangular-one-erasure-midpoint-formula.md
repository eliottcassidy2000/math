# One erased midpoint in a rectangular Gilbreath fold

For [Hardy's m by n fixed-sum output rectangle](https://github.com/eliottcassidy2000/math/blob/27d310c28af1794399e8ee686f0a279aa5d5b03c/research/hardy-gilbreath-rectangular-fixed-sum-midpoint-budget.md), 1<=m<=n, the exact minimum number of named middle heights surviving any one deletion is as follows. Here [condition] is its indicator.

- m>=3: n+m+1 − [n odd and n−m<=1].
- m=2: n+3 − [n=3] − [n=6 or n=7].
- m=1: sum over p=0,1 of 2 floor((L_p+1)/2), with L_p=min(n−p,floor((n−p+1)/2)).

The square case recovers the [previous parity surcharge](https://github.com/eliottcassidy2000/math/blob/ec1abfaf32a930ffd68a5f124a394c9969e5c19e/research/euclid-gilbreath-robust-fixed-sum-midpoint-banks.md). The m=2 exceptional deficit at n=6 or 7 is a five-label path-with-branch bottleneck, not a semantic split failure.

## Proof

On lane p write each unsigned label as 2a+p. Put N=n−p and L=min(N,floor((N+m)/2)). Only a=0,...,L occur in edges, which are a<b with b−a<=m and a+b<=N. Indeed a high endpoint a>N/2 has a partner iff 2a−m<=N; every low has an immediate neighbor except the degenerate N=0. Choose multiplicities b_a in {0,1,2} with b_a+b_b>=2 on edges. Even lane a=0 has only one actual height available; all other labels have two. Disjoint edges covering k vertices and disjoint odd cycles covering l give a lower bound k+l, by summing demands on each component. Taking one height per active label always works.

For m>=3 pair every high a>floor(N/2) with N−a. These are disjoint valid edges. Set c=N−L. In odd N the untreated vertices are 0,...,c−1. For even c pair adjacent; for odd c>=3 use a triangle on the first three, then adjacent pairs. If c=1, absorb vertex 0 into the reflection pair (2,N−2) to form a triangle: N>=5 and m>=N−2 in this case. Thus every active label is charged in odd N.

For even N=2h the untreated vertices are 0,...,c−1 and h. When c is odd, pair h with c−1 and pair the remaining prefix adjacently. If c is positive and even, form a triangle with h and c−2,c−1, then pair the prefix. Indeed h−(c−2)=floor(m/2)+2<=m here. The only remaining case is c=0, where the reflection edges certify L vertices and m>=N. On the odd-label lane the deficit of one is achieved by taking two heights at a<h and no heights elsewhere: the center and high labels are independent. On the even-label lane, 0 touches every other label with only one height at 0; this forces cost L+1 whether 0 is retained or not. Combining lanes yields the first formula.

For m=2 and odd N=2h+1, pair h to h+1, leaving the prefix of length h, which pairs adjacently or uses one triangle for odd h>=3. When h=1 use the triangle on 0,1,2. In even N=2h there is only the high vertex h+1, whose unique neighbor is h−1. After pairing it, pair h with h−2 and cover the earlier prefix by edges and, if needed, one triangle. The exceptional cases are h=1 (the c=0 case above) and h=3 (the five active labels). At h=3 the edges (4,2),(0,1) charge four and multiplicities (0,2,2,0,0) attain four, including the pinned lane. This gives the second formula. For m=1 each lane is a path of L+1 vertices. A maximum matching charges twice its size, attained by doubling odd indices and omitting even indices, compatible with the pinned a=0 constraint; a lane N=0 contributes zero.

Checked all 2,145 rectangles through n=65 against an independent bipartite maximum-matching replay: replace each label by a left and right copy; an old edge gives both directed copy edges. A cover yields multiplicities by counting selected copies. Conversely any multiplicity solution lifts to a cover by using the same side for every singleton, and both or neither side for multiplicities two or zero. Force the left copy of 0 absent in the even lane and include its right neighbors before solving the remaining matching. This tests the closed formula without using its constructive proof. The tape model is synthetic; it does not lower any prime-wheel cutoff.
