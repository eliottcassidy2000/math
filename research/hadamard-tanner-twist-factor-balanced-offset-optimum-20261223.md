# Optimal cyclic allocation of Tanner twist exponents

Circular pass 41, directory 000203. Source rate.tex gives the offset formula for its matrix-action Tanner construction. We optimize that formula exactly, not the entire code rate or distance.

Fix q=p^H, H>=s, choose positive integers e_0,...,e_(s-1) summing to H and h_i=p^e_i. For each cyclic starting position i put
```
o_i = 2 sum_(k=1)^(s-1) p^(e_i+...+e_(i+k-1)).
```
This is the source offset list up to cyclic indexing. Define B_k=floor(kH/s), r_k=kH-sB_k. Then the sharp minima over all exponent words of their maximum and total offset are
```
min max_i o_i = 2 sum_{k=1}^{s-1} p^ceil(kH/s)
min sum_i o_i = 2 sum_{k=1}^{s-1} [(s-r_k)p^B_k+r_k p^(B_k+1)].
```
They are attained simultaneously by the mechanical balanced word e_i=floor((i+1)H/s)-floor(iH/s), with any cyclic starting phase. This simultaneously minimizes the common degree cutoff needed to accommodate every source part, and the total reported offset bill.

Proof of maximum lower bound: define periodic prefix discrepancies D_i=s sum_{j<i}e_j-iH and choose i with minimum D_i. For every k forward, D_(i+k)-D_i>=0, hence that same i has k-window sum >=ceil(kH/s). Its offset alone gives the lower bound. The mechanical word has every k-window sum floor or ceil, so achieves it. No independent choice of cuts per k is needed.

Proof of sum lower bound: for each k the s cyclic window sums total kH. For integer inputs the strictly convex p^x has minimal sum when the integers differ by at most one (transfer one unit from a larger to smaller argument if difference>=2). Apply this for each k and sum. The mechanical word balances every window length simultaneously by telescoping floors.

**Equality classification for total offset.** Every minimizer balances every cyclic window length, since each k tariff individually has a lower bound and strict convexity. Equivalently all prefix discrepancies D_i lie in a span strictly smaller than s. To see it, any D_j-D_i is the difference between s times an integer window sum and its expected numerator; each balanced choice has absolute value <s. Conversely that condition forces floor/ceil window sums. Put g=gcd(H,s); D_i are all multiples of g and D_i mod s = -iH mod s. They take all s/g multiples of g mod s. Within span <s, repeated residues must agree and all distinct residues must occupy exactly s/g consecutive multiples of g (no gap is possible since their span is at most s-g). This determines the word by the location of that interval and the residues, with D_0=0. As the mechanical starting phase rotates through one period, the interval shifts through all these possible positions. Thus the total minimizers are exactly rotations of the mechanical word, its primitive period s/g.

Examples p=2,H=7,s=3: e=(2,2,3), offsets 40,72,80 (cyclic), total 192 and maximum 80. For H=8,s=3: e=(2,3,3), offsets 72,144,80, total 296; minimum maximum 144. The latter 144 and former 192 are actual optimized additive offset tariffs, not a coincidence of code dimensions. For equal e, the formula recovers the source common offset 2(h+h²+...+h^(s−1)).

The result is specific to minimizing the total and worst offsets. Maximizing the source's multiplicative rate lower bound at fixed intermediate d may involve a different cost, and is not claimed here.

Archive: coherent time tensor and ranked recursion (same marked choices across all rows), complete cross-bank rectangle splitting (all row charges), diagonal rank and curried first-arrival boundary (named prefix costs). Gauss's earlier mechanical circular address theorem is the same simultaneous balancing principle; the new exponential window tariff and common minimum cuts are specific to the Tanner twist comparison.
