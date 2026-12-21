# A delayed equal-budget Collatz overlap has a sharp ternary toll

**Proved for a specified word family.** The [Principia public inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) asks for a smaller positive predecessor of a shared endpoint. [Riemann's overlapping transfer](https://github.com/eliottcassidy2000/math/blob/49d2c521439a786a7086cf6c697782826a0b543b/research/riemann-principia-collatz-equal-budget-endpoint-transfers.md#overlapping-unit-transfers-reduce-the-cost-to-ar4) gives a two-unit predecessor difference with its first edit at the start. Keeping an arbitrary common prehistory of k letters reveals a different cost: the first valuation after the first edit must be an odd multiple of 3^(k+1). The intervening run of valuation ones can be arbitrarily long without further cost. The statement is about this motif, not about all possible equal-budget edits.

Fix a common prefix of k letters of total P, and any common suffix. Take a reference block a,b,1,…,1,c with a,b≥1, c≥3. Write its length as d+2, so b is its second letter and there are d−1 ones between b and c. Move one unit of c to the first letter and one to the penultimate letter (for d=1, the penultimate letter is b itself). Thus the words have the same length r and valuation total A.

For the accelerated odd map n↦(3n+1)/2^a, the full carry is C=Σ_(j=0)^(r−1) 3^(r−1−j)2^S_j, where S_j is the sum of the first j valuations. The two words give the same positive odd endpoint progression exactly when 3^r divides the carry difference; the solution for an odd endpoint then lifts uniquely modulo 2·3^r. All sufficiently large endpoints in the progression give positive odd predecessors for both, by reversing the exact affine steps.

The first affected prefix (j=k+1) gains one binary digit, the next d−1 prefixes each gain one digit, and the prefix ending just before c gains two. The carry difference is therefore

```
ΔC = 3^(r−k−2) 2^(P+a) ·
     [1 + 2^b ( Σ_(u=1)^(d−1) 2^(u−1)/3^u + 3·2^(d−1)/3^d )]
   = 3^(r−k−2) 2^(P+a) (1+2^b).
```

The sum and the final term telescope to one. The canceled terms are a whole common valuation-one relay; discarding that relay changes no ternary cost, but discarding the named prefix does. By the elementary 3-adic lifting identity, v₃(1+2^b)=0 for even b and 1+v₃(b) for odd b. Hence the exact condition is b≡3^(k+1) mod 2·3^(k+1). When it holds the edited predecessor is smaller by 2^(P+a)(1+2^b)/3^(k+2). The minimum valuation total at fixed r,k is r+3^(k+1)+1 (all other letters one except c=3). Minimizing the gap uses those same parameters. At k=0 this recovers the r+4 route; at k=1 the minimal middle valuation is nine and the smallest gap is 76. For example 2,199 follows (1,1,9,3) and 2,123 follows (1,2,10,1) to the common odd endpoint 11.

This is the same information distinction as the archived [signed-table cooling law](https://github.com/eliottcassidy2000/math/blob/693264db2d2d5459716a05329b468ad740d3a95a/research/collatz-signed-110-spill-synchronization-clock.md): a shared phase or orbit figure does not record the position of the first marked edit. In the inverse-fiber gate, the outstanding step is still to force an eligible word (or an entirely different smaller competitor) on an arbitrary orbit. This proof neither establishes that step nor needs access to any nonpublic Principia material.
