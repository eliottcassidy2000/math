# Sharp unit-residue Sidon radius and actual prime-factor 3×3 trade

This complements [Neményi's two-trade veto](https://github.com/eliottcassidy2000/math/commit/76580d824bf6987cef4f5fa64de805378a335485) and [Erdős's Pasch/Fano exclusion](https://github.com/eliottcassidy2000/math/commit/dc7623afd3b19dc705a7366ffaa3c00618d821c7).

## Exact radius

For W>=1 let S be positive integers in a single invertible residue c modulo W. If max sqrt(S)-min sqrt(S)<W, all unordered pair products, including repetitions, are distinct. Indeed any nontrivial collision has sorted x<y<=z<t with xt=yz. Write x=gu,y=gv,z=hu,t=hv with gcd(u,v)=1 and v>u,h>g. All factors g,h,u,v are units modulo W. Equality of the marked residue gives v-u>=W and h-g>=W. Thus t>=(g+W)(u+W)>=(sqrt(x)+W)^2 by AM-GM. Sharp as an infimum in every unit class: take u=1 mod W tending to infinity and g=c mod W with g-u bounded; put v=u+W,h=g+W. Equality in sqrt width holds exactly if g=u and both differences W; this requires a square residue. For odd integers W=2, the sharp square-root radius is 2.

## Genuine three-against-three trade with all nine factors prime

The following 3×3 matrix has distinct primes, and every row and column sums to the same integer:
```
999999999617 999999999857 1000000000471
1000000000339 999999999899 999999999707
999999999989 1000000000189 999999999767
```
Rows (product):
- 999999999944999999807023000025796199
- 999999999944999999896027000010032027
- 999999999944999999956447000000484407
Columns (product):
- 999999999944999999870647000001428207
- 999999999944999999968327000002729727
- 999999999944999999820523000032154699

All six products are distinct; total product is equal across both shores. Every opposite pair of edges shares exactly one factor; within each shore edges are disjoint. The selected factor hypergraph is the linear K3,3 incidence board (vertices are its nine graph edges). It has no Pasch or 2-trade but has a 3-against-3 balanced trade. Any Pasch in this six-edge system would be a closed proper nonempty vertex subset in the connected incidence graph; impossible.

At P=999999999944999999807023000025796197, all six lie strictly in (P,(sqrt(P)+1)^2). Their full width is 161303999976933528, and max-P-1<2sqrt(P) follows by squaring positive integers. All factors are >9e11 whereas P^(1/4)sqrt(log P)<1e10 since P<10^36 and log P<100. Thus they are genuine rough triprime integers even at the Jacobsthal cutoff. P is an integer interval center, not claimed prime; the example is NOT a failed Andrica interval.

Search: group primes near 1000000000039 by triple sum. Choose two disjoint triples with equal sum and permute the second row; the third row is forced column by column. Equal row/column sums cancel the leading linear term of the product lift, leaving quadratic and cubic variation.

Minimal certificate (Python 3; trial division verified in JS on these exact-representable factors):
```python
from math import isqrt, prod
B = [[999999999617,999999999857,1000000000471],[1000000000339,999999999899,999999999707],[999999999989,1000000000189,999999999767]]
C = list(zip(*B))
F = sum(B, [])
assert len(set(F)) == 9
assert all(x > 1 and all(x % d for d in range(2,isqrt(x)+1)) for x in F)
assert len(set(map(sum, B+C))) == 1
r, c = list(map(prod,B)), list(map(prod,C))
assert len(set(r+c)) == 6 and prod(r)==prod(c)
P = min(r+c)-2
assert all(z>P and (z-P-1)**2 < 4*P for z in r+c)
assert P < 10**36 and min(F)>10**10
```

Short two-trade and Pasch/Fano exclusions do not imply trade-free arithmetic geometry. The first balanced cubic board survives even with actual prime factor labels and width much smaller than the Andrica window. The next obstruction must price coverage of rough sites, not just absence of short incidence cycles. This example asserts the selected subhypergraph only, not the entire interval's hypergraph.

Three archive branches: [odd multiplication wedge divisor/root fibers](https://github.com/eliottcassidy2000/math/commit/eb0d45254d37c47f49a9cd5e78d38954ef3e7334), [square/pronic blue spine](https://github.com/eliottcassidy2000/math/commit/6fe3cc730ce8e331ed3212c5ea83d12aee66880b), [p²qr folded four-tile divisor cube](https://github.com/eliottcassidy2000/math/commit/ea44263007b02dc5052521b4346844794bf6e033). A named arithmetic factor address distinguishes the two shores.
