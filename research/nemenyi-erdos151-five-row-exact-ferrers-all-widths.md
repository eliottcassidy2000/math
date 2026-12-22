# Exact five-row Ferrers edit tariff at every width

2026-12-22. This extends [the arbitrary-endpoint #151 cone reduction and four-row tariff](https://github.com/eliottcassidy2000/math/commit/32ecabdc529a94e86dbfdce1c1fe4c90dc1c9b92). The local rectangular problem is solved, not distributed physical repair or unrestricted Erdős 151.

For a binary 5-by-b board, E_5(b) is the maximum, over boards, of the minimum number of entries changed to make every column a prefix of ones in a common row order. The exact all-width answer is

    E_5(b) = floor(7b/5) - 1{b mod 10 in {1,3,5,6,8}}.

In particular the first ten positive widths give 0,2,3,5,6,7,9,10,12,14. This is an all-order theorem proved by exact integer averaging and a bounded census of 63 named count vectors, not extrapolation of the first ten widths.

## Upper and lower in the residue classes

For a uniformly random row order, a column of weights 0/5, 1/4, 2/3 has expected minimum cost 0, 4/5, 7/5 respectively (direct enumeration of its positions, or the bridge reflection formula). Thus E_5(b)<=floor(7b/5). The full weight-two bank of ten subsets has cost 14 in EVERY row order, as does its weight-three complement bank. Concatenating copies adds exactly 14 to every cost.

For the residual widths b=1,...,9 the following boards attain the stated costs (column masks use bits 0..4):
    1: 3 -> 0
    2: 3,12 -> 2
    3: 3,5,24 -> 3
    4: 3,12,21,26 -> 5
    5: 3,3,12,20,24 -> 6
    6: 3,3,5,12,24,24 -> 7
    7: 3,5,6,9,10,20,24 -> 9
    8: 3,3,5,12,14,22,24,25 -> 10
    9: 3,5,6,9,10,12,17,18,20 -> 12

Consequently only excluding the mean upper in five residue classes remains. In each of those classes, the slack 7b/5-floor(7b/5) is at most 2/5, which is less than the 3/5 loss from a single column off the central layer. Every putative upper-attaining board therefore consists only of weight-two or weight-three columns.

## A 65-weight cubature on row orders

The following integer weights on explicitly named permutations of the five rows, totaling 65, give weighted sum 91 in EVERY central column:
    [["01234",17],["14032",4],["14302",1],["21403",4],["23401",2],["24031",5],["24103",1],["24301",1],["30421",1],["31402",4],["31420",8],["32041",1],["32401",2],["34012",2],["34021",1],["34102",1],["34120",1],["41302",1],["42031",8]]
The identity row order has weight 17, more than one fifth of the entire bank. This is an exact finite certificate (not a claim of optimal cubature weight). Relabeling applies it to any specified order pi, placing weight 17 there and reproducing the same central-layer expectation 7/5.

If all costs are at least T=floor(7b/5), let g(pi) be the integer excess. Then for any pi,

    17 g(pi) <= 65(7b/5 - T).

For b=3 or 8 mod10 the right side is 13, hence every excess is zero, contradicting the noninteger average. For b=1 or 6 mod10 the right side is 26, hence every cost is either T or T+1. This rigid binary-valued case can be reduced to a universal finite census.

## From integer swap differences to 63 count vectors

Write x_ij for counts of columns supported on the pair {i,j}, and y_ij for counts of the complements of those pairs. For row order abcde the cost equals

    2b - X_a - x_ab - x_bc - Y_e - y_ed - y_dc,

where X_a=sum_(j!=a)x_aj and similarly Y. This follows by listing the ten weight-two masks in the order: the discount from base cost 2 is the degree of the first row plus the two displayed adjacent pairs. Complement/reversal yields the y part.

Swapping a,b leaves the y part alone, so the difference of costs is plus or minus (X_a-X_b)-(x_ac-x_bc). If all costs are in two consecutive integers, every such difference belongs to {-1,0,1}. For fixed a,b let d_c=x_ac-x_bc over the other three rows. Since X_a-X_b is the sum of those three d, each pair sum d_c+d_d has absolute value <=1. Thus each d is an integer of absolute value <=1, and no two of them can have the same nonzero sign. The same argument at the other end applies to y.

Any adjacent edges of the complete five-row graph therefore have counts differing by at most 1. Any disjoint edges are joined by a bridge edge, giving difference at most 2. Subtract the minimum x count from every x entry; likewise for y. This subtraction removes a whole central layer and shifts every cost by 14 and the width by 10, preserving the residue class and the excess values. The normalized counts belong to {0,1,2}^10 with minimum 0 and the pair-sum constraints. Direct enumeration gives precisely 63 such vectors, with sum histogram {0:1,1:10,2:15,5:12,8:15,9:10}. Testing the 63^2 pairs rules out b≡1 mod5 and cost range [floor(7b/5),floor(7b/5)+1]. Therefore the upper is impossible at widths 1,6 mod10, at arbitrary width, without assuming a period from samples.

Finally for b=5 mod10 the slack is zero, so every order must give the identical cost. The same adjacent swap identity forces every d pair sum to be zero: hence all d=0, and all adjacent x edge counts equal. Connectedness gives uniform x and similarly uniform y. The width would be a multiple of ten, a contradiction.

Combining these exclusions, the expectation upper, and the residual witnesses proves the exact formula.

## Fully integer replay
```python
from itertools import permutations,combinations,product
from collections import Counter
P=list(permutations(range(5)))
pairs=list(combinations(range(5),2))
idx={p:i for i,p in enumerate(pairs)}
bank=[["01234",17],["14032",4],["14302",1],["21403",4],["23401",2],["24031",5],["24103",1],["24301",1],["30421",1],["31402",4],["31420",8],["32041",1],["32401",2],["34012",2],["34021",1],["34102",1],["34120",1],["41302",1],["42031",8]]
def cost(order,mask):
    return min(sum(((mask>>v)&1)!=(i<k) for i,v in enumerate(order)) for k in range(6))
for mask in range(32):
    if mask.bit_count() in (2,3):
        assert sum(w*cost(tuple(map(int,order)),mask) for order,w in bank)==91
assert sum(w for _,w in bank)==65 and dict(bank)['01234']==17
X=[]
for x in product(range(3),repeat=10):
    if min(x)!=0:continue
    good=True
    for a,b in pairs:
        d=[x[idx[tuple(sorted((a,c)))]]-x[idx[tuple(sorted((b,c)))]] for c in range(5) if c not in (a,b)]
        if any(abs(u+v)>1 for u,v in combinations(d,2)):good=False;break
    if good:X.append(x)
assert Counter(map(sum,X))=={0:1,1:10,2:15,5:12,8:15,9:10}
masks=[(1<<i)|(1<<j) for i,j in pairs]
C={x:[sum(n*cost(p,m) for n,m in zip(x,masks)) for p in P] for x in X}
D={x:[sum(n*cost(p,31^m) for n,m in zip(x,masks)) for p in P] for x in X}
for x in X:
  for y in X:
    b=sum(x)+sum(y)
    if b%5!=1:continue
    T=7*b//5
    assert not all(T<=a+c<=T+1 for a,c in zip(C[x],D[y]))
for b,W in enumerate([[3],[3,12],[3,5,24],[3,12,21,26],[3,3,12,20,24],[3,3,5,12,24,24],[3,5,6,9,10,20,24],[3,3,5,12,14,22,24,25],[3,5,6,9,10,12,17,18,20]],1):
    assert min(sum(cost(p,m) for m in W) for p in P)==7*b//5-int(b%10 in (1,3,5,6,8))
```

## Structural routes
* [Two normalized 24-cell shells and degree-seven cubature](https://github.com/eliottcassidy2000/math/commit/aa310457b27458ceb0919448931134feb082cdaa): positive weighted exact reads can reproduce a target average while giving one distinguished read extra mass. The present 65-weight design reproduces central-column costs, not spherical polynomials.
* [March five-vertex relative-permutation averaging](https://github.com/eliottcassidy2000/math/commit/dad92633c6bc1be6e2501a5c9802a6ad3dbc7ea0): keep the named row order and conjugate the entire observer, rather than only its scalar mean. This permits moving the 17-weight row to every named order.
* [July tiling cube half/quarter fold](https://github.com/eliottcassidy2000/math/commit/d29af70278f7e36179da471a11776ca76d6bef38): identify what disappears under a uniform-layer quotient before enumerating the residual named states. Here the removed bank is *ten* central columns and all surviving count vectors have only three possible values. No claim of equality with tournament orbit counts.
