# A collar histogram recovers every single-step count, but not the next read

Let F be a composition of nonnegative integer absolute-difference folds. Sample F(x) at every integer x from 0 to S, with S the companion sum as in the [linear histogram construction](https://github.com/eliottcassidy2000/math/blob/6b96c51f892c99548ede99aaabc95f25c0d630f7/research/littlewood-gilbreath-collar-linear-height-histogram.md). Adjacent samples differ by exactly one. Write h_j for occupancy at height j, a=F(0), b=F(S), and E_j for the number of crossings of the level between j and j+1, in either direction.

## Exact crossing read

The histogram and the two endpoint heights determine all ordered adjacent-pair counts. Degree accounting on the walk and signed flow give
```
E_(-1) = 0
E_j = 2 h_j - 1_(a=j) - 1_(b=j) - E_(j-1)
U_j - D_j = 1_(a<=j) - 1_(b<=j)
U_j + D_j = E_j
```
Here U and D count upward and downward crossings. This also covers the length-zero walk, where the two endpoint marks are both at its only vertex. On a run of constant h_j away from the endpoint marks, E_j repeats with period two. Thus the crossing profile has an O(w)-size piecewise-two-periodic description for w companions; the recurrence need not be expanded across the actual height range.

## Why even wheel-conditioned counts lose location

Use wall-to-exterior companions (1,3,1) and (2,2,1). The two output arrays are 121010 and 101210 on x=0,…,5. Their histograms, endpoints and hence directed adjacent-pair counts agree; input x=1 is unsafe for the first and safe for the second at threshold 1.

More strongly, choose any finite bank of wheel moduli, and multiply both sets of companions by a common positive multiple L of those moduli. The continuous piecewise-linear folds satisfy F_L(x)=L F(x/L). Partition 0,…,5L−1 into the five half-open blocks of length L, leaving the last endpoint separate. In each block a given input residue occupies the same set of fine offsets, because the start of every block is 0 modulo each chosen modulus. The output multiset within that residue depends only on the directed transition at the ends of the coarse block. The directed transition counts match, so the full residue-conditioned height histograms agree for **every residue of every chosen wheel modulus**. The same input x=L still gives 2L versus 0, opposite answers at threshold 1. Dilation changes the synthetic collar; this is not a claim about dilating primes.

A positive-leaf example with safe earlier wall history uses half-height words (1,1,2,5,2,2) and (1,2,4,3,6,1). In each, all earlier first-column values are binary. Their terminal maps are 1010121010 and 1210101010 on 0,…,9. At x=1 they give 0 and 2. The same dilation argument applies to the terminal transfer profiles of these examples, but scaling the leaves would no longer preserve the earlier binary wall history.

## Genuine consecutive-prime example for the histogram obstruction

Two consecutive-prime windows are (313,317,331,337,347) and (401,409,419,421,431). Their first three half-gaps give companions (1,4,3) and (3,4,1). Both have endpoint heights 0,0 and the same height histogram (3,3,2,1). The last half-gap in both windows is exactly **5**. It folds to **1** in the first case and **3** in the second. This comparison is about a terminal grafted read; neither window has the required earlier binary history, and neither is a failure at the prime-2 wall.

```python
from collections import Counter
from math import isqrt
def diff(W): return [abs(y-x) for x,y in zip(W,W[1:])]
def transfers(W):
    c=[]
    while W:
        c.append(W[-1]); W=diff(W)
    def f(x):
        for v in c: x=abs(x-v)
        return x
    return [f(x) for x in range(1+sum(c))]
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
rows=[]
for P in [(313,317,331,337,347),(401,409,419,421,431)]:
    assert tuple(n for n in range(P[0],1+P[-1]) if prime(n))==P
    W=[(b-a)//2 for a,b in zip(P,P[1:])]
    assert W[-1]==5
    rows.append(transfers(W[:-1]))
assert Counter(rows[0])==Counter(rows[1])=={0:3,1:3,2:2,3:1}
assert [R[5] for R in rows]==[1,3]
```
