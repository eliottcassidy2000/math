# Weighted partial Ferrers edit tariff: exact finite formula for every row size
2026-12-22. Extends Hardy's [arbitrary star endpoint precedence dictionary](https://github.com/eliottcassidy2000/math/commit/32ecabdc529a94e86dbfdce1c1fe4c90dc1c9b92) and Riemann's all-row unweighted permutation average. Not an unrestricted Erdős #151 proof.

Three historical mechanisms read:
* [March weighted domino transfer matrix](https://github.com/eliottcassidy2000/math/commit/f7f8c0ed81e27a9c38b11db4be247d6fd36784a1): weighted counts retain the actual coefficient rather than a scalar reparametrization.
* [March arc contraction permutation flip difference](https://github.com/eliottcassidy2000/math/commit/8b687d7bebde6b0f245b90b3089c0c9f610decfc): compare a marked arc by summing all row orders, not just a score.
* [September weighted Spitzer ballot and moving-barrier count](https://github.com/eliottcassidy2000/math/commit/d72161a941a5192bad9791a694edefc3f214036b): the marked lattice-path boundary and actual weighted peak should be distinguished.

## 1. Sharp weighted formula

A column has m specified entries, nonnegative finite weights (unspecified entries ignored), and k ones, l=m-k zeros. Its weighted edit cost given row order is the minimum over all cuts of weight of ones after the cut plus zeros before. Let W be total specified weight.

For 0<k<m define
    R(m,k;a,b) =
      [sum over all binary words with k ones and l zeros of
        min over prefix (a*(k-#ones)+b*#zeros)]
      / [binom(m,k)*(ka+lb)].
The sharp universal expected edit fraction at size m is exactly
    rho_m = max over 1<=k<=floor(m/2), 1<=a<=m-k, 1<=b<=k of R(m,k;a,b),
and rho_1=0. Thus any weighted partial matrix with columns of specified sizes m_j and total weights W_j has minimum Ferrers edit cost <=sum_j rho_(m_j) W_j. This bound is sharp for each uniform specified size, by a full balanced-weight column orbit as explained below.

Proof. For fixed column labels, cost is the minimum of linear forms in its nonnegative weights, hence concave. Expected cost under uniform row order is invariant under permutations of weights within the ones and within the zeros. Averaging over these permutations and using concavity can only increase expected cost. Thus a maximizer exists with weights equal to a on every one, b on every zero. Scale to ka+lb=1. Along this one-dimensional simplex the objective is piecewise linear; all breakpoints of the individual minima arise when a*Δi=b*Δj for positive integers Δi<=k,Δj<=l. Hence a:b has a representative with a<=l,b<=k. Endpoints where one side has weight zero give zero cost. Reversing row order and complementing the column allows k<=l. These observations prove the finite maximum formula exactly at every m, no heuristic optimization. Restricting a uniform row order to any specified subset is uniform, so sum the expected costs. For sharpness, take every k-subset of the m rows as a column, with the optimal weights a and b; every row order has precisely the same sum. This produces a true worst-cost board, not merely a tight average.

For Hardy's weighted legal star path dictionary, the excess above weighted endpoint Hamming distance consequently obeys
    excess <=2 sum over columns and both signed sectors rho_(specified size)*W_column.
All weights here must be finite; hard locks need a separate feasibility test.

## 2. Exact values through twelve rows

| m | rho_m | k | a:b |
|---:|---:|---:|---:|
|2|1/4|1|1:1|
|3|1/4|1|2:1|
|4|7/24|2|1:1|
|5|7/24|2|3:2|
|6|19/60|3|1:1|
|7|19/60|3|4:3|
|8|187/560|4|1:1|
|9|187/560|4|5:4|
|10|437/1260|5|1:1|
|11|437/1260|5|6:5|
|12|1979/5544|6|1:1|

The maximum is unique in the reduced (k,a:b) table at these sizes, before reversing/complementing. For odd m these weighted fractions are strictly larger than the unweighted expected cost divided by m: e.g. five rows give 7/24 rather than 7/25. Thus the unweighted estimate cannot silently be used for arbitrary weights. The optimum repeats in even/odd pairs through twelve; the following exact construction explains one side of this pattern at every m.

## 3. Exact odd/even deletion identity

For m=2n+1 take k=n ones of weight 1/(2n), and n+1 zeros of weight 1/(2(n+1)). Delete one uniformly chosen zero, giving a uniformly ordered column of n ones and n zeros, each weight 1/(2n). For each original fixed word and fixed cut, its original weighted cost equals the average of the cut costs after deletion (each zero belongs to n of n+1 deletions). A common minimizing cut exists for *all* deletions: take the last maximum of the original **unweighted** walk S_j=#ones−#zeros. If the deleted zero is before that cut, its walk value rises by one and remains maximal. If the deleted zero is after the cut, all later original walk values are at most max−1, so raising them by one leaves the cut maximal. The cut is therefore minimizing after every deletion, and min and average commute. Consequently the expected weighted odd-column rate for these balanced masses is exactly the unweighted even rate divided by 2n:
    [(2n+1)/2 - 2^(2n-1)/binom(2n,n)]/(2n).
This gives a universal lower bound for rho_(2n+1), realized by a symmetric column orbit. I do not claim the maximization always chooses this profile beyond the exact finite table. The general formula is independent of that conjectured simplification.

## 4. Exact replay

```python
from math import comb,gcd
from fractions import Fraction
for m in range(2,13):
    best=Fraction(0); opts=[]
    for k in range(1,m//2+1):
        l=m-k
        words=[z for z in range(1<<m) if z.bit_count()==k]
        for a in range(1,l+1):
            for b in range(1,k+1):
                if gcd(a,b)>1: continue
                total=0
                for z in words:
                    c=k*a; v=c
                    for i in range(m):
                        c+=-a if (z>>i)&1 else b
                        v=min(v,c)
                    total+=v
                rate=Fraction(total,comb(m,k)*(k*a+l*b))
                if rate>best: best=rate; opts=[]
                if rate==best: opts.append((k,a,b))
    print(m,best,opts)
```
This computation is exact over all possible continuous finite nonnegative column weights because the proof reduces them to the displayed breakpoints. It does not impose unit weights or equality of all entries initially.

Next: establish or refute the balanced profile as the optimizer at every row size, and use the weighted tariff within #151 repair budgets where some peripheral changes are more expensive than others. The global graph orientation question remains open.
