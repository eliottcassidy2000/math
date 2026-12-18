# A sharp joint height collar for exactly two moved Collatz marks

Write the signed odd map as (3x+s)/2^a, s in {+1,-1}, with the exact positive valuation a. Compare two length-r odd trajectories, all sites at least 3, having the same total halving count, same terminal, and exactly two unequal cumulative halving counts (the marks after steps i<j). The collar is the ratio of the largest to the smallest site across both paths, including both starts and the terminal.

**Plus rail:** the infimum is 32/3 and is not attained. **Minus rail:** the minimum is 307/29 and is attained. In particular, the two-mark rival cannot fit even in [m,4m), unlike some rival shapes with a different marked record. This is a local merge screen, not a cycle exclusion.

The [two-mark gap note](https://github.com/eliottcassidy2000/abstract-structures/blob/ef776dbb8c6131c7d08704dc87996312bc1876ba/abstract-concepts/collatz-two-adjacent-seams-collar-and-index-check.md) optimizes starting separation and leaves joint band membership open. The [signed collar compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/e8785705eb31668f0acfb5b5fb56b0c7cbeefb10/concepts/same-address-descent/signed-finite-tree-collar-compiler.md) compares all vertex heights, not just their labels at the ends. Combining these gives a sharp height exclusion.

## Reduction

A collar at most 32/3 forces every exponent <=5, since 2^a=(3x+s)/y <= (3+1/3)(32/3)<64. In the backward affine numerator the moved marks carry powers of 3 separated by k=j-i. At the later mark the difference is a unit power of 2 times 2^e-1, where e>0 is the difference of the cumulative counts there. Thus 3^k divides 2^e-1. The next mark agrees, so the exponents in that next step differ by e and e<=4. The order of 2 mod 9 is 6; consequently k=1.

Cut just before the first changed exponent and just after the exponent following the second moved mark. That is a three-step block; its two outputs agree by reversing the common suffix from the common terminal. Its forward words are (a,b,c),(d,e,f), ordered so a<d, with equal sum, a+b != d+e and 1<=a,b,c,d,e,f<=5. The block satisfies the original collar upper bound. Backward from odd target y each vertex is an affine function of y. Thus to rule out a candidate collar it suffices to intersect exact linear inequalities, then check the actual odd integral residue class.

## Exact replay

```python
from fractions import Fraction as Q
from itertools import product
from math import ceil

hits=[]
for a,b,c,d,e in product(range(1,6), repeat=5):
    f=a+b+c-d-e
    if not (a<d and 1<=f<=5 and a+b!=d+e):
        continue
    if (3*(2**a-2**d) + 2**(a+b)-2**(d+e)) % 27:
        continue
    for s in (1,-1):
        forms=[(27,0)]                 # (p*y+q)/27
        for w in ((a,b,c),(d,e,f)):
            p,q=27,0
            for j in reversed(w):
                p,q=p*2**j//3,(q*2**j-27*s)//3
                forms.append((p,q))
        lo,hi=Q(3),None
        for p,q in forms:
            lo=max(lo,Q(81-q,p))
            for r,t in forms:
                k,v=3*p-32*r,32*t-3*q
                if k<0: lo=max(lo,Q(v,k))
                if k>0: hi=Q(v,k) if hi is None else min(hi,Q(v,k))
                if k==0 and v<0: hi=Q(0)
        for y in range(ceil(lo),ceil(lo)+54):
            if (hi is None or y<=hi) and y%2 and all((p*y+q)%27==0 for p,q in forms):
                hits.append((s,(a,b,c),(d,e,f),y,hi))
assert hits==[(-1,(1,3,3),(2,4,1),43,None)]
```

Every displayed integer predecessor is odd since it is computed by the signed inverse recurrence with a positive exponent. The 54 consecutive integers test all residue classes, so there is no height cutoff in the replay.

## Attainment and the sign

For the surviving words use v for the site after step 2 on the (2,4,1) branch. The other step-2 site is 4v+s, and its step-1 predecessor is (32v+7s)/3. For the minus rail v=29 mod 36 with v>=29; substituting shows the minimum and maximum are v and (32v-7)/3. The ratio increases with v. At v=29 the paths are 205 -> 307 -> 115 -> 43 and 207 -> 155 -> 29 -> 43. The local result bounds every longer two-mark merge because its local collar is bounded above by its total collar.

The same two words realize arbitrarily large plus merges by taking y congruent to -43 mod 54; their limit is 32/3, approached from above. The exact replay excludes a plus merge at or below 32/3, even allowing longer paths. The signed carry term, not a different congruence order, decides which side of the limiting width is attainable.

Next compare with [pooled two-band transfer](https://github.com/eliottcassidy2000/math/blob/b49bbbbab7819d4ce4f521933b54032747290cfd/research/collatz-two-band-phase-transfer-sharp-chart-growth.md): two candidate words in its width-four chart cannot merge with precisely two altered marks at fixed depth and halving total. Three or more altered marks are not tested by this argument.
