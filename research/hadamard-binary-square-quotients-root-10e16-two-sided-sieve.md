# Binary-decimal square quotients: exact paired-prefix sieve through root 10^16

2026-12-22. Extend [Shannon's trillion-root theorem](https://github.com/eliottcassidy2000/math/commit/47cdc90050f267ad6d5d9b7f9bd224fb7d883e56) by four orders of magnitude in the root using stronger simultaneous low-prefix and high-mantissa constraints.

**Finite theorem.** If positive integers A,B have only decimal digits 0,1 and B=n² A for an integer 2<=n<=10^16, then n is a decade power. No bound on the lengths of A,B. All computations below are exact integer filters and exhaustive reverse reachability. No claim is made about roots beyond this cutoff.

## 1. A low-prefix bank, not merely two units digits

Strip all decade factors from n. Then n^2 is not divisible by ten. Removing the common trailing zeros of A and B forces both units to equal 1 and n to end in 1 or 9. Define U_d={positive binary decimal unit words of at most d places}, and
R_d={b a^{-1} mod 10^d: a,b in U_d}.
The inverse is always defined. Any admissible normalized n satisfies n² mod 10^d in R_d for EVERY d. Build the root residue bank C_d from C_{d−1} by ten exact lifts; iteratively discarding any root whose square is not in R_d preserves every possible integer root.

Counts |R_d| for d=1..11:
1,3,9,31,105,377,1385,5193,19643,75719,292805.
Counts |C_d|:
2,4,8,24,88,360,1400,5496,21192,84648,332168.

In particular n²=1 mod1000 is already necessary. More generally, if j=v10(n²−1), comparison of the first differing low digit of A and B forces v2(n²−1)=v5(n²−1)=j and (n²−1)/10^j=±1 mod10. This gives an all-root obstruction, independent of the exhaustive cutoff.

## 2. Couple the low bank to the high mantissa before descending

Use Shannon's exact high mantissa interval: for exponent difference L and binary mantle prefix integers p,q,
ceil(10^L·9q/(9p+1)) <= n² <= floor(10^L·(9q+1)/(9p)).
Take exact integer square-root bounds. Instead of descending to a small ordinary integer interval, use a sorted residue rank oracle for C_d to count the allowed roots in the interval. If there are none, prune immediately. If there are at most 12, enumerate only those roots; else refine both mantissas by one bit. Keep exact common endpoints and deduplicate. L runs from zero through twice the base-ten root exponent.

Results:
- Root 10^14, d=8: 179081 prefix nodes, 121461 nonempty terminal nodes, 210885 distinct normalized candidates. Reverse searches visited 8992613 states, max 16383, no positive return.
- Root 10^15, d=10: 230599 nodes, 158712 nonempty terminal nodes, 282639 candidates. Reverse searches visited 17366335 states, max 32767, no positive return.
- Root 10^16, d=11: 524453 nodes, 357920 nonempty terminal nodes, 617863 candidates. Reverse searches visited 44531730 states, max 65535, no positive return.

Despite a 10000-fold root-range increase, the final root bank is only about 1.27 times the earlier trillion-root candidate count. This is a genuine two-sided marked precision tradeoff, rather than a larger brute-force scan.

## 3. Reverse carry graph and sharp all-nines tree

Use the marked finite-packet recurrence c -> 10c-m u+v, m=n², with u,v binary, c integer in [0,floor(m/9)]. The only nonzero possible predecessor of terminal zero is (m-1)/10, because m ends in 1. Reverse from this state. At state s, the only possible predecessor states are:
- s ending 0: s/10 and (s+m−1)/10;
- s ending 1: (s−1)/10;
- s ending 9: (s+m)/10;
- any other units digit: no predecessor.
Retain only those in the carry interval. A finite nonempty packet requires reaching zero. The searches exhaust their reachable sets, with no time/state cutoff.

The maximum search size at each of the three bounds above is attained by n=10^e−1 (all nines), and is 2^e−1. This numerical echo has a direct explanation. More generally if m>1 ends in 1, j=v10(m−1), and the first nonzero digit of m−1 is not 1 or 9, then the entire reverse search is a complete binary tree of depth j−1, with exactly 2^j−1 states. After k predecessor levels the states are (m−1)A/10^(k+1), A a binary word of length at most k+1 ending in 1. Until k=j−1 these states end in zero, hence both reverse branches exist; at k=j−1 they have the forbidden units digit (m−1)/10^j mod10. They all lie inside the carry bound since A<10^(k+1)/9. Different levels have different trailing-zero valuations, so no merges. In particular n=10^e±1 has m−1=10^e(10^e±2), so the reverse tree freezes after exactly e levels (for e>=1 and n>1). This proves an unbounded all-nines/almost-decade subfamily without computation.

## 4. Reproducible integer-only replay for 10^16

```python
from bisect import bisect_right
from math import isqrt
BOUND=10**16; D=11
roots=[1,9];mod=10
for d in range(2,D+1):
    newmod=mod*10
    units=[1]
    for j in range(1,d):
        units += [x+10**j for x in units]
    ratios={b*pow(a,-1,newmod)%newmod for a in units for b in units}
    roots=[r+j*mod for r in roots for j in range(10)
           if (r+j*mod)**2%newmod in ratios]
    mod=newmod
assert len(roots)==332168
roots.sort()
def rank(x):
    if x<0:return 0
    q,r=divmod(x,mod)
    return q*len(roots)+bisect_right(roots,r)
def select(i):
    q,r=divmod(i,len(roots))
    return q*mod+roots[r]
candidates=set();nodes=leaves=0
for L in range(33):
    scale=10**L; stack=[(1,1)]
    while stack:
        p,q=stack.pop();nodes+=1
        den=9*p+1
        low=(scale*9*q+den-1)//den
        high=scale*(9*q+1)//(9*p)
        if low>high:continue
        lo=isqrt(low);lo+=lo*lo<low
        hi=min(BOUND,isqrt(high));lo=max(2,lo)
        if lo>hi:continue
        i,j=rank(lo-1),rank(hi)
        if i==j:continue
        if j-i<=12:
            leaves+=1;candidates.update(select(t) for t in range(i,j))
        else:
            stack.extend((10*p+u,10*q+v) for u in (0,1) for v in (0,1))
assert (nodes,leaves,len(candidates))==(524453,357920,617863)
def reverse(m):
    hi=m//9; start=(m-1)//10
    assert m%10==1 and 0<start<=hi
    seen={start};q=[start]
    for s in q:
        d=s%10
        if d==0: pred=(s//10,(s+m-1)//10)
        elif d==1:pred=((s-1)//10,)
        elif d==9:pred=((s+m)//10,)
        else:pred=()
        for t in pred:
            if t==0:return True,len(seen)
            if t<=hi and t not in seen:
                seen.add(t);q.append(t)
    return False,len(seen)
total=maximum=0
for n in candidates:
    found,size=reverse(n*n)
    assert not found
    total+=size;maximum=max(maximum,size)
assert (total,maximum)==(44531730,65535)
```

The calculation was executed in an independent BigInt implementation; the displayed Python is an equivalent exact replay. The largest root in the range excluded by its all-nines reverse tree is 9,999,999,999,999,999.

Archive crossovers: [reverse Smith digits](https://github.com/eliottcassidy2000/math/commit/758d6539f03f9ccb3e731274795edf0f16d72c4a) motivates retaining all low-prefix alternatives, [Pell prefix rational phases](https://github.com/eliottcassidy2000/math/commit/bdbffd8cc6bc139cfe0bb06be6623e5887e13463) supplies exact upper/lower rational mantissa bounds, and [binary-anchor CRT cycle collisions](https://github.com/eliottcassidy2000/math/commit/696cbba6df68889178314ce986ba7f3a845c46b0) keeps the local marked residue during high-side refinement. The unbounded tree identity also echoes the prior 2^k marked tournament fibers, now because both predecessor arcs are genuinely feasible before the first nonzero carry digit prohibits both.

Through the earlier long-zero finite-packet criterion this excludes preservation by n² for any nonconstant eventual 6/7 tape with arbitrarily long 6 runs, in the stated range, including the actual prime half-gap carrier. This is not a proof that pi has long zero runs in the binary register, nor the all-root square-quotient conjecture.
