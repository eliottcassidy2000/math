# Adjacent deletion at 31 and 47, and a marked CRT rounding mean

In the fixed 24-tile affine pattern put A=672, B=275 and measure shorter sides in units of 24. Write Au-Bv=±d. The [two-deletion law](https://github.com/eliottcassidy2000/math/blob/659f81e75d0c653e77940661b19f1e9e4d9b0ed3/research/mondrian-prime-frontier-two-deletion-rounding-law.md) finds two separated deletions at p=29 and rules out adjacency above 275 for d=1. Applying the [unmarked CRT separation](https://github.com/eliottcassidy2000/math/blob/d159926b765db6fbe729b25f6266506ed5a0427c/research/mondrian-24-two-sided-rounding-gap-uniform-crt-law.md) before and after the valuation mark yields the exact classification.

Let p>24 be prime, T=ABp, L=pT, and p∤d so v is automatically a p-unit when p|u. The weaker progression p|u has two short-side marks in each interval of length T, with directed separation g and complementary gap h=T-g. The two deleted marks for p²|u have directed separation D in [0,L), exactly
```
D ≡ d (mod A p²),     D ≡ −d (mod B).
```
Indeed the shorter side is Bv on the positive line and Au on the negative. On the positive line Bv is −d mod Ap² and zero mod B, whereas on the negative line Au is zero mod Ap² and −d mod B. Hence g = D mod T, and p∤g implies 0<g<T. They are adjacent exactly for D=g or D=(p−1)T+g. The first case joins h,g,h into one 2h+g gap; the last joins g,h,g into one 2g+h gap. Otherwise each deletion makes a distinct gap T.

At d=1 set D=1+A p² t, 0<=t<B. The congruence for t is (A p²)t≡−2 mod B. The two inequalities D<T or D>L−T give adjacency and for p>B neither is possible because t≠0 and t≤B−1. Checking primes 29 through 271 gives only **p=31 and p=47**, with t=269 and t=1 respectively. These are exceptions for d=1, not for all signed gaps.

The d=1 prime census independently agrees with [Ramanujan's classification](https://github.com/eliottcassidy2000/math/blob/a12483d28966664198a1f4176a4769902a94826a/research/ramanujan-mondrian-gap-one-adjacent-prime-deletions.md) and [Weil's all-depth analysis](https://github.com/eliottcassidy2000/math/blob/6269caf335ecdf4a33e344b4e8b5e81314f2bc9a/research/mondrian-valuation-deletion-adjacency-all-primes-and-depths.md). The new pooled statistic below does not require d=1.

## Pooling over marked absolute gaps

If d runs uniformly through a full residue period mod L subject to p∤d, the CRT sign map is bijective on the same set, and conditional on g the p lifts D=g+jT, j=0,...,p−1 are exactly uniform. Thus adjacency has probability **2/p**, with each of the two merged-arc types having probability 1/p. This statement averages across fixed-gap families, not across the best-aspect choice.

The mean short-side loss at one fixed mark pattern is the sum of squared cyclic gaps divided by 2L. The unmarked-in-the-second-digit mean (p|u) at g is (g²+h²)/(2T). Separated deletions add 4gh to the sum of squares. Adjacent deletions add that and, in their two types, another 2h² or 2g². Averaging the increase at fixed g gives
```
[2gh + (g²+h²)/p] / (pT).
```
Across uniform g mod T with p∤g, the ordinary cubic finite sums give E[gh]=(T²+p)/6 and E[g²+h²]=(2T²−p)/3, subtracting the multiples of p. The mean increase is therefore exactly
```
(T²+p)/(3pT) + (2T²−p)/(3p²T).
```
The baseline mean is (2T²−p)/(6T). These formulas also hold at exact horizontal valuation e>=1 by taking T=ABp^e and L=pT. The weaker mark is p^e|u, the two deleted residues satisfy the CRT congruences with Ap^(e+1), and the p lifts of each weak residue remain uniform. This weights each gap family equally and the real shorter-side phase uniformly within its period. Finite shape exclusions do not affect these eventual periodic means.

## Replay for the only-adjacent-primes assertion

```python
from math import isqrt
ans = []
for p in range(25,276):
    if any(p%q==0 for q in range(2,isqrt(p)+1)):
        continue
    T = 184800*p
    t = (-2*pow(672*p*p,-1,275))%275
    D = 1+672*p*p*t
    if D<T or D>(p-1)*T:
        ans.append((p,t))
assert ans == [(31,269),(47,1)]
```

## Archive transfer ledger

The [residue-tree distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) between floor and extra digit appears here literally as a projection from a p-sheeted bank; it does not make the two deletions independent. The [older signed gap autocorrelation calculation](https://github.com/eliottcassidy2000/math/commit/be287fd85b71eb3205b7bed19855c1804751f9f6) is the same warning about density: spacing matters to the mean and maximum. The [October named square-sum ports](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/square_sum_ports_20261023/README.md) suggest retaining roles before merging adjacent pieces; the shared proof operation is local splicing, not an implication about Hamiltonicity.
