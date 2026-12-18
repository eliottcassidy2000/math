# Packed logarithmic gaps give 39.4 trillion high odd sites at every Collatz period

**Conclusion on [Banthia's stated trajectory inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md):** every nontrivial positive Collatz cycle has more than **39,400,000,000,000** distinct odd sites at least twice its minimum. There is **no upper cutoff on the period** here. This is a shape bound, not a cycle exclusion independent of shape. The earlier [41.405 trillion check on 447 explicit periods](collatz-banthia-dyadic-gap-convex-budget-447-periods.md) is stronger on that finite list.

## Logarithmic packing of the gap chains

Let m be the minimum, k the number of odd sites, s the number at least 2m and e the number of exits from the band [m,2m). Let g=k−s−1 be the number of consecutive in-band gaps. Use [Kaczynski's ordered gap graph](collatz-ordered-gap-graph-dyadic-band-exclusion.md): g decomposes into r≤3e+1 chains, including singletons. The good successor is injective, and a gap is multiplied by 3/2^a at every good edge. Recall the three budgets: ≤2e gaps touch exiting sources, ≤e are spoiled by an intervening entry, and ≤1 straddles the two monotone branches.

For an adjacent pair x<y that proceeds on one branch, the normalized gap y/x−1 shrinks exactly:
```
(T(y)/T(x)−1)/(y/x−1) = 3x/(3x+1).
```
For a chain of ℓ gaps, the last difference is a positive multiple of 2·3^(ℓ−1). Therefore its last log-width log(y/x) is >3^(ℓ−1)/m, using log(y/x)≥(y−x)/y and y<2m. Every earlier member has at least that log-width. All the consecutive log-widths telescope, with total <log 2. Convexity of ℓ↦ℓ·3^(ℓ−1) now gives
```
g · 3^(g/r−1) < m log 2 .
```
This is more than paying for just the terminal gap: the entire chain spends that normalized scale budget. The factor g is crucial, as it cancels the factor k in the global product estimate when most sites stay in the band.

## The two overlapping rational windows and the unbounded tail

Let h be the total halvings, Λ=h log 2−k log 3>0. The exact cycle product yields Λ≤k/(3m), and h≤2k since m>1. Banthia gives k≥K=4,300,088,629,776,831 on the stated inputs. Assume for contradiction s≤S=39,400,000,000,000. Then g>(99/100)k, so
```
3^(g/r−1) < (100 log 2)/(297 Λ).
```

For a reduced P/Q with Q>k and |P log 2−Q log 3|<δ, the nonzero integer Qh−Pk gives QΛ≥log 2−kδ. Two rationals suffice for the finite ranges:

| Range upper endpoint | P | Q | δ strictly bounds error | packing cutoff |
|---:|---:|---:|---:|---:|
| 10^16 | 206745572560704147 | 130441933147714940 | 18·10^−19 | g/r<36 |
| 10^19 | 36143248623210700400 | 22803850947114245497 | 2·10^−20 | g/r<41 |

In the first row, QΛ>.672 using log 2>.69. Thus the right side of the packing inequality is <.36Q<3^35. In the second QΛ>.49, giving <.5Q<3^40. In the first region k<109S+37<K. In the second (10^16<k≤10^19), k<124S+42<10^16.

For k>10^19 use [Michel Laurent, Corollary 2 and Table 1 (m=30 in his notation)](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/133/4/82485/linear-forms-in-two-logarithms-and-interpolation-determinants-ii). Take α₁=3, α₂=2, coefficient magnitudes k,h, degree 1, log A₁=log 3, log A₂=1, so b'=k+h/log 3<3k. It gives Λ≥exp(−20(log(3k)+1)²), rounding 17.9 log 3 upward and absorbing the max inputs. Thus g/r<F(k)=1+20(log(3k)+1)². Because F(k)/k decreases on this range and F(10^19)<42321, this forces
```
1 < (S+1)/10^19 + (3S+1)·42321/10^19 < 1,
```
a contradiction. The argument covers all three ranges and does not enumerate candidate periods.

### Exact rational certificate for the two small windows

For log 2 and log 3 use the series 2 Σ z^(2j+1)/(2j+1), with z=1/3 and 1/2 respectively. Multiply the first 110 terms by 10^60 and sum their lower integer floors. Adding 111 to the result is a strict upper endpoint at this scale: the rounding losses are <110 and the geometric tail is <1. Multiplying resulting endpoints by P and Q certifies the displayed errors. The coprimalities and power comparisons are elementary integers. Reproducible Python:
```python
from math import gcd
D=10**60
def bounds(b):
    v=sum(2*D//((2*j+1)*b**(2*j+1)) for j in range(110))
    return v,v+111
l2,u2=bounds(3)
l3,u3=bounds(2)
for p,q,e,n in [(206745572560704147,130441933147714940,18,19),
                (36143248623210700400,22803850947114245497,2,20)]:
    assert gcd(p,q)==1
    assert -e*D//10**n < p*l2-q*u3 <= p*u2-q*l3 < e*D//10**n
assert 36*130441933147714940 < 100*3**35
assert 22803850947114245497 < 2*3**40
```

## Transfer dictionary

* [Signed shell sidecar](https://github.com/eliottcassidy2000/abstract-structures/blob/82d4b374c0b51cec5320afb7b6bba550c5b664a7/abstract-concepts/odd-reflection-signed-edges-nested-node-shells-and-gram-bits.md): retain the intervals instead of the collapsed second moments. Here the ordered comparison gives adjacent windows whose total log-width telescopes, while the valuation mark survives each successor.
* [Odd-square triangle charts](../05-knowledge/results/odd_square_20260921_triangles.md): absolute height and scale-normalized shape are different observables on the same object. The corresponding exact normalized coordinate in a gap chain is y/x, not y−x.
* [Pell phase clock](https://github.com/eliottcassidy2000/math/commit/68b88ebc504e7328ab3f78e8b1446e05c49c2983): rational comparisons give certified windows but not the unbounded tail. Here finite log brackets and Laurent play separate roles, so extending the covered lengths does not silently extrapolate a finite clock.
