# Uniform dyadic escape fractions without a list of candidate periods

For any nontrivial positive cycle of the accelerated odd map, write k for its number of odd sites, m for its minimum, and s for the number at or above 2m. The following necessary bounds hold on complete ranges of periods, not just on the 447 periods in one published candidate list:

| Period horizon K | Necessary inequality if k≤K |
|---:|---:|
| 10^16 | s≥floor(k/119) |
| 10^20 | s≥floor(k/140) |
| 10^50 | s≥floor(k/332) |
| 10^100 | s≥floor(k/650) |

There is no assumption on the frequency of branches. This extends the method of the [ordered-gap graph](https://github.com/eliottcassidy2000/math/blob/35ea5ed9f011535640032cead5f6d21c355ccb27/research/collatz-ordered-gap-graph-dyadic-band-exclusion.md) and [shared band budget for the 447 listed periods](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md). No period list, trajectory cutoff, or logarithmic-form theorem is an input here.

## 1. One rational witness per horizon

Put α=log(3)/log(2). Suppose gcd(a,b)=1, b>2K, and |α−a/b|<1/(2bK). For every positive k≤K and integer h, |h−ka/b|≥1/b because k<b, so |h−kα|>1/(2b). On a positive cycle with total halving count h, telescoping its step ratios gives

`0 < (h−kα)log 2 = Σ_x log(1+1/(3x)) ≤ k/(3m).`

Therefore m < 2bk/(3log 2) < bk. The last inequality is valid since log 2>2/3, already from the positive second term of its atanh series. The rational witnesses below are certified directly by bounded integer arithmetic, not an assumption that arbitrary h belongs to a prescribed catalogue.

## 2. Spend the width only once

The [gap successor proof](https://github.com/eliottcassidy2000/math/blob/35ea5ed9f011535640032cead5f6d21c355ccb27/research/collatz-ordered-gap-graph-dyadic-band-exclusion.md) partitions all L=k−s−1 successive gaps of the lowest band into r≤3s+1 paths. Along each same-branch step the 3-adic valuation rises by one, and the differences are even. Thus a path of ℓ gaps contributes at least 2∑_(i<ℓ)3^i=3^ℓ−1. Those paths use disjoint gaps in one interval of width m, so the sum of these costs is <m<bk.

For any chosen integer J≥2 put A=2·3^(J−1), B=(2J−3)·3^(J−1)+1. The previous secant slope of the convex integer sequence 3^ℓ−1 at ℓ=J gives 3^ℓ−1≥Aℓ−B for every positive integer ℓ. Hence

`bk > A(k−s−1) − B(3s+1),`
`s > ((A−b)k−A−B)/(A+3B).`

If (A−b)D≥A+3B and A+B≤A+3B, this gives s>k/D−1, so the integer s is at least floor(k/D). Distinctness is important: summing capacities for separate banks would not provide this estimate, since all here are gaps of the **same** ranked vertices. This is the same retain-the-shared-carrier principle as the archive's [square-sum ownership transport](https://github.com/eliottcassidy2000/math/blob/71ca6cd1b4d13bfc39f73a2f42e4e9bf79850f2f/research/square-sum-345-ownership-repair-eleven-translation.md), where the labels are kept and edges are transferred within one board.

## 3. Integer replay

In the series for log((q+1)/(q−1)) each of the first 500 scaled terms is rounded downward, with total rounding loss <500. The omitted tail is less than one scaled unit for q=2 or 3, by the geometric bound with ratio 1/q². The series at q=3 gives log 2, and at q=2 gives log 3.

```python
from math import gcd
S = 10**250
def low(q):
    return sum((2*S)//((2*j+1)*q**(2*j+1)) for j in range(500))
l2,l3=low(3),low(2)
for power,a,b,J,D in [
    (16, 206745572560704147, 130441933147714940, 40, 119),
    (20, 325919355854421968365, 205632218873398596256, 47, 140),
    (50, 454188073539798867426741988639707958628606188475015, 286560769313560287561459075090682347932648071786258, 111, 332),
    (100, 100503145492375000798721301105204469272055612770110310199489733016535938908007507750788779148681720787, 63410424818660492580825542274682247263205981867410584037516082787822549765875074521441459392200135171, 217, 650),
]:
    K=10**power
    assert gcd(a,b)==1 and b>2*K
    err=abs(b*l3-a*l2)+501*(b+a)
    assert 2*K*err < l2
    X=3**(J-1)
    A,B=2*X,(2*J-3)*X+1
    assert (A-b)*D>=A+3*B and A+B<=A+3*B
```

For example, at k≤10^20 the bound is at least about 0.71% of all sites. If one also uses the [external period floor](https://github.com/anotb/collatz-density/blob/main/cycles/README.md) quoted in the ordered-gap proof, then throughout that range the absolute lower bound exceeds 30 trillion sites. That arithmetic floor is optional and separate from the uniform fraction proof. The range bounds concern cycle shape, not existence, divergence, or convergence.
