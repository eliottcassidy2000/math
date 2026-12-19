# Adjacent-column overlap for the Rule 126 domino control

[Nemenyi's fixed-column Stern count](https://github.com/eliottcassidy2000/math/blob/2cabe41cf4b32fcfbd30a2248c262decc8a2cc26/research/rule126-dyadic-live-column-stern-brocot-count.md) and [Hardy's fixed-column formula](https://github.com/eliottcassidy2000/math/blob/d95f903cfe5f70395b598437d860a3cc3837baaf/research/hardy-rule126-stern-hyperbinary-fixed-column-counts.md) give the number of live rows separately in each column. Here is the joint statistic. This is the public fixed seed of Rule 126 and does not describe the Rule 30 center.

Write L(x) for the live offsets measured backward from the last row of a sufficiently long dyadic block at column x≥0. Use Stern's sequence s(0)=0,s(1)=1, s(2k)=s(k), s(2k+1)=s(k)+s(k+1); let B(k)=s(k)+s(k+1). Put I(x)=|L(x)∩L(x+1)| and D(x)=|L(x)△L(x+1)|. Then
```
I(2k)=B(k);        I(2k+1)=I(k)+s(k+1).
D(2k)=B(k);        D(2k+1)=D(k).
```
Thus D(x)=B(floor(x/2^(r+1))) where r is the number of trailing 1s of x, and
```
Σ_{0≤x<2^m} D(x) = (3^m+1)/2,
Σ_{0≤x<2^m} I(x) = (3^(m+1)+2m+1)/4.
```
The count compares columns simultaneously rather than multiplying their marginal densities.

### Proof

By the [domino factorization](https://github.com/eliottcassidy2000/math/blob/4f89d723af2c0f4973e2b7d87806725ab80c0/research/rule126-domino-pascal-exact-single-seed-and-fixed-columns.md), an offset d lies in L(x) exactly if 0≤d≤x and d & floor((x−d)/2)=0. On splitting d into 2e and 2e+1:
- L(2k) has even part 2L(k). Its odd part consists of 2e+1 for e∈L(k−1), e≡k−1 mod 2 (empty for k=0).
- L(2k+1) has even part 2L(k). Its odd part consists of 2e+1 for e∈L(k), e≡k mod 2.
- L(2k+2) has even part 2L(k+1) and exactly the same odd part as L(2k+1).

In L(k), the number of e with parity k is s(k+1), the count of the hyperbinary representations of k: write k=e+2r with disjoint binary support for e,r. This recovers the overlap recurrence. For even x the odd parts are disjoint, of total size s(k)+s(k+1); for odd x they are identical. This gives the symmetric-difference recurrence. Summing it over dyadic ranges adds Σ_{k<2^(m−1)}B(k)=3^(m−1), using the Stern row total, with initial D(0)=1. The intersection sum follows from 2I(x)=B(x)+B(x+1)−D(x), B(0)=1 and B(2^m)=m+2.

The [Gilbreath staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) likewise distinguishes the retained address from the survival mark. Here the distinction is visible at toggle boundaries: for odd starting columns the odd-offset read contributes no disagreement whatsoever.
