# The six-name Ehrhart degree law is 0.00380864 from Eulerian

[Euler's top-coefficient identities](https://github.com/eliottcassidy2000/math/blob/10dabfca682af093c3e9903a0d441631eff13b31/research/euler-swap-ledger-ehrhart-degree-moments.md) compare the first two moments without evaluating roots. There is also a comparison of the **entire law**, obtained directly from the Ehrhart polynomial. The [six-name numerator](https://github.com/eliottcassidy2000/math/blob/9e2eefd4608ee831d6b2089959f78d9013afa945/research/shannon-permutation-swap-six-name-ehrhart-fast-todd.md), after normalization, is at total variation distance
```
18773838023320416165438747244804157610 /
4929277333381163030407892777608505835023
= 0.003808639026289638...
```
from the law of one plus the descent number of a uniform permutation of 14 names. Thus the agreement of means and variances persists at every event, with an absolute error of less than 0.003809.

## A signed expansion valid at every size

Write E(t)=sum a_j t^j, d=deg E. Let B_j(z) be the probability polynomial of one plus the descent number on j names for j≥1, and B_0(z)=1. The elementary identities `sum_(t≥0)t^j z^t=j! B_j(z)/(1−z)^(j+1)` follow by stacking words by their relative order with tie-breaking, or by induction using z d/dz; for j=0 use the geometric series. Thus
```
h*(z)/h*(1) = B_d(z) + sum_(k=1)^d ε_k (1−z)^k B_(d−k)(z),
ε_k = a_(d−k)(d−k)! / (a_d d!).
```
In particular the first correction is a discrete derivative of the Eulerian law on d−1 names, with coefficient ε_1 equal to Euler's normalized boundary coefficient. This is an exact signed decomposition, not a coupling or an asymptotic claim in d.

Since Eulerian probabilities are unimodal, the total variation norm of their signed first difference is their largest mass. (For this comparison at d=14, unimodality of B_13 can instead be checked directly by the recurrence below.) Hence
```
| TV(h*/h*(1), B_d) − |ε_1| max_j [z^j]B_(d−1)(z) |
  ≤ sum_(k=2)^d 2^(k−1) |ε_k|.
```
For six names the first term alone is 0.003808691768511461; the actual difference is only about 5.3×10^(-8). This does not prove closeness at higher sizes; it identifies precisely which signed boundary corrections would need to be bounded there.

## Short integer replay

Using the ascending h-vector H from the [six-name certificate](https://github.com/eliottcassidy2000/math/blob/9e2eefd4608ee831d6b2089959f78d9013afa945/research/shannon-permutation-swap-six-name-ehrhart-fast-todd.md), build integer Eulerian numerators B'_j=j! B_j from B'_0=[1]. For coefficient i of row j−1 add i times that coefficient to column i and (j−i) times it to column i+1 of row j (out-of-range entries are zero). Let S=sum H. Compute `sum_i |14! H_i−S B'_{14,i}|/(2·14!·S)` and reduce. To replay the first correction, extract d! a_(d−1) as `sum_i H_i sum_(u=1)^d(u−i)` by the binomial Ehrhart basis. The all-law estimate does not use real-rootedness. It is about the normalized Ehrhart numerator, not uniform ledgers, the [named mark-word law](https://github.com/eliottcassidy2000/math/blob/803f4eda7f559ab9799c02db3efa80f38068fa36/research/gilbreath-ledger-minimum-mark-word-local-bias.md), or prime adjacency.
