# The dual Gray law for Rule 126: offset intersections and all column moments

[Euclid's Gray incidence theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/603a717653fda3b7094240b412af54d52f682d7d/abstract-concepts/rule126-joint-live-columns-gray-incidence.md) counts time offsets shared by a chosen set of columns. Its dual counts columns shared by a chosen set of time offsets and gives a small transfer matrix for **spatial** moments, complementary to the [Pascal time margin](https://github.com/eliottcassidy2000/math/blob/6a7178df851dde9cfe1102a85e9a227a5e03ef0b/research/littlewood-rule126-dyadic-live-measure-stern-pascal-duality.md) and the [adjacent-column overlap law](https://github.com/eliottcassidy2000/math/blob/7bbc8dfbee9994b57b74a24e91c09171ec976141/research/rule126-adjacent-column-overlap-stern-exact.md). This is the public single-seed Rule 126 control, not the Rule 30 center.

In the aligned first 2^k columns with a sufficiently large dyadic time block, all offsets d lie in 0≤d<2^k. For each position j where d_j=1 the offset imposes the spatial Gray bit g_j=1 XOR d_(j+1), with upper boundary d_k=0. Therefore a set of offsets is **compatible** precisely when, at every position j, all offsets with d_j=1 agree on the next higher bit. If compatible, the number of common live columns is 2^(k−popcount(OR of the offsets)); otherwise it is zero. This is just intersection of coordinate subcubes, not independence of time slices.

Let B(x)=Stern(x)+Stern(x+1) be the number of live offsets in column x. For every integer q≥1, let T_q be the (q+1)×(q+1) matrix indexed by 0≤j,h≤q with
```
(T_q)[j,h] = binom(j,h) + binom(q−j,h).
```
An out-of-range binomial is zero. Then the exact spatial moment is
```
Σ_{0≤x<2^k} B(x)^q = (T_q^k · 1)[0].
```
To prove it, count ordered q-tuples of live offsets with repetitions in each column. Read their bits downward. If the higher bits have weight j, the offsets whose next bits equal 1 must all lie in the higher-one class or all lie in the higher-zero class, by compatibility. For h>0 this gives the two disjoint binomial choices and forces the spatial Gray bit. For h=0 the same empty choice leaves the spatial bit free, which supplies precisely the factor two in the matrix entry. The initial higher weight is zero, and at the bottom any resulting weight is allowed. Thus the state needs only the number of higher bits equal to 1, not the full set of offsets.

For q=2, lumping higher bits into equal and unequal yields
```
T = [[3,2],[2,2]],   M_0=1, M_1=5, M_(k+2)=5 M_(k+1)−2 M_k.
```
The first spatial second moments are 1,5,23,105,479. The leading growth rate is (5+√17)/2, different from the time-margin second-moment rate 5. For q=1 this recovers 3^k. The larger collection of Gray-induced spatial constraints is exactly what the one-point Pascal time margin forgets.
