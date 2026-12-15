# Coprime binary index: exactly the semigroups containing two generators

[Gauss's numerical-semigroup model](https://github.com/eliottcassidy2000/math/blob/22434c4a7905327f133f1870be3411780d7966d9/research/marked-smith-binary-discriminant-gap-numerical-semigroups.md) gives the genus statistic on coprime lightest-prefix binary cyclic words. The binary condition itself is exactly two semigroup membership tests, with no bound on genus.

Let 0<k<n with gcd(n,k)=1 and put l=n−k. Marked lightest-prefix words of length n and weight k are in a genus-preserving bijection with **all oversemigroups of the two-generator numerical semigroup <k,l>**. Thus the area deficit takes every integer value from 0 to (k−1)(l−1)/2. The largest deficit is unique. For each genus h the stable count from Gauss contains *all* genus-h semigroups if and only if min(k,l)≥2h. This is a one-cycle order model, not a computation of the Project 11 quotient.

## Two membership tests

In Gauss's notation the Apéry entries of a semigroup S modulo n are w_r=r+nE_r, with w_0=0, and binary increments are equivalent to w_(r+k)−w_r in {k,k−n}, with indices modulo n. If k∈S, then w_(r+k)≤w_r+k for every r by closure. Conversely at r=0 this inequality gives w_k≤k and hence k∈S. In the other direction l∈S is equivalent to w_r≤w_(r+k)+l for every r, using r+k≡−l+r in the closure test and using r=k's predecessor modulo n (equivalently r=l) for necessity. Since w_(r+k)−w_r≡k mod n, both inequalities leave exactly the two required values. And containing k and l already ensures n∈S.

For the base <k,l>, the least representatives modulo k are jl, j=0,…,k−1, since the l-multiple index is fixed modulo k and adding positive k never makes it smaller. Summing their gaps gives genus (k−1)(l−1)/2. All larger semigroups have strictly fewer gaps. Starting at the naturals including zero, remove the least positive member outside the base. It is not decomposable into smaller positive members of the current semigroup, because those would both be in the base. Thus removal preserves closure and the base, and repetition gives a chain through every genus until the base is reached.

## Sharp stable range

The usual pairing of gaps with their complement in the Frobenius number shows every genus-h semigroup contains every integer ≥2h. Conversely, for each positive m≤2h−1, the semigroup
```
{0} ∪ [floor(m/2)+1,m−1] ∪ [m+1,∞)
```
omits m, is closed, and has genus floor(m/2)+1≤h. Keep deleting its least positive member until the genus reaches h. No target gap is restored by deletion. If min(k,l)<2h, use that generator as m to obtain a genus-h semigroup excluded by the binary chart.

## All genera when one shore has size two or three

If min(k,l)=2, every semigroup containing 2 is fixed by its least odd member: 2h+1. There is exactly one word per genus h from 0 through (max(k,l)−1)/2.

If min(k,l)=3, write the other generator L=3a+r with r=1 or 2. The least representatives mod 3 are 0, 3x+1, 3y+2. The exact inequalities are x,y≥0, y≤2x, x≤2y+1, plus x≤a for r=1 or y≤a for r=2. With h=x+y these give a closed interval of permissible integers x: start with [ceil(h/3),floor((2h+1)/3)], then intersect with (−∞,a] when r=1 and [h−a,∞) when r=2. Its integer length is the exact marked count. The two triangle inequalities come from adding the least representatives of residues 1+1 and 2+2; the 1+2 test is automatically covered by the zero residue.

This replaces a density condition on the semigroup dictionary with exact generator membership, so thinner spectra can be analyzed by lower-dimensional Apéry arrays instead of enumerating cyclic words.
