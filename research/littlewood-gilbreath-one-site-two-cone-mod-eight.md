# One moved prime: two Pascal cones determine the mod-eight response inside a dyadic chamber

The [dyadic mod-four signed-fold ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/37212876001f7d35327ccdfaada389443fe759ff/abstract-concepts/gilbreath-dyadic-mod-four-odd-fold-sierpinski-ledger.md) is a statement across comparison chambers. The [mod-eight extension](https://github.com/eliottcassidy2000/abstract-structures/blob/fe31ade3c13c92a8c1bf2d898956c8394483bbe4/abstract-concepts/gilbreath-dyadic-mod-eight-two-lucas-layers.md) reads more of the entire cone. If the two lists share a comparison chamber and only **one interior prime** moves, there is a different test: intersect a forward Pascal cone from the edited site with the backward cone from the apex.

Let a list of n+1 odd integers be indexed 0,…,n, n=2^k, and form the half-gap apex at depth n−1. Let s=0 denote the raw gap comparison (always linear with sign +), and let ε_(s,i) be the sign of the signed adjacent difference used to produce the next row at column i, with ties treated as positive. Suppose both lists have the same complete comparison word. Move one interior entry p_j by 4t. Then the apex is unchanged mod 4, and its displacement mod 8 is

```
4 t · ( [j=n/2] + ∑ e_(s,i) )  mod 8,
where e_(s,i) = 1 iff the gate is negative,
i is a binary submask of n−s−1,
and j−i is nonnegative and a submask of s+1.
```

When fixing comparisons, the apex is a linear functional on the half-prime coordinates p_j/2, including on ties. Relative to the all-positive signs, every path from source j to the apex has the same sign (-1)^(n−j). The signed path sum modulo 4 changes by 2 per path crossing an odd number of negative gates; equivalently sum, modulo 2, the number of paths through each negative gate. The paths through output column i of layer s are counted by binom(n−s−1,i) binom(s+1,j−i), hence precisely the two Lucas conditions contribute. The remaining unsigned count is binom(n,j). Since binom(n−1,j−1) is odd, the valuation of binom(n,j) is k−v2(j), so binom(n,j)/2 is odd only at j=n/2. Finally a movement by 4t changes p_j/2 by 2t. This proves the formula without keeping the integer magnitudes elsewhere in the cone.

This comparison-chamber test is sharper than the blanket mod-four invariance: **off-center sites** can change the next bit even though the unsigned Pascal coefficient alone says no. It is different from the all-precision full-board carry ledger, because the marked forward source is part of the query.

## Actual consecutive-prime checks

Every row below compares two genuine consecutive-prime lists with pointwise identical mod-4 marks and equal span. After subtracting each starting prime, the lists differ in exactly the named site, by exactly 4 in magnitude. The starts in each row are listed in the same order as the apices.

| Depth | Type | Starts | Span | Edited index (from zero) | Apices |
|---:|---|---:|---:|---:|---:|
| 3 | one effective odd flip | 601 / 181 | 18 | 1 | 1 / 3 |
| 3 | same comparisons | 1063 / 283 | 30 | 1 | 5 / 1 |
| 7 | one effective odd flip | 181183 / 179563 | 70 | 6 | 3 / 1 |
| 7 | same comparisons | 1248329 / 702329 | 78 | 6 | 5 / 1 |

The same-chamber depth-3 case uses just the negative intersection gate (s,i)=(2,1), and the depth-7 case uses (2,4),(2,5),(4,2),(6,0),(6,1); neither edited site is the midpoint. The other two rows cross chambers. In them exactly one *effective odd* sign reversal in the backward mod-four Pascal cone occurs: (1,0) at depth 3 and (5,0) at depth 7. There can be other changes outside that marked subset. The zero-based fold numbering here starts on the half-gap row.

The following lists let the certificates be replayed without a search:

```
3 flip
601 607 613 617 619
181 191 193 197 199

3 same
1063 1069 1087 1091 1093
283 293 307 311 313

7 flip
181183 181193 181199 181201 181211 181213 181219 181243 181253
179563 179573 179579 179581 179591 179593 179603 179623 179633

7 same
1248329 1248337 1248341 1248347 1248349 1248353 1248383 1248391 1248407
702329 702337 702341 702347 702349 702353 702379 702391 702407
```

Trial division of every integer in each listed interval confirms the exact consecutive prime sites. The search that produced the pairs considered both orientations of the ±4 move, windows of span at most 140, and stopped when all four witness types had been found, at right endpoint 1,248,407. These are existence certificates, not claims of a globally shortest span or a wall counterexample.

## Exact cost for a named source

For an interior source j and r=v₂(j), the intersection has exactly **2n−n/2^r−2 candidate negative-gate reads**. An odd source needs n−2, while the midpoint uses the maximum 2n−4. Summed over all interior sources, the exact incidence count is 4(n−1)(n−2)/3. This is a linear-size literal readout for any chosen source, against a triangular board of quadratic size. It is not a lower bound on the number of signed observations required from actual primes.

To count, write t=s+1 and provisionally include t=0,1. Let C_n(j) count all (t,i,u) with 0≤t≤n, i a submask of n−t, u a submask of t, and i+u=j. Put n=2m. If t is odd, write t=2v+1: the two upper masks are v and m−1−v, which are disjoint complements on the low binary digits. Therefore any upper target from 0 through m−1 has exactly one split between the upper masks. For an odd interior j the two low bits sum to 1 in two ways. For an even interior j they sum to 0 or 2, also giving two ways (the required upper targets are j/2 and j/2−1, both in range). Thus the odd-t contribution is exactly 2m=n for **every** interior j. Even t contributes nothing to odd j and contributes C_m(j/2) to even j. Iterating gives C_n(j)=n+n/2+⋯+n/2^r=2n−n/2^r. For interior j the t=0 contribution was zero and t=1 contributes two; remove both to get the claimed count. There are n/2^(r+1) interior j of each valuation r=0,…,k−1, giving the incidence total.
