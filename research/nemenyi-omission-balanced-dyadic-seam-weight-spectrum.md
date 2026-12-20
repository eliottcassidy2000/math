# Balanced dyadic seams: one profile, two geometric weight ladders

The [exact balance language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md) classifies the four-label reference law's nonempty fully balanced dyadic seams. It does not give their relative strength. At every noninteger balanced seam, the same conditional distance law is visible when zooming by the same number of levels past the seam's minimal depth. The strengths, however, are unequal. Normalizing the strengths at each minimal depth gives a discrete weak limit with **6/13 at the integer seam**, **6/13 on the left ladder**, and **1/13 on the right ladder**.

## One noninteger zoom law

Use the notation and normalization of the [six-state two-profile theorem](https://github.com/eliottcassidy2000/math/blob/9dd1d10ebd3c842040a67e31a7ad8c93de9b3cb9/research/erdos-omission-four-label-all-dyadic-seam-two-profile-law.md). Write `(u,v,w)` for the compressed row immediately before the terminal split. The accepted row always has `v=2u/3, w=0, u>0`. Call the inward origin and concentrated profile coefficients `a,b`. On last-bit zero support (0,3,4) the right origins column is (4,0,0); the right concentrated column is (16,4,0). For last-bit one support, reflection interchanges the sides, which have equal coefficients anyway. Thus
```
a = 4u,    b = 16u+4v = (56/3)u.
```
At a seam of minimal depth m, from either side at distance at most 2^(-m-k), k>=2, the pushforward to unit distance has origin-to-concentrated mass ratio
```
weight(G)/weight(F) = (18/91) (2/3)^(k-2).
```
This is the *same ratio for every noninteger balanced seam*, not just the same leading exponent. It follows by substituting into the formula with weights 3*4^(k-1)*a and 13*6^(k-2)*b. The integer seam at 1 has no G component at these fine scales. This is an example of the atlas's [across-fold read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md): equal marked laws across a single fold do not imply equal mass across different folds.

## Weight spectrum at fixed minimal depth

For each depth m>=4 and fixed k>=2, all one-sided masses are proportional to u with the same multiplier. In the repeat/switch notation A,B, the short branches `(0,1): A^j B` and `(1,0): A^j B` each give `u*=4*6^(m-3)`. The long branches give:
```
start   middle word      index range       u/u*
 0,0     A^i B A^j B      0 <= i <= m-5    (2/3)^(i+1)
 1,0     B A^i B A^j B    0 <= i <= m-6    (2/3)^(i+1)/6
```
Indeed for either long branch the row starts its `A^i` at (4,0,0). The first B then sends `(U,0,0)` to `(0,4U,4U)`, where `U=4^(i+1)`. The remaining `A^jB` gives `u=4U*6^j`. The two long branches have respective `j=m-i-4,m-i-5`, giving the extra factor 1/6. In particular the strongest two are exactly the short branches.

## Weak limit of the strength distribution

Put an atom at each noninteger balanced seam of minimal depth m, weighted by its one-sided mass at zoom m+k, normalized to make a probability measure. This is independent of k>=2. The total strength in units of the strongest seam tends to `2+2+1/3=13/3`. The two short seams are `1-3/2^m, 1+3/2^m`. For fixed i, the long seams tend respectively to `2^(-i-1)` and `3/2-2^(-i-2)`: translate the repeat/switch words into binary and append the terminal 1. A geometric tail bounds the discarded ladders uniformly in m. The exact weak limit is
```
(6/13) delta_1
+ (3/13) sum_(i>=0) (2/3)^(i+1) delta_(2^(-i-1))
+ (1/26) sum_(i>=0) (2/3)^(i+1) delta_(3/2-2^(-i-2)).
```
In particular the two topological accumulation endpoints 0 and 3/2 have zero mass. The first left atom at 1/2 has weight 2/13; the first right atom at 5/4 has weight 1/39. Compare the separate [accumulation-set proof](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md), which records positions but not strengths.

Replay: build `M_b[(s,c),(t,d)] = 8P[s,t] * 1[t-1+d=2c+b]` with `8P=[[4,4,0],[1,6,1],[0,4,4]]`. Enumerate both integer marks and all common prefixes of depth m-1. Orient the left child by coordinate reversal, and contract both children against a=(4,0,1,0,0,0) and b=(0,4,0,6,0,4). Through m=16 this checks 131,070 candidates: 170 nonempty balanced seams, all satisfying 3b=14a and the exact strength multiset above.

Scope: the four-label omission-host reference law. This is not a result on unrestricted Erdős #600 or #1033.
