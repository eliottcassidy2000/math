# Which five-point reciprocal areas survive a split?

The [two-location four-read bound](https://github.com/eliottcassidy2000/abstract-structures/blob/3f418986c8e1338a934add51351143ff054f2289/abstract-concepts/gilbreath-four-adaptive-reads-forced-two-location-split.md) has an exact higher-order selection rule. At one common bulk point, let locations split into groups with fixed internal offsets while all cross-group distances diverge. For a balanced cofactor with one extra active name overall, the limiting coefficient is nonzero **exactly when one group has one extra active name, and every other group has equal active and inactive counts**. In that case it factors into the augmented reciprocal minor of the extra-active group and ordinary reciprocal minors of the balanced groups, all squared with the common sign and power of C.

## Proof

In the augmented Cauchy matrix order rows and reciprocal columns by group. Entries outside the reciprocal diagonal blocks tend to zero. A nonzero permutation term assigns each inactive column a row in its own group. The shared final column of ones consumes exactly one remaining row; this gives the criterion. In the surviving case expansion in the final column forces the extra row in the one surplus group, so the determinant factors up to permutation sign. No factor is zero by the ordinary and augmented Cauchy determinant identities. This proves both necessity and sufficiency, not merely an upper bound. It is a fixed finite limit and does not assert a bound on configurations whose number of groups grows.

## Sharp split five-point coefficient

There are three active names and two inactive names. On a genuine split there are only three surviving group-size multisets. With C=4/π² the sharp maximum of the absolute coefficient for each is:
```
3+2       4 C²       adjacent A-I-A triple and adjacent cross-sheet pair
4+1       (16/9) C²  alternating A-I-A-I quartet and solo active site
2+2+1     C²         two adjacent cross-sheet pairs and solo active site.
```
The augmented triple's unsquared reciprocal minor has magnitude at most 2, a cross-sheet pair at most 1. For the balanced quartet's 2×2 minor each of the two products has magnitude at most 1. They cannot both have magnitude 1: that would give a four-cycle of unit distances on the integer line. The smaller product is therefore at most 1/3, and the bound 4/3 is attained at active 0,2 and inactive 1,3. All stated arrangements can be separated while preserving their parities. The localized five-read witness uses a quintic coefficient of magnitude (1024/81)C²; every genuine split caps it at 4C², at most 81/256 of that size.

The bound is on individual quintic coefficients, not on adaptive TV. In particular there can still be mixed cubic contributions, and adaptive optimality cannot be inferred by maximizing each coefficient separately. No prime adjacency is used.
