# Sharp observation windows for the hidden 256-gap seams

In the [equal-wall swap family](https://github.com/eliottcassidy2000/math/blob/fd20b95d179ddf3b7ede4ad2807b65bde327bc41/research/gilbreath-wheel-256-safe-swap-family-and-hidden-seams.md), more than two trillion legal words give one wall trace and 1,536 seam traces. The seam read has an exact physical price: **11 selected binary depths**, or a contiguous window of **65** depths. The longest internal difference can survive to row 254 even when the wall has been fixed at one since depth 11.

## Lifetime is a valuation

Number gaps from zero. The parity-changing swap positions are
```
12,13,16,43,85,108,131,181,205,250,253.
```
For the difference between two traces take the symmetric difference S of their selected parity swaps. All 2^11 possible S occur as differences: assign at most one of the adjacent pair 12,13 to either side, and all isolated positions arbitrarily. In the cyclic binary polynomial ring put Q(z)=(1+z) sum_(i in S) z^i. Reversing the convention for the shift only multiplies by units in the ideal filtration. Let ν be the valuation at 1+z. As the cyclic width is 256, z^256−1=(1+z)^256. Every row from 20 onward is binary, so its actual difference agrees with the parity calculation, and the first **equal whole row** for distinct seams is 256−ν. No earlier integer equality is possible when the parity difference is still nonzero.

The independent pivot valuations of these eleven generators after replacing z by 1+z are
```
1,2,3,4,5,9,11,17,33,34,65.
```
They are obtained by eliminating the lowest nonzero degree first from the generator t(1+t)^i. Among nonzero difference masks, the number with the jth valuation in this list is 2^(11−j). Thus half the masks first coalesce at row 255. The unique fastest mask is {13,205}, which coalesces at row 191 because 205−13=192 has 2-valuation six.

For these tapes the seam is 2 at depth 20. After that its bit is the running XOR of the left-column binary differences. The last nonzero row before full equality is the constant all-one row, since it belongs to the kernel of I+S. The total accumulated difference over the suffix is zero: summing 256 binary iterates of the row-20 difference applies (I+S)^255, the sum of the 256 rotations, and the row-20 parity sum is zero. Hence for a first equal row t the last distinct **seam depth** is t−1, exactly.

## Eleven addressed reads, or a 65-depth contiguous window

After depth 20 every seam reading is one bit. An exact fixed bank reads at depths
```
21,29,30,44,86,109,132,182,206,251,254.
```
This is optimal by 1,536>2^10. With the swap positions numbered in the above order, the sensitivity rows at these depths as bit masks are
```
4,5,7,8,20,33,64,196,323,512,2047.
```
Their rank is eleven. To compute a sensitivity row at depth d, start with the eleven two-site toggle vectors, apply the cyclic XOR step through time 20, then XOR their first-coordinate reads at rows 20,...,d−1. The common base seam can be subtracted as a known constant.

The shortest contiguous window has length **65**, and [190,254] attains it: its sensitivity rows have rank eleven by the same rule. The lower bound is not an empirical window search. The pair differing by {13,205} has its last distinct seam at 190. The single edit at 253 cannot change the seam before 254 by causal reach. Any contiguous window distinguishing both pairs must therefore span at least these 65 depths, even if earlier integer seam readings are allowed.

This is a measurement budget for a finite wheel family. The same wall, the whole seam, and agreement of a late full integer row test different things. See the [unaligned Pascal prefix rank](gilbreath-unaligned-pascal-full-prefix-rank.md) and [first-hit erasure example](https://github.com/eliottcassidy2000/math/blob/f6e8c320112e2477afa6f31d78f70c235c3eea13/research/fermat-gilbreath-wheel-splice-first-hit-erasure.md) for related but distinct read models. No consecutive-prime claim follows.
