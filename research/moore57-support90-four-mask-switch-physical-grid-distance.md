# A four-mask switch has an exact physical-grid fault distance

Work in the conditional 90-site equality layout. The [two-erased-masks-per-sign switch](https://github.com/eliottcassidy2000/math/blob/2ee8a808595d9997bb790293b5c9cd5e34340ac8/research/moore57-support90-erase-one-whole-mask-per-shore.md) needs only one suitably chosen pooled grid entry when there is no error. With erroneous physical two-packet grid edges, the integer binary switch has a useful stronger separation: the complete pooled grid distinguishes the two switch values even with **up to 15 physical edge errors** in each possible underlying grid. This is a guarantee for a binary switch, not for an arbitrarily small fractional perturbation in the LP.

## Complete observation

Let u=N₊(e₁−e₂) and v=N₋(e₁−e₂) use the two erased packets on each shore. Two distinct binary fillings preserving degrees differ by one signed unit of the 2-by-2 switch, so the shared pooled matrix changes by ±uvᵀ. Distinct five-blocks share at most one anchor. Thus u has a positive and a negative support of equal size a∈{4,5}, and v has two supports of size b∈{4,5}. The pooled difference has 4ab nonzero ±1 entries, half of each sign.

A physical grid edge between (i,j') and (i',j) touches the two pooled coordinates (i,j) and (i',j'); both are changed with the same sign by a flip. The grid forbids edges within one row or column, so the coordinates have different rows and columns. This is the same [integer syndrome used for simultaneous margin and grid errors](https://github.com/eliottcassidy2000/math/blob/d97cf7c8e0b52082e6dfc7922938cd7ac6932031/research/moore57-support90-noisy-grid-and-margin-joint-decoder.md). Hence at least 2ab physical flips are needed to realize the difference. This is at least 32, so two possible pooled matrices cannot both be within 15 physical flips of one observation. With the two named intersections known, the radius is ab−1.

The bound 2ab is exact in the unrestricted *grid-edge measurement model*. Pair the positive block (+,+) of ab coordinates with the disjoint-row, disjoint-column block (−,−) by any bijection, and likewise pair (+,−) with (−,+) for the negative sign. Apply one physical flip with the indicated sign per pair. The flips are all distinct, since a pair of pooled coordinates in distinct rows and columns specifies a unique physical edge. One can choose unconstrained binary input and output grids for those flips. This does not claim that both are Moore equality grids.

## Selected entries and the single-row option

If only a subset P of the nonzero coordinates is observed, make two graphs on the selected positive and selected negative cells; within either graph join cells exactly when their rows and columns are both distinct. Let ν₊,ν₋ be their maximum matching sizes. The exact number of physical flips needed to simulate the restricted contrast in the unrestricted measurement model is
```
|P| − ν₊ − ν₋.
```
To see the lower bound, assign each observed nonzero entry one incident flip of its required sign. Flips assigned twice form a matching in the appropriate sign graph, so at most ν₊+ν₋ assignments can be bundled. For attainment carry out maximum matches as physical flips. Each unmatched cell can be paired with an unobserved cell in a different row and column. There are 44² choices before excluding the at most 100 observed cells, so choose these partners distinct and keep the physical edges distinct. Each of these extra flips touches just one observed position.

In particular, a single selected row avoids all bundling, even if its observed signs differ. It contains 2b≥8 nonzero entries, enough to choose 2f+1 to correct up to f physical grid-edge errors for f≤3; if b=5 it handles f=4. The output is a fault threshold for deciding the remaining binary switch, not a reconstruction guarantee for larger erasure rectangles or a Moore-57 existence result.
