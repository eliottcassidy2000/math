# The 110 puncture minimizes negative-twist Pollock branch rank

December 10, 2026. Refines [Hadamard's growing signed menu theorem](pollock_vertical_growing_menu_signed_graph_20261210/README.md). Normalize the vertical clock shift \(h=2ai\) by its integer index \(i\); work with nonwrapped menus (all branch vertices in an interval shorter than p). At a negative twist \(\chi(-3)=-1\), any compatible menu of \(k\ge2\) extreme targets has branch incidence rank at least
\[
 k+\lceil k/2\rceil+1.
\]
This is sharp for every k: take the first k selected positions of the repeating pattern 110. Thus one can guarantee all-minus words on \(k\le (1/(7\log2)-\delta)\log p\) selected sites using this puncture. This improves the forest-menu constant at negative twist and does not assert consecutive extremes on every site.

Use vertex labels so the short edge for i goes from i to i+1 and the long edge goes from i−1 to i+2. Since both edges have odd length, an alternating vertex gauge leaves positive shorts and negative longs. If the three indices i−1,i,i+1 are all selected, the three shorts and the long form a negative cycle. Thus every selected position has at least one missing neighbor.

The k short edges form a forest. Contract them. The missing indices between successive short components give a coordinate basis of their adjacent differences, including the two boundary gaps. In these coordinates the long edge of i has a 1 at each missing index among i−1 and i+1, and zeros elsewhere. Hence all its rows are nonzero. Each gap column is nonzero on at most two rows, since the long edge can only come from its two neighboring indices. The leftmost and rightmost padding gap columns are each supported on one row, and those rows are different for k≥2. Extend those two independent columns to a pivot set of size \(d\), where d is the rank of the long rows after contraction. Pivot restriction is injective on the row span, so all k rows meet a pivot. The two boundary pivots each hit a single row and all others hit at most two, giving \(k\le2d-2\).

In the full repeating 110 menu, all long edges after contraction join neighboring blocks (parallel copies may occur), so alternating signs on the quotient blocks satisfy every long edge. Any finite prefix of selected positions inherits sign compatibility. For an even k=2m, its long-edge span has precisely m+1 distinct gap coordinates, all present as singletons. For odd k=2m+1, append the first site of the next block: its long edge adds one previously unused final gap coordinate, so the rank is m+2. Adding the k short edges gives equality in the bound.

Finally the all-minus theorem gives a compatible count with main term \(p2^{-r}(4/9)^k\) and error \(O(k(16/9)^k\sqrt p)\). Their ratio is controlled by \(k2^r4^k/\sqrt p\), whose logarithmic base per selected site for this model is \(2^{7/2}\). It tends to zero in the stated range.
