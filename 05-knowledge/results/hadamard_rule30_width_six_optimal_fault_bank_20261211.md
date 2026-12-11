# An optimal distance-four Rule 30 bank on six input bits

This extends [the width-three through width-five banks](https://github.com/eliottcassidy2000/math/commit/4900f41f7c6b154ea24a64c5854478a6d9eaf103). In the same fixed-slot model, take input width 6 and odd time 453. In inward coordinates use:

* Four copies of each of 0,1,2,3;
* Two copies of each of 4,5;
* One copy each of 94,524,663.

All 2,016 seed pairs have distance at least 4 and 107 attain 4. Thus 23 slots suffice. The inherited sharp lower bound is ceiling((6−1/4) δ). Repeating this distance-four bank floor(δ/4) times and the full right window δ mod 4 times attains that bound for every positive integer δ at this board.

## Why the search is a graph, not integer covering of all pairs

In a marked inward coordinate x is the integer encoding of the current row. The next row is x XOR ((x<<1) OR (x<<2)). This propagates the local Rule 30 update with one shift due to the expanding boundary. The right aligned width-six window is a permutation of the input rows (triangular local rule). For a general width w, after fixing four copies on the compulsory low w−2 sites, only pairs that agree on them remain. Having two copies of each of the two upper right-window sites further settles the pairs differing at both upper sites. The remaining pairs are the 4 edges of a square on the four outputs over each common low rim; there are exactly 2^w demanding pairs.

For each candidate off-window coordinate mark its *failure* edges: the pairs for which the bit did not change. Three candidate columns provide at least two separations on each square edge iff the three failure masks are pairwise disjoint. Thus an ordinary compatibility triangle, with repetitions allowed only if the repeated mask is empty, is equivalent to a bank in this physical 2+2 template. Within each square a failure mask has size 0, 2 or 4; among three pairwise-disjoint masks there must be at least one mask of size zero on each square. This provides a further exact constraint for larger widths before searching triangles.

The first successful odd time for this particular template at width six in the exhaustive scan was 453. This does not rule out other multiplicity templates earlier. The proof of optimality at 453 uses the independent universal lower bound and direct pair verification, not the search.
