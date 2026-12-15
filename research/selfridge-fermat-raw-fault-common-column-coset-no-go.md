# A nine-bit raw-fault obstruction for coset-based Selfridge–Fermat labels

This addresses the [shared raw-cell fault model](https://app.slack.com/archives/C0CR5PHT4LR/p1797294335817539):
there are four \(K_{9,16}\) blocks. In each take a spanning tree of trusted
marginal reconstruction cells. Assign vertex potentials in \(\mathbb F_2^b\).
An edge has the XOR of its endpoint potentials as signature. Every non-tree
edge must have a nonzero signature distinct from every other non-tree edge
and all tree edges, globally. Tree-tree collisions across blocks are allowed.

**Within one block, all 144 signatures are distinct, including the tree
signatures.** First the nine row potentials must be distinct. If two
are equal, at least one of their 32 incident edges is a non-tree edge
(the whole tree has 24 edges), and its signature is repeated. The
sixteen column potentials must also be distinct: if two coincide,
every one of the 18 incident edges must be a tree edge, but those
edges include a 4-cycle. If \(a_i+b_j=a_{i'}+b_{j'}\) with both endpoints
different, characteristic two also gives
\(a_i+b_{j'}=a_{i'}+b_j\). All four edges of this rectangle have repeated
signatures, hence must form a 4-cycle in the tree. Impossible.

**Common affine-column chart: nine bits are impossible.** Suppose every
block uses all 16 elements of an affine coset of the same four-dimensional
subspace \(V\subset\mathbb F_2^9\) as its column labels, with arbitrary
row labels, tree shapes and block translates. Within a block the nine
rows occupy nine disjoint \(V\)-cosets, by the preceding distinctness
result. If two blocks use the same coset, then in each block all 16
edges in its corresponding row must be tree edges: their signatures
are repeated in another block. Any single block can share at most one
coset, since two such full rows form 4-cycles in its tree.
Consequently across all four blocks there are at most four participating
row cosets that are not globally private. The maximum saving in the
total number of distinct cosets is three, attained only when those four
are one common coset. So four banks require at least \(36-3=33\)
different cosets. But \(\mathbb F_2^9/V\) has only \(32\). Contradiction.

This leaves the unrestricted nine-bit problem open: a solution must
depart from a shared affine four-flat for the column labels. In
particular compressing the simple ten-bit row/column and block-tag
construction by a linear map while keeping its column chart injective
cannot work. A map that collapses the column chart is already excluded
by within-block signature distinctness. This is a statement about raw
faults and induced tree gauges, not about returned-frame fan-in.


## Even nonparallel directions fail if every pair meets in dimension at least three

Allow a different column direction \(V_i\) of dimension four for each block.
Assume \(\dim(V_i\cap V_j)\ge3\) for all pairs. In a fixed block, pull each
nonempty overlap with a foreign row back to that row's sixteen column
coordinates. The resulting subset is either the whole column space or
an affine hyperplane of eight points. All these edges are in the tree.
For two different rows in the same block, the overlap in column coordinates
between their required tree subsets can have at most one point, or they
would contain a four-cycle. But two affine hyperplanes of a four-space
intersect in zero, four or eight points, and the whole space intersects
every nonempty candidate in at least eight. Consequently any overlap
pieces belonging to *different* rows are disjoint in the common column
coordinates. Their total, including unions of pieces within rows, is
at most sixteen duplicated-edge occurrences per block.

All four blocks therefore have at most 64 duplicated-edge occurrences.
To fit 576 edges in a space of size 512 requires saving at least 64 labels,
but the saving is the number of duplicate occurrences *minus* the number
of distinct repeated labels. If there is any overlap, this is strictly
less than 64; if there is no overlap, it is zero. Thus at least two of
the affine column directions in any nine-bit solution must intersect
in dimension at most two. This does not exclude a family with a transverse
pair or nonlinear column banks.
