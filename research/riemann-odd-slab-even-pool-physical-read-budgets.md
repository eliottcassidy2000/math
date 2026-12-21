# Full signed-pair reads of odd slabs are even-pool queries

Take odd m≥3, n=2m coordinate names, and a given coordinate atlas on the opposition pairs of m-subsets. Unknown is the named coordinate gauge from [Shannon's regular-eigenspace theorem](shannon-odd-hypersimplex-gauge-coordinate-eigenspace-rigidity.md); optionally the reported signs are all inverted. We read the signed pair between **any two distinct opposition vertices**, not just a nearest-neighbor metric edge as in [Lagrange's local bank](lagrange-slab-hidden-coordinate-fixed-one-lie-all-orders.md). This distinction is already visible at n=10: a single far pair can test four names at once.

Let b=ceil(log2 n). The exact noiseless budgets are:

| Unknown | Fixed | Adaptive |
| --- | --- | --- |
| Coordinate | b, except b+1 if n=2^b−2 | b |
| Coordinate and global inversion | b+1, except b+2 if n=2^b−2 | b+1 |

Global inversion here is a reporting convention; it need not be induced by a permutation of slab vertices.

## Physical pair dictionary

For representatives A,B, divide the reported sign by the reference sign. Under coordinate i the resulting bit is 1[i∈A△B], plus the global inversion bit if present. Thus every query has even support. Conversely every nonempty proper even support H with |H|=2r has a physical pair: split H into two r-sets, then adjoin the same (m−r)-set from outside H to each. Empty and full supports would give equal opposition vertices and are not physical queries.

## Fixed banks: zero XOR, not just raw counting

A q-column bank assigns each name a binary word. The even support constraint is exactly zero XOR of all n words. Distinctness is required, so q≥b. If n=2^b−2, omitting two different words from the full b-cube cannot leave zero XOR. This proves the sole obstruction once we construct all relevant sizes.

In a q-cube with q≥4 there is a zero-XOR set of every size 6≤n≤2^q−6 with n≡2 mod4. Inside a 4-flat take the six words 0, e1, e2, e3, e4, and e1+e2+e3+e4, or their ten-word complement. Partition the space outside this flat into parallel 2-flats and add as many as needed. Each 2-flat has XOR zero. The six-word start covers sizes 6 through 2^q−10 in steps of four; the ten-word start covers 10 through 2^q−6. At q=4 these are the single sizes 6 and 10. Apply this with q=b unless n=2^b−2, and then use q=b+1. The case n=6 uses q=4. At the claimed minimum no column can be constant or repeat another column up to complement: deleting such a column would contradict the lower bound. Thus each column is physical and no pair need be reread.

With unknown inversion, the observable words are each codeword and its complement. Their antipodal classes are points in the quotient q-cube of dimension q−1. The class words must be distinct and sum to zero by the even support constraint. Conversely take zero-XOR class words, choose representatives in a linear complement to the all-ones line, and read their columns. All columns still have even support. A duplicate column up to complement would again contradict minimality. There can be one constant column, but adding the all-ones vector to the representatives of any two names changes the formerly constant column to nonconstant without changing the classes or zero XOR; if needed choose any two names. After this operation there cannot be a different constant column: if two columns became constant simultaneously they would have been equal up to complement even before the operation. In fact no two columns can be equal up to complement at the minimum, since deleting one would still distinguish both each name and its global sign. One way to apply this argument is first to construct using one designated constant column (choose class representatives with that coordinate zero), then perform the indicated change. This proves the signed bound.

## Adaptive banks: padding makes the obstruction disappear

The first unsigned query can split the n names into two nonempty even groups of size at most 2^(b−1): use sizes n/2−1 and n/2+1. From then on there are eliminated names. Split the current candidates as equally as desired, padding the query with one eliminated name if needed to make support even. This yields b total queries, optimal by counting. A useful split cannot coincide with a previous physical query, which is constant on the current candidate set.

With unknown inversion, make one arbitrary initial read. Exactly one inversion bit remains possible for each name. Subsequent reports XORed with the first are membership in even pools H△H0. All useful even pools are available up to complement: H△H0 could translate to a constant physical mask only when the desired pool equals H0 up to complement. In that case both useful versions would translate to constant masks, so an additional step is needed in the construction: choose H0 as a two-name pool, and choose the first balanced relative split with both shores of size at least four when n≥10. After that split at most one candidate from H0 should remain on each shore; arrange this by placing its two names on opposite shores. At each later query, if the desired relative pool equals H0 up to complement, toggle two eliminated names to avoid it without changing the split. There are at least four eliminated names by then. At n=6 the balanced even split is 2|4; choose the two-name shore different from H0, with one name from H0. After the four-name shore there are two eliminated names, and toggling both avoids the forbidden pool (it cannot turn it into its complement since n>2); after the two-name shore there are four. The same padding and no-repeat argument gives b+1 overall. Counting the 2n possibilities proves sharpness.

The isolated excess at n=6,14,30,62,… is a missing-two obstruction in the full pool cube rather than an exceptional automorphism. It does not supersede the linear noisy bounds for nearest-neighbor reads, and does not classify the other regular-eigenvalue gauges.
