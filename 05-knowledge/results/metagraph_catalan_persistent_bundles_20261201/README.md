# An exact 8+9 black-line bundle at every order from 22

At order eight, [the Catalan comparison](../metagraph_catalan_89_switch_20261201/README.md) concerns the *totals of two different bundles*. Here 8 and 9 are the *two multiplicities in a single bundle*. This occurs for **every \(n\ge22\)**. A second family has zero converse-odd weight but exponentially many actual edges. These are results about the [signed metagraph](../metagraph_black_line_bundles_20261201/README.md), not claims about missing Hamiltonian path totals.

## Concatenation multiplies rooted multiplicities exactly

Take a sequence of vertex blocks of widths \(k_i\), with each core carrying a standard Hamiltonian path from its marked first vertex to its marked last. The source \(T\) is the forward ordered join of its cores. A Hamiltonian path of \(T\) must use all of each block, in order; all its presentations are therefore concatenations of local path presentations. Complementing the non-path arcs reverses the cross arrows, except for the single forward seam between each adjacent pair of blocks.

Build the target \(U\) from its own cores using precisely those reversed cross arrows and the same forward seams. Every flip result has its block-\(i\) outdegrees in the interval \([p_i,p_i+k_i-1]\), where \(p_i\) counts the vertices in earlier blocks. In fact the external contribution is \(p_i\), minus one at the first vertex if there is an entering seam, plus one at the last vertex if there is an outgoing seam. For a core of size at least two, the first vertex has at least one outgoing internal arc and the last has at least one incoming internal arc, so the corrections stay in the interval. Any singleton used below is internal, and its corrections cancel. The intervals are disjoint. Thus any target isomorphism respects the blocks; the unique forward seam between adjacent blocks forces it to respect the indicated endpoints. Conversely rooted local isomorphisms glue across every seam, since every other cross arrow is uniform. Consequently the multiplicity against \(U\) is a product of local counts, last-pinned at the first core, first-pinned at the last core, and doubly pinned in the interior.

For palindromic widths, the converse target has the reversed list of axis-reflected cores, in the same bands. In the constructions below the original target's core list is palindromic, so the other sheet is obtained by reflecting each core in place. Both ends of every constructed bundle are genuinely paired-converse classes: the source has recognizable ordered blocks (its outdegree bands instead start at the size of the suffix), and the target has the bands above; the identical outer cores in each stack are not isomorphic to their own converses. The source is not strongly connected, while the target is: its standard spanning path closes from last to first, across a non-seam backward arc. Thus the source and target are distinct converse pairs. Each ordered complementary presentation from the prescribed source sheet gives one black edge orbit, without an additional factor of two.

This is **coordinatewise multiplication of two rooted counts** in a single bundle. It is distinct from the walk composition \((a,b)*(c,d)=(ac+bd,ad+bc)\) in the earlier note.

## The two central parities

Use masks from the existing tiling convention. A 1 reverses the lexicographically indexed nonconsecutive pair. The replay enumerates Hamiltonian paths of each target core with its marks, deduplicates presentations, complements, and intersects with the source presentations.

| Core width | Source | Target | Reflected target | Counts | Marks needed |
|---:|---:|---:|---:|:---:|:---|
| 8 | 25784 | 75056 | 9648 | (2,3) | any subset of marks |
| 6 | 92 | 42 | 296 | (2,1) | both |
| 7 | 1336 | 188 | 6544 | (2,1) | both |
| 8 | 22068 | 25380 | 140072 | (3,3) | any subset of marks |
| 7 | 948 | 1448 | 4552 | (2,2) | any subset of marks |

Place \(r\ge1\) copies of the first core on each side of one of the two \((2,1)\) cores. The exact split is
\[
(2^{2r+1},\,3^{2r}).
\]
At \(r=1\) the widths \(8,6,8\) and \(8,7,8\) give \(8+9\) at orders 22 and 23. Insert equal-length transitive source padding chains immediately before and after the central core to add any even number of vertices. Their flipped targets (the forward path and every other arrow backward) are fixed by axis reflection. Each padding block contributes exactly one presentation on both sheets, since the transitive source has exactly one and the standard one passes the pins. Thus the same \(8+9\) holds at every order from 22, and the general split holds at every order from \(16r+6\). At \(r=1\) the signed adjacency entry has absolute weight 1, while the even entry is 17. By [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048), this is the sole unit difference within this perfect-power family.

## Exponential cancellation

Concatenating \(r\ge2\) copies of the \((3,3)\) core gives \((3^r,3^r)\) at order \(8r\). With an even number \(2s\) of copies, one internal transitive padding chain at the center permits any extra width, even or odd. Taking \(s=\lfloor n/16\rfloor\) shows that every \(n\ge16\) has a bundle of at least \(2\cdot3^{2\lfloor n/16\rfloor}\) black orbits with **identically zero converse-odd weight**. The same argument at width seven constructs \((2^r,2^r)\) at order \(7r\) for \(r\ge2\). Neither cancellation is deletion of the original lines: for the balanced split \((m,m)\), there are \(m^2\) choices of a stay edge and a switch edge for a two-step sheet-changing return, or \(2m^2\) ordered return walks.
