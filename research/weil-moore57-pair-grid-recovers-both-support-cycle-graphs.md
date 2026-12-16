# The named two-packet grid determines both Moore-57 support cycle graphs

Conditional on the 90-site equality layout for a mod-five Moore-57 eigenword. Keep the row/column coordinates on the 45×45 grid of opposite-sign pairs, but erase the support graphs and five-packet data. **Grid edges alone recover both labeled support graphs.** Between two distinct rows the number of grid edges is either zero, precisely when the two positive anchors were adjacent, or at least 35. The same holds for columns and negative anchors. Thus the same-sign cycle corrections in [Gauss's joint packet identity](https://github.com/eliottcassidy2000/math/blob/a9e7ea7f1fb5d0904bbfd2defee9ad4ef7f02af0/research/moore57-support90-joint-packet-gram-on-pair-grid.md) do not need to be supplied as extra data: the grid computes its own corrections.

Fix a sign. Write C for its support cycle adjacency, N for its support–five-packet incidence, U for the five-packet adjacency within the sign, H for the grid adjacency, and R for the relevant row or column indicator. With M=RHRᵀ the existing same-sign identity is
```
M = NUNᵀ + 38J − (34I + 35C + 2C² + C³).
```
If distinct anchors a,b are adjacent, a grid edge across their fibers would close a four-cycle through a,b, so M_ab=0. Suppose a,b are nonadjacent. Then (C²)_ab is 1 if their cycle distance is two and 0 otherwise. If that distance is two, (C³)_ab is at most 1: a length-three walk to a nonneighbor of a cycle must take three steps in the same direction, and this only hits distance two by wrapping a 5-cycle. If the distance is greater than two, (C³)_ab is at most 2, with both walks possible only at opposite sites on a 6-cycle. Across distinct cycles both entries are zero. Since NUNᵀ is entrywise nonnegative:
 
| Anchors a,b | Minimum grid traffic from this identity |
| --- | ---: |
| distance two in a 5-cycle | 35 |
| distance two in any longer cycle | 36 |
| opposite sites on a 6-cycle | 36 |
| distance three in a cycle of length at least seven | 37 |
| distance at least four or on different cycles | 38 |
 
For nonadjacent anchors the graph between the two fibers is a matching: if a grid vertex had two neighbors in one fiber those neighbors and the corresponding support anchor would close a four-cycle. Thus M_ab≤45. These are bounds, not realizability claims for the endpoint values. In particular a putative grid with any same-axis off-diagonal count in 1,…,34 fails immediately. More precisely the zero pattern off the diagonal must be a union of cycles of length at least five, which itself can be checked before introducing packet variables.

Apply this to both axes. The recovered C± give the one-sign incidence Grams 11I+J−C±−C±² and hence all their [local cycle fingerprints](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md). Substitute the recovered C± into the two diagonal identities to recover N±U±N±ᵀ, and use the [mixed 32J identity](https://github.com/eliottcassidy2000/math/blob/d30883fce6a95cd924e81210dd31d4e77a91cbee/research/moore57-support90-cross-packet-and-grid-compression.md) for the two off-diagonal reads. None of these conclusions decodes the individual five-packets, nor shows how to recover the axes of an unlabeled grid.

Three reusable comparisons: the [Rule 90 conductor recursion](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/research/rule90-all-odd-side-prime-smith-conductor-recursion.md) keeps the marked cycle lengths before extracting deeper Smith digits; [Petersen seams](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md) leave an exact nonnegative defect after a fixed offset; the [older cyclic-voltage transfer](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/05-knowledge/results/lovasz_binary_cyclic_voltage_hamilton_transfers_20261210.md) separates named lift information from what an unlabeled graph preserves. The support-cycle recovery is new here, not the joint traffic identity.
