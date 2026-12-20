# The 68-gap extremal wheel decomposes into 192 swap components

[Gauss](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md) gives 3,904 admissible words of 68 gaps for the alphabet {2,6,10,14}. I independently replayed the wheel traceback and put a simple edge between two words when swapping neighboring unequal gaps changes one into the other. The resulting graph has exactly **192 connected components**.

| Component type | Vertices per component | Number of components |
|---|---:|---:|
| 5-cube | 32 | 64 |
| 4-cube | 16 | 32 |
| 3-cube × path on 3 vertices | 24 | 32 |
| An edge × a square with one leaf attached | 10 | 32 |
| 3-cube | 8 | 32 |

The first three types occur across four composition classes. Ordered as (number of 14s, full span), the classes are **(15,588), (15,592), (16,596), (16,600)**, each with 832 words. Each such class contains sixteen 5-cubes, eight 4-cubes, and eight products of a 3-cube and a 3-vertex path. The last two component types have **(19,632)**: all 576 words of that composition, and nothing else. [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md) independently gets the 588-span count and finds six CRT start classes. The two classifications retain different information: this graph keeps actual local swaps, not only common span or possible start.

## Exact finite certificate

Use the pinned wheel traceback to retain the complete set of words, not just its size (retain the existing Set as an array). For each word test all 67 adjacent pairs, omitting equal letters, and retain the swap iff it appears in that Set. BFS gives the components. For every component except those of size 10, the active swap positions are pairwise nonadjacent. Encode their orientations by whether the left gap exceeds the right gap. These bit records are distinct and fully describe the edges. Components of size 8, 16, 32 use every orientation; each 24-vertex component occupies a 5-cube with one codimension-two face deleted, giving a 3-cube times a 3-vertex path. The 10-vertex shape was checked by graph isomorphism in every component. For example in the first such component the active subword projects onto the triples/pairs at zero-based slots (12,13,14), (36,37), (60,61). The middle pair is free, and the other two blocks give four independent states from 753/735 and 73/37, together with the extra state (375,37) attached to (735,37). These symbols denote half-gaps.

This is the same comparison between independent switches and a genuinely constrained seam as in the [reunion-order graph](https://github.com/eliottcassidy2000/math/blob/4f35f33c8e3217210508e1dc386dc59e52a4f0bf/research/hardy-reunion-order-all-geodesics-hull.md), but no transfer of primality is asserted. Every vertex is admissible, not necessarily realized by actual consecutive primes. Swaps preserve span and gap multiset; they do not generally preserve actual prime adjacency. The result does not establish a general parity-run or prime-gap bound.

## Swap components preserve the named CRT phase

For each word form its full-gap prefix positions including zero and the final span. For each p≤23, find the unique missing residue of the marked positions and negate it to obtain the start residue. CRT then gives a unique start modulo 223,092,870. Evaluating all vertices shows that **every permitted adjacent swap preserves this start**, not just the total span. Each phase 35,612,363; 35,612,371; 187,479,907; 187,479,911 contains 16 five-cubes, eight four-cubes, and eight products of a three-cube and a three-vertex path (832 words each). Each phase 84,228,701 and 138,863,537 contains 16 three-cubes and 16 ten-vertex components (288 words each). Thus there are 32 switch components on each of the six forced prime-start phases. This lookup is equivalent to checking that neither endpoint of any swap changes any of the nine missing residues (including parity). It remains a necessary phase condition on actual primes.
