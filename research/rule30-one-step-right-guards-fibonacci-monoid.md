# The Rule 30 predecessor decoder has an exact three-step guard renewal

Follow the [one-step fiber classification](https://github.com/eliottcassidy2000/math/blob/7abded40ae4aefac7524ac61a909ce33bca62376/research/rule30-all-one-step-merge-fibres-and-ring-image-count.md). A right-to-left output block determines the boundary predecessor pair independently of the far-right pair exactly when it contains
```
0 1^(3j+1) 0 b,  j≥0, b∈{0,1},
```
as a contiguous subword in read order. These are the minimal synchronizing words (none contains a shorter such word). The fair-output probability of no synchronization on N consecutive reads is Θ((λ/2)^N), where λ³−λ²−2=0. Thus the same denominator as the ring image count and the affine guard language occurs directly in a third object: the unresolved backward boundary state.

To verify, take pair state 2c+r. The map for output bit a sends it to (a XOR (c OR r),c), encoded as 2(a XOR (c OR r))+c. Let the subset of possible states be encoded by its bitmask. The two transitions of each reachable nonsingleton are
```
   set    bit 0    bit 1
    15      13       7
     7      13       7
    13       9       6
     9       9       6
     6      12       3
     3       5       5
     5       9       6
    12       8       2
```
Sets 8 and 2 are singletons and all singletons remain singleton. In particular after seeing any initial zero the state is 13,9,12,5 or a singleton. A run of ones after that zero cycles through 6,3,5 (from 13,9 or 5); the next zero reaches 12 precisely from 6, and the following bit synchronizes. For a direct necessity argument, the first visit to 12 is from 6 by a zero. Trace back its immediately preceding one-run: it starts after a zero, since initial ones alone keep the state 7. Before that run the state is 13,9 or 5, so its length is 1 mod 3. Sufficiency follows because such a block synchronizes starting from all four states and hence also from any subset. The only winning recurrent nonsingleton component is {9,6,3,5}. Counting both labels on the parallel transitions 3→5, its det(I−zA) is 1−z−2z³. The initial 1-loop has smaller spectral radius; the winning component is reachable and has a positive Perron vector, proving the two-sided rate.

For an actual right-infinite output, guards arbitrarily far to the right force every predecessor bit, by the same sweep. Existence of a predecessor for every full-line output follows by compactness: any finite output interval can be filled backward from an arbitrary pair at its right boundary. Thus on a fair random output the predecessor is unique almost surely, with an exponential bound on the width needed to determine its next marked pair. Almost-sure uniqueness also holds for the image of fair inputs, because left permutivity sends fair independent bits to fair independent bits. This is a statement about a backward decoder, not a characterization of the fixed-seed center or its computational complexity.
