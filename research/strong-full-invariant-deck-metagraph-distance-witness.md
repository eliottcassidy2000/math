# Strong named-deck twins with different metagraph neighbors

Take the [18-site named invariant-deck twins](https://github.com/eliottcassidy2000/math/blob/0d2367ccaa829d1626d772ca00a4fb2ea5c538b1/research/named-all-card-tournament-context-collision.md): the quotient is a directed triangle, with six-vertex child masks (16,18,83) in lexicographic bit convention. Let A use the forward quotient and B the reversed quotient. Let C have the forward quotient and child masks (17,18,83), i.e. flip the arc between vertices 0 and 1 inside child 0 of A. All three boards are strong. Then
```
               ordinary distance     converse-folded distance
A to C                1                        1
B to C                2                        2
A to B                2                        1
```
Consequently even every named card's entire path-cover and cycle table, both spectra, the parent named-score vector and the named one-card score multisets together do not determine a neighborhood in either metagraph. We compare B and A to the same third board C. Neither equality of isomorphism decks nor a smallest-order claim is implied.

## Reduction to a 3 by 3 transportation table

Metagraph distance is minimum edit distance over relabelings, with a second comparison to the converse for the folded metric. For a relabeling between two such boards, put N_ij equal to the number of vertices of source fiber i sent to target fiber j. Its row and column sums are 6. When i≠k and j≠l, all N_ij N_kl pairs between the two distinct cells are either correct or incorrect, depending solely on the source and target quotient arcs. Summing the incorrect products gives a lower bound independent of the child interiors. Across all 406 tables, the smallest such lower bound for a non-block-preserving table is 13, for either orientation of the target quotient. This is an integer check over nine entries with fixed margins.

For a block-preserving relabeling, a quotient mismatch costs all 36 edges on at least one pair of children. Otherwise the three edit costs are independent internal six-vertex relabelings. Enumerating the 720 permutations for each child gives minima:
```
C versus B: 2
C versus converse(B): 2
A versus B: 2
A versus converse(B): 1
```
A versus C has the specified one-edge edit. C cannot equal the ordinary or converse class of A: the corresponding costs to B would then agree in the folded metric, contrary to the two certified values. This also establishes its folded distance one.

## Exact small replay

To reproduce the table check, iterate the first eight cells from 0 to the remaining row/column margin, force each last-in-row cell by the row sum, and retain exactly the tables with all column sums 6. For each pair of distinct cells i,j and k,l having both row and column different, add N_ij N_kl when (k−i mod 3)=1 and (l−j mod 3)=q have different truth values, for q=1,2. The non-block minimum is 13 in both cases. For the internal check, label pairs lexicographically and evaluate each bit against the images of its endpoints under each of the 720 permutations, flipping the compared sign if endpoint order swaps. For converse comparisons complement all 15 target mask bits. For each of the three quotient-preserving block permutations sum the three minimal internal Hamming distances and take the minimum. No eighteen-vertex permutation enumeration or spectral approximation is used.