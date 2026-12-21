# The nine-cube slab needs eight or ten physical reads for one lie and one erasure

[Parmenides' four-name reads](https://github.com/eliottcassidy2000/abstract-structures/blob/7c4bca6edb695e87bcfc41dd5f016d83c1e476c3/concepts/curvature-and-duality/petersen-slab-parity-proof-and-erasure-banks.md) and [Riemann's general even pools](https://github.com/eliottcassidy2000/math/blob/e2a43c6cd3aab6973162664623bdae67fdb2be05/research/riemann-odd-slab-even-pool-physical-read-budgets.md) permit more than two-name questions. In the ten-name atlas the optimal **fixed physical** budget under one lie and one flagged erasure is **eight** for the coordinate alone and **ten** when global calibration must also be recovered. These lower bounds even allow arbitrary Boolean questions. Together with the [pair-query budget](https://github.com/eliottcassidy2000/math/blob/692571daccca89cd0653e0e2f325fc9fbc6028fe/research/heraclitus-petersen-slab-one-lie-one-erasure-two-frames.md), this shows that the sign is free at ten names on the restricted pair bank (14 reads in either case), but costs two reads at the true physical optimum.

## Lower bounds

The ten coordinate words need distance at least four, hence total pair distance at least 180. One binary question contributes at most 25 unordered disagreements, so seven are insufficient even with arbitrary pool sizes.

If the calibration is unknown, nine queries would give all pair distances in {4,5} before adjoining complements. Turn the words into sign vectors in R⁹. Their inner product is +1 if the word weights have the same parity (distance four), and −1 otherwise (distance five). Multiply each vector by its word-weight parity sign. The Gram matrix becomes 8I₁₀+J₁₀, of rank ten, impossible in nine dimensions. Padding would preserve an already-valid signed code, so all smaller lengths fail as well.

## Two banks of four-name queries

For eight reads, put four of the codewords at 11000000, 00110000, 00001100, 00000011. The remaining six choose one position from each consecutive pair. The four-bit choices are the six weight-two words. Thus each physical query asks about four names, every mixed pair has distance four, and any two choice words have distance four or eight. The four codewords of initial weight two have disjoint supports and distance four among themselves.

For ten reads, take the ten cyclic translates of the pool {0,1,3,5} in Z/10. The nonzero translates of the pool intersect it in one or two elements: the multiset of undirected circular separations among its six pairs is {1,2,2,3,4,5}, and the antipodal separation 5 contributes twice to the directed difference 5. Thus the corresponding ten words have distances four and six, sufficient also after adjoining their complements.

Every distinct four-name pool is realized by a physical edge: split its four names into two pairs and add the same three outside names to each pair, obtaining two five-subsets of ten. Their symmetric difference is exactly the pool, and their opposition classes are distinct. No physical edge is reused, since it specifies one normalized pool up to complement and the listed pools are distinct and all of size four. This is fixed-bank reconstruction with the atlas given, not a result about learning the underlying triangle register.
