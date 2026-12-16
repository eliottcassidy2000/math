# Hidden merger scales have a three-bit error threshold at the exact crop

Use the [common-radius hidden-scale family](https://github.com/eliottcassidy2000/math/blob/8a84f86fba0cdec22cdedfa5b81c7cb62f00b99b/research/collatz-unknown-merger-scale-adaptive-bit-lower-bound.md). On each rail all the information is at the single cell (R,R). The differing reports occupy disjoint eleven-bit bands across scales k=2,14,26,…,K. In each band the two candidate residues agree outside exactly bits k+2,k+3,k+4.

Indeed the plus active block is 215+512t or 203+512t, t∈{0,1,2}; the minus block is 308+512t or 296+512t. In either case the XOR is 28 (binary 11100), independent of t, and no carry or borrow leaves the active block. Both possible active blocks differ from the artificial background in at least three bits: on plus the two low-nine weights are 6 and 5, against 9 ones in the background; on minus the weights are 4 and 3, against zero ones. Thus words from different scales have Hamming distance at least six, since their deviations from background occupy disjoint bands; within a scale the distance is exactly three.

Consequences in the **one report per physical bit** model:
- The complete central word corrects one wrong bit and detects two. This still costs O(log R) bit reads with unknown scale, and the existing noiseless lower bound makes the order sharp.
- Correcting two wrong bits is impossible at radius R, even adaptively: a paired input of each class has distance three in the entire accessible word, so one possible noisy word lies within two errors of both classes.
- When k is supplied one can read just the three differing bits for one-error correction. One noiseless bit is enough, but the other two are not merely dormant copies: they are distinct positions of the same cell.

This is independent corruption per bit report, not shared corruption of an entire cell value. It does not price fault correction at expanded apertures or infer any descent.
