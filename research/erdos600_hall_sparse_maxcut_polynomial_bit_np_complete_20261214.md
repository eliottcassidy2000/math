# Exact sparse Hall inverse is NP-complete in polynomial-bit one-rail encodings

The [equal-weight MaxCut encoding](https://github.com/eliottcassidy2000/math/blob/2ecb12906390bad2c5960369f67a57c6588af05d/research/erdos600_hall_sparse_exits_equal_weight_maxcut_encoding_20261214.md) used an exponential-range ruler. Replace it by a quadratic-range distinct-difference set. This makes the rational-threshold decision problem NP-complete, even with one prime rail, all nonzero partner source coefficients **one**, no internal jumps, and at most two parents per exit. Here the input is the compact Hall-profile data: the allowed addresses and the nonzero partner entries, not the explicit vertex list of a realizing tree. Even listing each rational slope and source and target mass in ordinary binary (not just giving exponents) is polynomial in the source graph size.

## A quadratic ruler, with an elementary cubic alternative

For N parents choose a prime N≤p≤2N, found by trial division in polynomial time, and set
```
s_i = 2p i + (i² mod p),    0<=i<N.
```
From a positive difference s_j−s_i, its residue modulo 2p recovers the unique signed remainder in [−(p−1),p−1]. Removing that remainder recovers j−i. Modulo p the remainder is (j−i)(j+i); invert j−i to get j+i modulo p. For odd p this determines i,j in [0,p) uniquely. Use p≥3 for the finitely small instances. Thus every positive difference is distinct; s_i=O(N²). Without any prime selection, s_i=2N² i+i² works at cubic span: recover j−i and the exact signed-square difference by division, then recover their sum.

## Unit coefficients and bounded exponent range

For source graph G with n vertices let J contain two disjoint copies and N=2n. Take B=4e(J)+1, and set w_ij=B+1 on J-edges and B otherwise. For pair {i,j} reserve w_ij disjoint translated blocks, each with one common exit t and two shifts t−s_i,t−s_j, both having coefficient one. The distinct-difference property ensures there is exactly one double-parent exit in each block; all others are single-parent exits. If the ruler lies in [0,M], choose centers with spacing 2M+1 starting above 2M. Every output block is in [t−M,t+M], and all lie outside the allowed set. The shifts from different blocks are distinct, so the Laurent polynomial has only unit coefficients, including its diagonal coefficient one.

There are O(N^4) blocks and the largest exponent is O(N^6) with the quadratic ruler. Thus even writing slope 2^j and matching target mass 2^j literally in binary has polynomial bit cost. Each input vertex has total outgoing weight D=2 sum_(i<j) w_ij, as every shift exists at every allowed parent. The [signed layer formula](https://github.com/eliottcassidy2000/math/blob/6a74f48998a912e55d52afa048ec1991189adbec/research/erdos600_hall_sparse_exit_signed_boundary_frustration_20261214.md) gives exact reciprocal amplification
```
C^(−1) = 1+D−BN/2−4 MaxCut(G)/N.
```
Indeed a signed support of size k retains at most Bk/4+e(J)/k cut weight per site, so taking k<N loses more than the perturbation can recover. On all N sites, any imbalance loses at least B base weight, again more than the perturbation. Two opposite copies of an optimum cut attain the best balanced perturbation exactly. Thus a rational threshold on C encodes an ordinary unweighted MaxCut decision. The promise conditions can all be verified from the sums of listed addresses.

## Membership and precision

For any input in this restricted class, each exterior row has one or two unit parent coefficients. Layer decomposition shows that a signed indicator is an optimal input, hence its support and signs are a polynomial-size yes-certificate; its full-output norm is computed by accumulating the exit rows. Therefore the restricted threshold problem is in NP and is NP-hard by the construction. Also adjacent possible MaxCut values give amplification values separated by at least (4/N)/(1+D)^2, which is inverse polynomial. Hardness therefore extends to sufficiently accurate additive approximation (for example O(N^(−10)) on these instances), not to a constant-factor approximation claim.

The sparse encoded problem is not the explicit graph/tree-input problem. This result gives no unrelativized polynomial-hierarchy separation and does not solve Erdős #600.
