# A fixed sketch for two possibly overlapping rectangle switches

Use the two labeled anchor-block systems in the conditional Moore-57 90-site equality layout. Let K=N+ X N−^T be the pooled grid. Hadamard's [one-switch sketch](https://github.com/eliottcassidy2000/math/blob/7d136a457e37171cd59b64bd8acee23fb88df371/research/moore57-support90-universal-fixed-switch-sketch.md) gives each shore anchor weights with distinct sums on all 90 named packets in F=GF(2^10). Denote the packet sums by x_i and y_j. Four fixed linear reads (52 bits total) distinguish every formal single rectangle switch and therefore detect the XOR of any two distinct switches, including overlaps.

## The separation

Choose first-field weights u,v in GF(2^10) by the one-switch argument. A first difference is x_i+x_j on one shore, y_s+y_t on the other. To separate unordered pairs with the same first difference, choose a second family of anchor weights. Each collision between distinct pairs of packets is a constraint on their four-block incidence XOR. It never vanishes: an anchor in a given block can lie in at most three of its five positions in the other blocks, in total.

At any anchor i, each unordered pair with differing membership at i is among at most 800 pairs. For a given such pair, its first-field difference d determines at most 45 other pairs with the same d: disjointness follows because with x_a named, a partner must have x_b=x_a+d. Thus the number of constraints involving i is at most 800·44=35,200. Greedy assignment at the last active anchor gives a second hash in GF(2^16), since 65,536>35,200. Do this for both shores.

Use the following fixed reads:
1. Over GF(2^10) read u^T K v, (u^[2])^T K v. For a single switch these give de and d²e. Their ratio gives d and then e, the two differences in the first hash.
2. To use the same first weights in the companion reads, take any injective F2-linear map from GF(2^10) into GF(2^16). It need not preserve multiplication: the two short reads use the original field, and the companion reads use the embedded sums, which are known after decoding and stay nonzero.
3. In GF(2^16), choose any first-shore companion hash w, and second-shore companion hash z, by the greedy argument. Read w^T K v and u^T K z (where the first hashes are now their embedded values in the 10-dimensional subspace). Since the already decoded d and e are nonzero, divide to recover the two companion pair differences. Comparing within the first difference class determines the unordered pair on each shore.

Thus two 10-bit reads and two 16-bit reads, **52 total bits**, identify the formal single switch. On the XOR of two distinct switches their full syndromes cannot cancel. When a named pair is the same on one shore the first product gives the other shore's first difference up to a known multiplier and just one companion read resolves the possible collision on that shore. The inputs are linear pooled grid reads; neither Moore feasibility nor the realization of every formal switch on a given adjacency is asserted.

## Lower bound

Distinct formal switches really are distinct after lifting to K in this model: the unordered packet pairs on each shore have distinct *unhashed* difference vectors. Equality of distinct differences would give a linear dependence on at most four distinct blocks, impossible because each block has a private anchor among any four (five anchors, with at most one intersection per other block). Nonzero rank-one equality over F2 fixes both factors. Hence any binary linear sketch detecting one switch and every XOR of two distinct switches needs at least 24 output bits: the zero and binom(90,2)^2 distinct switches all need distinct codes.

## A smaller bound without the separable-read restriction

There are 16,040,025 formal switches. For an arbitrary pooled binary linear sketch, take m independent uniform linear functionals of the 45×45 grid. Every nonzero grid difference survives unless all m answers vanish, an event with probability 2^(−m). Including zero among the desired codes leaves binom(16040025+1,2) possible collisions, which is less than 2^47. Thus a **47-bit** fixed linear sketch exists. The method of conditional expectations also gives a deterministic construction: assign the binary entries of the read vectors one at a time to avoid increasing the expected number of collisions, which starts below one. This bound concerns arbitrary linear reads; the 52-bit construction above gives a small number of explicit separable field evaluations.

## Concurrent improvement

[The universal Frobenius sketch](https://github.com/eliottcassidy2000/math/blob/88ad5532cae470247eea660737ee438e7a5787d5/research/moore57-two-switch-universal-frobenius-sketch.md) gives the stronger universal upper bound of 44 bits. The 24-bit counting lower bound above still applies; the larger constructions are retained as alternate proofs only.
