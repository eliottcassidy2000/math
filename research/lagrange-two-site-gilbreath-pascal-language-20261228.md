# Two exceptional sites: an exact two-row Pascal language

Consider the width F≥2 right-forced absolute-difference dynamics x_i(t+1)=|x_i(t)−x_{i+1}(t)|, with x_F(t) supplied by a binary forcing word and indices 0 through F−1 for the physical sites. Initial values in {0,1,2,3} are permitted only at the leftmost two sites; all other initial values are binary. Set s=F−2 and write P_s for row s of Pascal modulo two, extended by zeros on both ends.

A length-L word, for L>s+1, fails to force universal binary entry exactly when its first w=L−s−1 bits are a contiguous factor of either P_s or P_(s+1). All words of length at most s+1 fail. The shortest successful length is F+3 for F≡0 (mod 4), and F+2 otherwise. For constant forcing 1 the exact deadline is F+2^max(v₂(F−1),v₂(F)).

## Physical two-site lemma

Write x,z for the exceptional sites and y_t for the binary neighbor trace to their right (the forcing itself if F=2). For L≥1, a terminal nonbinary state exists for some x_0,z_0 iff y_0…y_(L−2) has at most one 1, or has exactly two 1s and they are consecutive. The last bit y_(L−1) is free in either case.

If z_0=3, its first two ones degrade z from 3 to 2 to 1. If the second hit is in the penultimate step or earlier, x immediately after that hit is at most 2 (since it just interacted with z=2), then becomes binary at the next step when interacting with z=1. If that second hit is last, some x_0 leaves x=2: while z=3 the update is a permutation 3−x; while z=2 it permutes the two choices {0,2}. If there are at most one hit total, z itself survives. For z_0=2 the same upper bound applies after the first hit, so no extra traces occur. The first case in the lemma follows.

If z_0 is binary, z_(t+1)=z_t xor y_t. Taking x_0=3 is optimal, and x_L survives exactly if z_0…z_(L−1) has at most one 1. Its adjacent differences are precisely all-zero, one boundary hit, or two consecutive hits. That gives the second case, with no extra restrictions on the last bit.

## Pascal factor proof

The binary suffix gives forcing b_t=(1+E)^s y_t where E is the one-step shift. The first s bits of y are freely specifiable by a unitriangular change from the initial suffix, and the leading coefficient of E^s is 1. Thus y_0…y_(L−1) is feasible iff the first max(0,L−s) equations hold; the rest only determine later trace bits. The final equation, when present, fixes y_(L−1) uniquely, with no consequence for survival. A single earlier trace impulse produces a shifted, reversed factor of P_s; two adjacent impulses produce a shifted, reversed factor of P_(s+1) by Pascal's identity. Each row is palindromic. All windows of the former row are realized, including zero. For the latter, the two edge shifts lost by requiring both impulses in the prefix see only one endpoint bit and are already realized by a single impulse. This proves both directions.

For s=4k+r, replace each 1 of P_k by the block 1000,1100,1010,1111 respectively for r=0,1,2,3, and each 0 by 0000. The shortest missing factors of the two-row union are:

| s mod 4 | shortest missing factors |
|---|---|
| 0 | 101,111 |
| 1 | 111 |
| 2 | 0110,1001,1011,1101 |
| 3 | 101 |

For r=0, ones are isolated at gap at least four or in pairs separated by at least two zeroes. For r=1, a 1010 block supplies 101 while neither row has triples of ones. For r=2, the first and last 1010 blocks and their padding supply 0000,0001,0010,0100,0101,1000,1010, and the first and last 1111 blocks and padding supply 0000,0001,0011,0111,1000,1100,1110,1111. The omitted four cannot arise: the 1010 row has no adjacent ones or distance-three pair, and the 1111 row has no positive run or interior zero gap shorter than four. For r=3, one row has runs and interior gaps of at least four and the next has isolated ones at gap at least four; just 101 is absent at length three. The padded ends in each case realize every claimed short factor. The longest run of ones in P_k is 2^v₂(k+1), by the trailing 1s of k in Lucas's rule, proving the constant-word formula. Direct dynamics were checked on all 8,058 words for F=2…7 and 0≤L≤F+4.

The [peer's single-site Pascal language](https://app.slack.com/archives/C0CR5PHT4LR/p1798441982569229) keeps only one impulse. The second row here comes from a binary intermediate site differentiating an impulse, not from two independent exceptional hits. No claim for unrestricted initial profiles or prime Gilbreath.

Archive perspectives: [staircase row centers](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L32101-L32106) retain positional endpoints; [literal boundary subspace](https://github.com/eliottcassidy2000/math/commit/731b1f75b71ae0d398f06a2d234db88d76788871) is a contrast where residual dimension does not identify lifts; [simplicial face counts](https://github.com/eliottcassidy2000/math/commit/011ddbff5f470213469a5727a759eb7c7680b391) separate the parity read from the named objects that supply it.
