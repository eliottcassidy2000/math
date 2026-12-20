# The half-discount tape optimum is never reached at a zero prime entrance

[The unrestricted half-discount optimum](https://github.com/eliottcassidy2000/abstract-structures/blob/03201a3637c77a99f4bd0aeaa6f9c94b1ad2def3/abstract-concepts/discounted-euler-prefix-half-ratio-exact.md) is attained by a carefully chosen tape. For an actual-prime filtered tape at stride one, **no all-zero entrance attains it**. A concrete prime start nevertheless lies within 2.135e−19 of the optimum. This is a genuine-prime distinction for the parity observable, not an integer Gilbreath or prime-gap theorem.

Let b_i be the odd-prime residue bit modulo four and z=P(S)b, where P is any nonzero binary polynomial with P(1)=0 (for example z_i=b_i+b_(i+4), the width-eight basic character). [Shiu's theorem](https://doi.org/10.1112/S0024610799007863) produces arbitrarily long zero runs of z, from long monochromatic runs of b. Also z cannot eventually vanish. If it did, the last nonzero coefficient of P would give a finite-memory deterministic recurrence for b, hence eventual periodicity. A periodic tail cannot contain arbitrarily long monochromatic runs of both bits. Consequently, for each fixed L, both 0^(L+1) and 0^L1 occur arbitrarily late in z: the second word is found at the exit of a sufficiently long zero run.

At a 0^L entrance, use stride-one windows of L+1 bits and geometric weights w_t=2^(−t−1). Write u=2^(−L−1) for the uniform word mass. The first L windows carry 1−2^(−L) on at most L distinct words; their excess over uniform is at least 1−(L+2)u. The first window is one of the two words just shown to recur. If its first return occurs at time T and the first L windows are distinct, T≥L and this adds 2^(−T−1) to their excess. If the first L windows already collide, their support loses at least one cap u, which alone adds at least min(u,2^(−T−1)). Thus in all cases
```
TV ≥ 1−(L+2)u + min(u, 2^(−T−1)).
```
The additional term is strictly positive at every such prime cutoff. It may be too small to see at an ordinary finite precision.

## Width eight, three shared bits, through 30 million

Use P(S)=1+S⁴ and L=3, so the unrestricted optimum is 11/16. Among completed returns, the longest observed gaps between successive 0000 and 0001 were 341 and 148 starts respectively. The witness pairs are (22,661,311,22,666,883) and (18,827,957,18,830,401), in terms of starting primes.

An exact first-40-window excess calculation gave the unrestricted floor for 84 eligible starts (all with 100 windows available). Retaining the first 100 and using a tail mass of at most 2^−100, the smallest verified upper bound comes from prime **3,845,977**. Its excess above 11/16 is between 270583072768/2^100 and 270583072769/2^100, approximately 2.1345240772e−19. The first word 0000 returns at step 62; other early-heavy words can contribute as well. This is a finite witness close to the bound, not a lower bound on its excess at every other prime.

Exact replay: sieve odd primes up to 30,000,000, encode z_i=((p_i XOR p_(i+4))>>1)&1, and form G_i=8z_i+4z_(i+1)+2z_(i+2)+z_(i+3). Keep starts with G_i<2. For a T-window prefix, add the integer 2^(T−1−j) to the tally for G_(i+j), then sum only the positive excesses of tallies over 2^(T−4). The omitted normalized mass is 2^−T. Scan T=40 first (machine integers are exact), then T=100 on the ties using integer arithmetic. The prime above has zero-based odd-prime rank 273046.
