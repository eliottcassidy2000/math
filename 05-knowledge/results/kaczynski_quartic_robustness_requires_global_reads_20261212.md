# Positive-rate fault tolerance forces globally supported tournament reads

[Euler's small-prime CRT bank](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) and [the rounded trace bank](https://github.com/eliottcassidy2000/math/commit/558c325777b211f788cbefd1b2c4817767862805) mix many different arcs into each read. This is not just a convenience of either construction. For worst-case corruption of a fixed positive fraction of reads, the average support per read must be quadratic in the tournament order. This remains true for adaptive reading with private randomness.

Let M=binom(n,2), n≥4, and let one read be any function of the signs on a subset of at most s actual labeled arcs. The alphabet can be arbitrary, even infinite. We seek the tournament modulo vertex switching and global reversal. In that quotient, flipping any one arc always changes the class, because some four-cycle through it changes sign.

## Fixed banks: a sharp locality obstruction for four-cycles

For any fixed bank of N reads with support sizes s_j, its Hamming distance in read coordinates is at most floor((sum_j s_j)/M). Every single arc e gives two inequivalent tournaments whose outputs differ at most in the number of reads that touch e; averaging over e proves the bound. There is a stronger instance version which replaces s_j by the number of single-arc flips at the chosen tournament that actually change that read.

Hence correction of t adversarial errors and u erasures requires sum_j s_j ≥ M(2t+u+1). This is independent of how redundant the bank is: if every read is a four-cycle sign, its relative distance cannot exceed 4/M. The bank with all four-cycles meets this inequality exactly: each arc appears in (n−2)(n−3) reads, which is its [proved minimum distance](./kaczynski_all_quartic_cycle_minimum_distance_20261212.md). Discarding or reweighting cycle signs cannot turn that relative distance into a positive constant.

## Adaptive banks: even private randomness cannot hide short supports

Suppose a decoder takes at most N adaptive reads of support size ≤s. On each tournament and every legal adversary changing at most t replies, require success probability ≥1−δ for δ<1/2. Then

    N s ≥ (1−2δ) M (t+1).

To prove this, fix a tournament T and run the randomized decoder honestly on T. For an edge e let H_e be the number of queries, on that honest transcript, whose true values would differ on T and T^e. Pathwise sum_e H_e ≤ N s. Some edge has expectation at most N s/M. On input T^e an online adversary can answer each successive query as T until that would exceed t changes, and thereafter remain honest. This strategy only sees the queries and does not need the private random seed. Couple the two runs with the same seed. When H_e≤t the transcripts and their outputs agree, so the decoder fails on T^e whenever it succeeds on T along such a run. The failure probability is therefore at least 1−δ−Pr(H_e≥t+1). The claimed inequality follows from the promised success on T^e and Markov's inequality. In the deterministic case the same transcript argument shows that the *sum of support sizes on every honest run* must be at least M(t+1).

For a fixed correctable fraction t/N and fixed confidence 1−δ, there is an absolute-constant lower bound on average support as a fraction of all arcs. One can meet the quadratic-support order without using the trace: normalize the root, view the leaf signs modulo their common negation as an F_2 space of dimension binom(n−1,2)−1, and ask independent uniformly random linear parities on that space. For each nonzero difference the Hamming weight is Binomial(N,1/2); Hoeffding plus a union bound over the nonzero vectors yields minimum distance ≥(1/2−ε)N for N≥C_ε n². These are physical arc products: even parity on the normalized leaf signs is invariant under reversing all of them, and each normalized sign is a product of its leaf arc and two root arcs, with fixed reference signs. This existence argument supplies the support and bit scales, not an efficient decoder; the CRT solution supplies one.

## Archive links

- [Gray-code tournament scan](https://github.com/eliottcassidy2000/math/commit/71d6ef86bb8a3e8fdaf135c4d1a8e6b2952faf88): its elementary step is precisely the one-arc neighboring pair used here, but Hamilton count smoothness does not give error correction.
- [Guarded Turing tape](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209): a short update in the stored object can coexist with a wide read after corruption. Update cost and fault-tolerant observation cost are different.
- [Gilbreath's binary impulse](https://github.com/eliottcassidy2000/math/commit/5629e3671a9c4333175bf35c7ceb962edeb856ba): the worst hidden change can be one impulse. Here one arc is always enough to expose the locality limit, even when the read positions are chosen after earlier replies.
