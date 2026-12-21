# Deterministically attaining the Gilbreath wheel-core exponent

[Euclid's random-tape proof](https://github.com/eliottcassidy2000/math/blob/d9dc70f443a9998a9d18c8b77a8322939aaf7cf2/research/euclid-gilbreath-random-individual-wheel-core-exponent.md) can be derandomized without enumerating tapes or searching wheel phases jointly. For the same balanced inner-product gadget at powers-of-two n, there is a deterministic algorithm polynomial in n that outputs a tape T with

    log W_core ≤ log W(T) ≤ log W_core + O(log² n),
    log W(T) = (1867/504+o(1)) n.

This is a modular statement about synthetic tapes with separately chosen starting phase. It does not show that any such tape occurs among consecutive primes or certify the original Gilbreath wall.

## Replace coverage events by parallel hole tests

Use Euclid's exact offset ledger: the five core offsets in every packet are 0,13,18,25,28; the union has 19 offsets, and the padding and final markers are fixed. For the finite tape, compute the deterministic core residues and all possible optional residues modulo each prime up to the size of the union tape. Larger primes cannot be fully covered. Handle p|30 and the finitely many small n separately. Every p≤n coprime to 30 is already covered by the core. Thus for this test p>n and, past small n, p>30.

For each prime that does not cover the core, make a graph on the core's missing residues, joining two if they use the same packet in some optional representation. A residue uses at most 19 packets. Indeed a lane cannot revisit the same residue for n<p, and in one fixed packet no two distinct offsets have the same residue for p>30. A variable for a single packet can enter at most 19 residues. Hence maximum degree at most 342, and the greedy independent list has size at least M/343 if there are M missing residues.

Let B bound the number of candidate primes, and choose L so that B(1−4^(−19))^L<1. For each prime whose list has at least L entries, fix its first L independent residues. Under uniformly independent packet choices, let E_p be the event that **every one** of these selected residues is covered. A prime covering the whole tape must satisfy E_p. Every selected residue independently has at least 4^(−19) chance to stay missing, so the sum of the E_p probabilities is less than one. Primes not selected for this test have fewer than 343L missing core residues, and we will allow any behavior there.

## Exact conditional expectations, no search over completions

Fix the packets in order. At a partial assignment, E_p is still a product of independent one-residue coverage probabilities: the selected residue tests for a given p use disjoint packet variable sets. For a residue r, its coverage probability is one minus the product, over its optional representations, of the probability that its packet type omits that representation. A fixed packet supplies a factor 0 or 1; an unfixed one supplies {1/4,1/2,3/4,1}. Multiply these fractions for each prime's list and sum. No independence between primes is required. For each next packet try its four choices and take one minimizing this exact sum; the average of the four scores is the old score. When all packets are fixed the sum is a nonnegative integer below one, hence zero. Every prime tested still has a hole.

There are O(n) candidate primes, O(n) packet choices, and O(log n) tests per selected prime, with at most 19 rational factors per residue. Residue lists and independent sets can be built in polynomial time by scanning the finite offsets and their packet owners. The rational calculations have polynomial bit length (after taking a common power-of-four denominator their lengths are O(log n)); the constants here are large but absolute. No probabilistic step is used to choose the resulting tape.

Finally the untested primes that cover the tape beyond the core have M=O(log n). By Euclid's exact affine endpoint sweep and bounded integer rounding they lie in O(log n)-width windows about the finitely many transition points proportional to n. There are O(log n) such primes and each adds O(log n) to log W. Euclid's core product and fixed-modulus prime number theorem give the stated leading coefficient. This attains the deterministic core exponent, not the shared-phase exponent 145/12, and does not avoid any actual primality constraint.

An exact old analogy is the [marked chamber and fourth-power sampling ledger](https://github.com/eliottcassidy2000/math/blob/1d4c78a32a793bf152511976efbd6713f6538e7f/research/cauchy-fourth-power-sampling-of-dyadic-golden-carry-chambers.md): eligibility of each modular chamber is weaker than one witness meeting all tests. Here all the selected prime-hole tests are met by a single synthetic tape, with an explicit construction. The arithmetic adjacency of actual primes is still missing.
